/**
 * The real clock behind every client (sleep for backoff, timers for attempt
 * timeouts and deadlines) and the abort/timeout error shapes it produces.
 */
import { getEventListeners } from 'node:events';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { isAbortError } from '../../src/core/errors.js';
import { abortReason, makeAbortError, makeTimeoutError, systemClock } from '../../src/core/runtime.js';

/** Tracks how a promise settles without awaiting it. */
function track(promise: Promise<unknown>) {
  const state: { status: 'pending' | 'resolved' | 'rejected'; reason?: unknown } = { status: 'pending' };
  promise.then(
    () => (state.status = 'resolved'),
    (reason: unknown) => {
      state.status = 'rejected';
      state.reason = reason;
    },
  );
  return state;
}

describe('systemClock', () => {
  beforeEach(() => {
    vi.useFakeTimers();
  });
  afterEach(() => {
    vi.useRealTimers();
  });

  describe('sleep', () => {
    it('resolves after the requested time, not before', async () => {
      const sleep = track(systemClock.sleep(1000));
      await vi.advanceTimersByTimeAsync(999);
      expect(sleep.status).toBe('pending');
      await vi.advanceTimersByTimeAsync(1);
      expect(sleep.status).toBe('resolved');
    });

    it('treats a negative duration as zero', async () => {
      const sleep = track(systemClock.sleep(-50));
      await vi.advanceTimersByTimeAsync(0);
      expect(sleep.status).toBe('resolved');
    });

    it('rejects at once with the reason of an already-aborted signal, scheduling nothing', async () => {
      const controller = new AbortController();
      const reason = new Error('stop');
      controller.abort(reason);
      const sleep = track(systemClock.sleep(1000, controller.signal));
      await vi.advanceTimersByTimeAsync(0);
      expect(sleep).toEqual({ status: 'rejected', reason });
      expect(vi.getTimerCount()).toBe(0);
      await vi.advanceTimersByTimeAsync(1000);
      expect(sleep.status).toBe('rejected');
    });

    it('rejects with the abort reason when aborted mid-sleep, and cancels its timer', async () => {
      const controller = new AbortController();
      const sleep = track(systemClock.sleep(1000, controller.signal));
      await vi.advanceTimersByTimeAsync(400);
      const reason = new Error('caller gave up');
      controller.abort(reason);
      await vi.advanceTimersByTimeAsync(0);
      expect(sleep).toEqual({ status: 'rejected', reason });
      expect(vi.getTimerCount()).toBe(0);
      expect(getEventListeners(controller.signal, 'abort')).toHaveLength(0);
    });

    it('does not leave a listener on a long-lived signal after sleeping', async () => {
      const controller = new AbortController();
      const sleep = track(systemClock.sleep(10, controller.signal));
      expect(getEventListeners(controller.signal, 'abort')).toHaveLength(1);
      await vi.advanceTimersByTimeAsync(10);
      expect(sleep.status).toBe('resolved');
      expect(getEventListeners(controller.signal, 'abort')).toHaveLength(0);
    });
  });

  describe('setTimer', () => {
    it('fires once after the delay and can be cancelled before', async () => {
      const fired = vi.fn();
      systemClock.setTimer(fired, 100);
      await vi.advanceTimersByTimeAsync(99);
      expect(fired).not.toHaveBeenCalled();
      await vi.advanceTimersByTimeAsync(1);
      expect(fired).toHaveBeenCalledTimes(1);

      const cancelled = vi.fn();
      const cancel = systemClock.setTimer(cancelled, 100);
      cancel();
      await vi.advanceTimersByTimeAsync(1000);
      expect(cancelled).not.toHaveBeenCalled();
    });

    it('schedules nothing for an infinite delay', () => {
      const fired = vi.fn();
      const cancel = systemClock.setTimer(fired, Infinity);
      expect(vi.getTimerCount()).toBe(0);
      expect(() => cancel()).not.toThrow();
    });

    it('a timeout timer does not keep the process alive; a sleep (a backoff the caller awaits) does', () => {
      const unref = vi.fn();
      const spy = vi.spyOn(globalThis, 'setTimeout').mockImplementation((() => ({ unref })) as never);
      try {
        systemClock.setTimer(() => {}, 100);
        expect(unref).toHaveBeenCalledTimes(1);
        void systemClock.sleep(100);
        expect(unref).toHaveBeenCalledTimes(1);
      } finally {
        spy.mockRestore();
      }
    });

    // setTimeout fires after 1 ms past its 32-bit range (about 24.8 days); a
    // clamp would still fire early. A long timeoutMs must hold for its full length.
    const MAX = 2 ** 31 - 1;
    it('a delay beyond the 32-bit timer range fires at its full length, not before', async () => {
      const fired = vi.fn();
      systemClock.setTimer(fired, 2.5 * MAX);
      await vi.advanceTimersByTimeAsync(60_000);
      expect(fired).not.toHaveBeenCalled();
      await vi.advanceTimersByTimeAsync(2 * MAX);
      expect(fired).not.toHaveBeenCalled();
      await vi.advanceTimersByTimeAsync(0.5 * MAX - 60_001);
      expect(fired).not.toHaveBeenCalled();
      await vi.advanceTimersByTimeAsync(1);
      expect(fired).toHaveBeenCalledTimes(1);
      expect(vi.getTimerCount()).toBe(0);
    });

    it('cancelling a long timer after its first stretch still cancels it', async () => {
      const fired = vi.fn();
      const cancel = systemClock.setTimer(fired, 3 * MAX);
      await vi.advanceTimersByTimeAsync(MAX + 5);
      cancel();
      expect(vi.getTimerCount()).toBe(0);
      await vi.advanceTimersByTimeAsync(3 * MAX);
      expect(fired).not.toHaveBeenCalled();
    });

    it('a long sleep resolves at its full length and aborts in any stretch', async () => {
      const done = track(systemClock.sleep(2 * MAX + 10));
      await vi.advanceTimersByTimeAsync(2 * MAX);
      expect(done.status).toBe('pending');
      await vi.advanceTimersByTimeAsync(10);
      expect(done.status).toBe('resolved');

      const controller = new AbortController();
      const aborted = track(systemClock.sleep(3 * MAX, controller.signal));
      await vi.advanceTimersByTimeAsync(MAX + 1);
      controller.abort(new Error('stop'));
      await vi.advanceTimersByTimeAsync(0);
      expect(aborted.status).toBe('rejected');
      expect(vi.getTimerCount()).toBe(0);
      expect(getEventListeners(controller.signal, 'abort')).toHaveLength(0);
    });
  });
});

describe('abort and timeout errors', () => {
  it('abortReason returns the signal reason, or a generic AbortError when there is none', () => {
    const controller = new AbortController();
    const reason = new Error('custom');
    controller.abort(reason);
    expect(abortReason(controller.signal)).toBe(reason);

    const fallback = abortReason(new AbortController().signal) as Error;
    expect(fallback).toBeInstanceOf(Error);
    expect(fallback.name).toBe('AbortError');
    expect(fallback.message).toBe('The operation was aborted');
  });

  it('makeAbortError and makeTimeoutError produce errors the router classifies as aborts', () => {
    const abort = makeAbortError();
    expect({ name: abort.name, message: abort.message }).toEqual({ name: 'AbortError', message: 'The operation was aborted' });
    expect(makeAbortError('hedge lost').message).toBe('hedge lost');
    const timeout = makeTimeoutError('attempt timed out after 50 ms');
    expect({ name: timeout.name, message: timeout.message }).toEqual({ name: 'TimeoutError', message: 'attempt timed out after 50 ms' });
    expect([abort, timeout].every(isAbortError)).toBe(true);
  });
});
