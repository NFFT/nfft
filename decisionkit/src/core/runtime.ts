/**
 * Small runtime seams (time, randomness, timers) so routing behaviour can be
 * tested deterministically without fake-timer gymnastics.
 */

/**
 * The client's source of time, injectable for deterministic tests
 * (`ManualClock` in `decisionkit/testing` implements it).
 */
export interface Clock {
  /** Milliseconds since an arbitrary epoch; must be monotonic enough for durations. */
  now(): number;
  /** Resolves after `ms` (backoff, hedge delays); rejects with the signal's reason if aborted first. */
  sleep(ms: number, signal?: AbortSignal): Promise<void>;
  /**
   * Schedules `fn` after `ms` (attempt timeouts, the call deadline); returns
   * a cancel function. `ms` may be `Infinity` (no budget): such a timer must
   * never fire. A plain `setTimeout(fn, Infinity)` fires after 1 ms.
   */
  setTimer(fn: () => void, ms: number): () => void;
}

const MAX_TIMER_MS = 2 ** 31 - 1;

export const systemClock: Clock = {
  now: () => Date.now(),
  sleep: (ms, signal) =>
    new Promise<void>((resolve, reject) => {
      if (signal?.aborted) {
        reject(abortReason(signal));
        return;
      }
      const onAbort = (): void => {
        clearTimeout(timer);
        reject(abortReason(signal!));
      };
      const timer = setTimeout(() => {
        signal?.removeEventListener('abort', onAbort);
        resolve();
      }, Math.min(MAX_TIMER_MS, Math.max(0, ms)));
      signal?.addEventListener('abort', onAbort, { once: true });
    }),
  setTimer: (fn, ms) => {
    // No timer for an infinite budget; clamp to setTimeout's 32-bit range
    // (larger values would fire after 1 ms).
    if (ms === Infinity) return () => {};
    const timer = setTimeout(fn, Math.min(MAX_TIMER_MS, Math.max(0, ms)));
    // Do not keep a Node process alive just for a request timeout.
    (timer as { unref?: () => void }).unref?.();
    return () => clearTimeout(timer);
  },
};

export function abortReason(signal: AbortSignal): unknown {
  if (signal.reason !== undefined) return signal.reason;
  const err = new Error('The operation was aborted');
  err.name = 'AbortError';
  return err;
}

export function makeAbortError(message = 'The operation was aborted'): Error {
  const err = new Error(message);
  err.name = 'AbortError';
  return err;
}

export function makeTimeoutError(message: string): Error {
  const err = new Error(message);
  err.name = 'TimeoutError';
  return err;
}

export type RandomSource = () => number;
