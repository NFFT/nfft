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
   * a cancel function. The client sets no timer for an infinite budget, but
   * should `ms` be `Infinity` such a timer must never fire, and a finite one must not fire early (a plain `setTimeout`
   * fires after 1 ms for `Infinity` or anything past about 24.8 days).
   */
  setTimer(fn: () => void, ms: number): () => void;
}

const MAX_TIMER_MS = 2 ** 31 - 1;

/**
 * `setTimeout` for any finite delay: one longer than its 32-bit range (about
 * 24.8 days, beyond which it would fire after 1 ms) is covered by a chain of
 * timers. Returns a cancel function.
 */
function schedule(fn: () => void, ms: number, unref: boolean): () => void {
  let timer: ReturnType<typeof setTimeout>;
  const arm = (remaining: number): void => {
    const step = Math.min(MAX_TIMER_MS, remaining);
    timer = setTimeout(() => (remaining > step ? arm(remaining - step) : fn()), step);
    if (unref) (timer as { unref?: () => void }).unref?.();
  };
  arm(Math.max(0, ms));
  return () => clearTimeout(timer);
}

export const systemClock: Clock = {
  now: () => Date.now(),
  sleep: (ms, signal) =>
    new Promise<void>((resolve, reject) => {
      if (signal?.aborted) {
        reject(abortReason(signal));
        return;
      }
      const onAbort = (): void => {
        cancel();
        reject(abortReason(signal!));
      };
      const cancel = schedule(
        () => {
          signal?.removeEventListener('abort', onAbort);
          resolve();
        },
        ms,
        false,
      );
      signal?.addEventListener('abort', onAbort, { once: true });
    }),
  setTimer: (fn, ms) => {
    // No timer for an infinite budget.
    if (ms === Infinity) return () => {};
    // Do not keep a Node process alive just for a request timeout.
    return schedule(fn, ms, true);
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
