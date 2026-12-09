import type { DecisionError } from './errors.js';
import type { OptionalFields } from './options.js';
import type { RandomSource } from './runtime.js';

/**
 * Retry policy applied to each target before the router moves on. Only
 * retryable errors are retried, and only while the delay ends before the
 * call's deadline. Retries happen per chunk: when a target's `maxQuestions`
 * splits the questions into chunks, each chunk counts and retries its own
 * attempts; a chunk out of retries fails the target and cancels the others.
 */
export interface RetryPolicy {
  /** Retries after the first attempt (0 disables retries). Default 2. */
  maxRetries: number;
  /** Base delay for the first retry. Default 250 ms. */
  initialDelayMs: number;
  /** Upper bound for a computed backoff delay. Default 8 000 ms. */
  maxDelayMs: number;
  /** Exponential growth factor. Default 2. */
  multiplier: number;
  /**
   * `full`: uniform in [0, delay] (AWS "full jitter", best for herds);
   * `equal`: delay/2 + uniform in [0, delay/2]; `none`: deterministic.
   * Default `full`.
   */
  jitter: 'full' | 'equal' | 'none';
  /**
   * If the provider asks us to wait longer than this (Retry-After), do not
   * wait: treat the target as unavailable and fall back instead.
   * Default 20 000 ms.
   */
  maxRetryAfterMs: number;
}

export const DEFAULT_RETRY_POLICY: RetryPolicy = Object.freeze({
  maxRetries: 2,
  initialDelayMs: 250,
  maxDelayMs: 8_000,
  multiplier: 2,
  jitter: 'full',
  maxRetryAfterMs: 20_000,
});

export function resolveRetryPolicy(...layers: Array<OptionalFields<RetryPolicy> | undefined>): RetryPolicy {
  const merged: RetryPolicy = { ...DEFAULT_RETRY_POLICY };
  for (const layer of layers) {
    if (!layer) continue;
    for (const [key, value] of Object.entries(layer)) {
      if (value !== undefined) (merged as unknown as Record<string, unknown>)[key] = value;
    }
  }
  return merged;
}

/**
 * Decides whether (and how long) to wait before retrying the same target.
 * Returns `undefined` when the router should stop retrying this target.
 *
 * @param retryIndex 0 for the first retry, 1 for the second, ...
 */
export function retryDelay(
  policy: RetryPolicy,
  error: DecisionError,
  retryIndex: number,
  random: RandomSource,
): number | undefined {
  if (!error.retryable || retryIndex >= policy.maxRetries) return undefined;
  if (error.retryAfterMs !== undefined) {
    if (error.retryAfterMs > policy.maxRetryAfterMs) return undefined;
    return Math.max(0, error.retryAfterMs);
  }
  // 0 × Infinity (an overflowing power, or no cap with random() = 0) is NaN,
  // which would slip past the deadline check: such a delay is 0.
  const exp = orZero(Math.min(policy.maxDelayMs, policy.initialDelayMs * policy.multiplier ** retryIndex));
  switch (policy.jitter) {
    case 'none':
      return exp;
    case 'equal':
      return orZero(exp / 2 + random() * (exp / 2));
    case 'full':
    default:
      return orZero(random() * exp);
  }
}

function orZero(ms: number): number {
  return Number.isNaN(ms) ? 0 : ms;
}
