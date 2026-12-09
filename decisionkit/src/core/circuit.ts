import { RETRYABLE_CODES, type DecisionError } from './errors.js';

/** Per-target circuit breaker settings. */
export interface CircuitBreakerPolicy {
  /** Disable to always try the target. Default true. */
  enabled: boolean;
  /** Consecutive qualifying failures that open the circuit. Default 5. */
  failureThreshold: number;
  /** How long an open circuit stays open before one probe is allowed. Default 30 000 ms. */
  cooldownMs: number;
}

export const DEFAULT_CIRCUIT_POLICY: CircuitBreakerPolicy = Object.freeze({
  enabled: true,
  failureThreshold: 5,
  cooldownMs: 30_000,
});

/** Proof that `tryAcquire` admitted a request. */
export interface CircuitPermit {
  readonly probe: boolean;
  /**
   * The breaker generation that issued it. `reset()` and every opening start
   * a new generation; outcomes of older permits are ignored, so requests sent
   * under an old key (or before a reset) cannot re-open a fresh circuit.
   */
  readonly generation: number;
}

export type CircuitState = 'closed' | 'open' | 'half_open';

export interface CircuitSnapshot {
  state: CircuitState;
  consecutiveFailures: number;
  /** When the circuit will allow a probe again (clock ms), if open. */
  retryAt?: number;
}

/**
 * Classic three-state breaker, one per target.
 *
 * - `closed`: requests flow; `failureThreshold` consecutive qualifying
 *   failures open the circuit.
 * - `open`: requests are refused until `cooldownMs` has passed; it is then
 *   `half_open`.
 * - `half_open`: one probe permit is issued at a time; a success closes the
 *   circuit, a qualifying failure opens it again.
 *
 * Every admitted request holds a permit from `tryAcquire()` and reports its
 * outcome with it (or gives it back with `release()`, e.g. on a caller abort).
 * `reset()` and every opening start a new generation: outcomes recorded with
 * a permit of an older generation are ignored, so stale requests can neither
 * close nor re-open a fresh circuit.
 *
 * Only infrastructure-type failures count (the ones that are retryable, plus
 * auth, permission, quota, not-found and invalid-response errors that indicate
 * the target is unusable right now). Caller mistakes such as invalid requests
 * never open a circuit; on a probe they count as a success (the target answered).
 */
export class CircuitBreaker {
  private state: CircuitState = 'closed';
  private failures = 0;
  private openedAt = 0;
  /** The permit of the request currently probing a half-open circuit. */
  private probe: CircuitPermit | undefined;
  private generation = 0;

  constructor(
    private policy: CircuitBreakerPolicy,
    private readonly now: () => number,
  ) {}

  updatePolicy(policy: CircuitBreakerPolicy): void {
    this.policy = policy;
    if (!policy.enabled) this.reset();
  }

  /**
   * Returns a permit if a request may be sent now, else undefined. When the
   * circuit is half-open, the permit claims the single probe slot.
   */
  tryAcquire(): CircuitPermit | undefined {
    if (!this.policy.enabled) return { probe: false, generation: this.generation };
    if (this.state === 'open') {
      if (this.now() - this.openedAt < this.policy.cooldownMs) return undefined;
      this.state = 'half_open';
      this.probe = undefined;
    }
    if (this.state === 'half_open') {
      if (this.probe) return undefined;
      this.probe = { probe: true, generation: this.generation };
      return this.probe;
    }
    return { probe: false, generation: this.generation };
  }

  /**
   * Gives a permit back without recording an outcome (e.g. caller abort).
   * Only the current probe's permit frees the probe slot, so a stale request
   * from before the circuit opened cannot release someone else's probe.
   */
  release(permit: CircuitPermit): void {
    if (permit === this.probe) this.probe = undefined;
  }

  /** Whether an outcome counts: a permit from an older generation does not. */
  private current(permit: CircuitPermit | undefined): boolean {
    return permit === undefined || permit.generation === this.generation;
  }

  recordSuccess(permit?: CircuitPermit): void {
    if (!this.current(permit)) return;
    this.state = 'closed';
    this.failures = 0;
    this.probe = undefined;
  }

  recordFailure(error: DecisionError, permit?: CircuitPermit): void {
    if (!this.policy.enabled || !this.current(permit)) return;
    if (!countsAgainstCircuit(error)) {
      // The target answered; it is healthy even though the request was bad.
      if (this.state === 'half_open') this.recordSuccess();
      return;
    }
    this.failures += 1;
    if (this.state === 'half_open' || this.failures >= this.policy.failureThreshold) {
      this.state = 'open';
      this.openedAt = this.now();
      this.probe = undefined;
      // Requests admitted before the opening report into the past.
      this.generation += 1;
    }
  }

  reset(): void {
    this.state = 'closed';
    this.failures = 0;
    this.probe = undefined;
    this.generation += 1;
  }

  snapshot(): CircuitSnapshot {
    // Report a lapsed open circuit as half-open without mutating state.
    if (this.state === 'open') {
      const retryAt = this.openedAt + this.policy.cooldownMs;
      return {
        state: this.now() >= retryAt ? 'half_open' : 'open',
        consecutiveFailures: this.failures,
        retryAt,
      };
    }
    return { state: this.state, consecutiveFailures: this.failures };
  }
}

// The class of the code counts, not only the error's own retryable flag: an
// override such as OpenAI's `x-should-retry: false` on a 503 changes whether
// that response is retried, not whether the target is healthy.
export function countsAgainstCircuit(error: DecisionError): boolean {
  return (
    error.retryable ||
    RETRYABLE_CODES.has(error.code) ||
    error.code === 'authentication' ||
    error.code === 'permission' ||
    error.code === 'quota_exceeded' ||
    error.code === 'not_found' ||
    error.code === 'invalid_response'
  );
}
