import type { DecisionError } from './errors.js';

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

export type CircuitState = 'closed' | 'open' | 'half_open';

export interface CircuitSnapshot {
  state: CircuitState;
  consecutiveFailures: number;
  /** When the circuit will allow a probe again (clock ms), if open. */
  retryAt?: number;
}

/**
 * Classic three-state breaker. Only infrastructure-type failures count
 * (the ones that are retryable, plus auth/quota problems that indicate the
 * target is unusable right now). Caller mistakes such as invalid requests
 * never open a circuit.
 */
export class CircuitBreaker {
  private state: CircuitState = 'closed';
  private failures = 0;
  private openedAt = 0;
  private probeInFlight = false;

  constructor(
    private policy: CircuitBreakerPolicy,
    private readonly now: () => number,
  ) {}

  updatePolicy(policy: CircuitBreakerPolicy): void {
    this.policy = policy;
    if (!policy.enabled) this.reset();
  }

  /** Returns true if a request may be sent now. Claims the probe slot when half-open. */
  tryAcquire(): boolean {
    if (!this.policy.enabled) return true;
    if (this.state === 'open') {
      if (this.now() - this.openedAt < this.policy.cooldownMs) return false;
      this.state = 'half_open';
      this.probeInFlight = false;
    }
    if (this.state === 'half_open') {
      if (this.probeInFlight) return false;
      this.probeInFlight = true;
      return true;
    }
    return true;
  }

  /** Releases a claimed probe slot without recording an outcome (e.g. caller abort). */
  release(): void {
    if (this.state === 'half_open') this.probeInFlight = false;
  }

  recordSuccess(): void {
    this.state = 'closed';
    this.failures = 0;
    this.probeInFlight = false;
  }

  recordFailure(error: DecisionError): void {
    if (!this.policy.enabled) return;
    if (!countsAgainstCircuit(error)) {
      // The target answered; it is healthy even though the request was bad.
      if (this.state === 'half_open') this.recordSuccess();
      return;
    }
    this.failures += 1;
    if (this.state === 'half_open' || this.failures >= this.policy.failureThreshold) {
      this.state = 'open';
      this.openedAt = this.now();
      this.probeInFlight = false;
    }
  }

  reset(): void {
    this.state = 'closed';
    this.failures = 0;
    this.probeInFlight = false;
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

export function countsAgainstCircuit(error: DecisionError): boolean {
  return (
    error.retryable ||
    error.code === 'authentication' ||
    error.code === 'permission' ||
    error.code === 'quota_exceeded' ||
    error.code === 'not_found' ||
    error.code === 'invalid_response'
  );
}
