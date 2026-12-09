import { describe, expect, it } from 'vitest';
import { CircuitBreaker, DEFAULT_CIRCUIT_POLICY, countsAgainstCircuit } from '../../src/core/circuit.js';
import { DecisionError, codeForStatus } from '../../src/core/errors.js';
import { parseDurationMs, redactUrl, retryAfterFromHeaders } from '../../src/core/http.js';
import { DEFAULT_RETRY_POLICY, resolveRetryPolicy, retryDelay, type RetryPolicy } from '../../src/core/retry.js';

const err = (code: DecisionError['code'], extra: Partial<ConstructorParameters<typeof DecisionError>[0]> = {}) =>
  new DecisionError({ code, message: code, ...extra });

describe('retryDelay', () => {
  const policy = { ...DEFAULT_RETRY_POLICY, jitter: 'none' as const };

  it('grows exponentially and is capped by maxDelayMs', () => {
    const p = { ...policy, maxRetries: 10, initialDelayMs: 100, maxDelayMs: 1000 };
    const delays = [0, 1, 2, 3, 4, 5].map((i) => retryDelay(p, err('server'), i, () => 0.5));
    expect(delays).toEqual([100, 200, 400, 800, 1000, 1000]);
  });

  it('stops after maxRetries and never retries non-retryable errors', () => {
    expect(retryDelay(policy, err('server'), policy.maxRetries, Math.random)).toBeUndefined();
    expect(retryDelay(policy, err('invalid_request'), 0, Math.random)).toBeUndefined();
    expect(retryDelay(policy, err('authentication'), 0, Math.random)).toBeUndefined();
  });

  it('honours Retry-After, but gives up on the target when the advised wait is too long', () => {
    expect(retryDelay(policy, err('rate_limited', { retryAfterMs: 1500 }), 0, Math.random)).toBe(1500);
    expect(
      retryDelay(policy, err('rate_limited', { retryAfterMs: policy.maxRetryAfterMs + 1 }), 0, Math.random),
    ).toBeUndefined();
  });

  it('applies full and equal jitter within bounds', () => {
    const p = { ...policy, initialDelayMs: 1000 };
    expect(retryDelay({ ...p, jitter: 'full' }, err('server'), 0, () => 0)).toBe(0);
    expect(retryDelay({ ...p, jitter: 'full' }, err('server'), 0, () => 0.999)).toBeCloseTo(999);
    expect(retryDelay({ ...p, jitter: 'equal' }, err('server'), 0, () => 0)).toBe(500);
    expect(retryDelay({ ...p, jitter: 'equal' }, err('server'), 0, () => 1)).toBe(1000);
  });

  it('respects an explicit retryable override on the error', () => {
    expect(retryDelay(policy, err('invalid_request', { retryable: true }), 0, () => 0)).toBe(250);
    expect(retryDelay(policy, err('server', { retryable: false }), 0, () => 0)).toBeUndefined();
  });
});

describe('retry policy edge cases', () => {
  const policy = { ...DEFAULT_RETRY_POLICY, jitter: 'none' as const };

  it('waits for a Retry-After exactly at maxRetryAfterMs, and treats a negative one as 0', () => {
    expect(retryDelay(policy, err('rate_limited', { retryAfterMs: policy.maxRetryAfterMs }), 0, () => 0)).toBe(policy.maxRetryAfterMs);
    expect(retryDelay(policy, err('rate_limited', { retryAfterMs: -5 }), 0, () => 0)).toBe(0);
  });

  it('merges policy layers in order; undefined fields do not erase earlier values', () => {
    expect(resolveRetryPolicy({ maxRetries: 5, initialDelayMs: 10 }, undefined, { maxRetries: undefined, jitter: 'none' } as Partial<Record<keyof RetryPolicy, unknown>> as Partial<RetryPolicy>)).toEqual({
      ...DEFAULT_RETRY_POLICY,
      maxRetries: 5,
      initialDelayMs: 10,
      jitter: 'none',
    });
    expect(resolveRetryPolicy({ maxRetries: 5 }, { maxRetries: 0 }).maxRetries).toBe(0);
    expect(resolveRetryPolicy()).toEqual(DEFAULT_RETRY_POLICY);
  });
});

describe('CircuitBreaker', () => {
  function setup(threshold = 3, cooldownMs = 1000) {
    let now = 0;
    const cb = new CircuitBreaker({ enabled: true, failureThreshold: threshold, cooldownMs }, () => now);
    return { cb, tick: (ms: number) => (now += ms) };
  }

  it('opens after N consecutive infrastructure failures and rejects until cooldown', () => {
    const { cb, tick } = setup(3, 1000);
    for (let i = 0; i < 2; i++) {
      expect(cb.tryAcquire()).toBeDefined();
      cb.recordFailure(err('server'));
    }
    expect(cb.snapshot().state).toBe('closed');
    cb.tryAcquire();
    cb.recordFailure(err('timeout'));
    expect(cb.snapshot()).toMatchObject({ state: 'open', consecutiveFailures: 3, retryAt: 1000 });
    expect(cb.tryAcquire()).toBeUndefined();
    tick(999);
    expect(cb.tryAcquire()).toBeUndefined();
    tick(1);
    expect(cb.snapshot().state).toBe('half_open');
  });

  it('half-open admits exactly one probe; success closes, failure re-opens', () => {
    const { cb, tick } = setup(1, 1000);
    cb.recordFailure(err('server'));
    tick(1000);
    expect(cb.tryAcquire()).toBeDefined();
    expect(cb.tryAcquire()).toBeUndefined(); // second concurrent caller is held back
    cb.recordFailure(err('network'));
    expect(cb.snapshot().state).toBe('open');
    tick(1000);
    expect(cb.tryAcquire()).toBeDefined();
    cb.recordSuccess();
    expect(cb.snapshot()).toEqual({ state: 'closed', consecutiveFailures: 0 });
    expect(cb.tryAcquire()).toBeDefined();
    expect(cb.tryAcquire()).toBeDefined();
  });

  it('does not count caller mistakes, and a success resets the streak', () => {
    const { cb } = setup(2);
    cb.recordFailure(err('invalid_request'));
    cb.recordFailure(err('invalid_request'));
    expect(cb.snapshot().state).toBe('closed');
    cb.recordFailure(err('server'));
    cb.recordSuccess();
    cb.recordFailure(err('server'));
    expect(cb.snapshot().state).toBe('closed');
  });

  it('a caller mistake between infrastructure failures neither adds to nor resets the count', () => {
    const { cb } = setup(2);
    cb.recordFailure(err('server'));
    cb.recordFailure(err('invalid_request'));
    expect(cb.snapshot()).toMatchObject({ state: 'closed', consecutiveFailures: 1 });
    cb.recordFailure(err('server'));
    expect(cb.snapshot().state).toBe('open');
  });

  it('counts auth and quota failures (target unusable) but releasing a probe frees the slot', () => {
    const { cb, tick } = setup(1, 10);
    cb.recordFailure(err('authentication'));
    expect(cb.snapshot().state).toBe('open');
    tick(10);
    const probe = cb.tryAcquire()!;
    expect(probe.probe).toBe(true);
    cb.release(probe);
    expect(cb.tryAcquire()).toBeDefined();
  });

  it('a stale permit from before the circuit opened cannot release the current probe', () => {
    const { cb, tick } = setup(1, 10);
    const stale = cb.tryAcquire()!; // request A starts while closed
    cb.recordFailure(err('server')); // other traffic opens the circuit
    tick(10);
    expect(cb.tryAcquire()?.probe).toBe(true); // request C probes
    cb.release(stale); // A is aborted
    expect(cb.tryAcquire()).toBeUndefined(); // still only one probe
  });

  it('is a no-op when disabled', () => {
    const cb = new CircuitBreaker({ ...DEFAULT_CIRCUIT_POLICY, enabled: false, failureThreshold: 1 }, () => 0);
    cb.recordFailure(err('server'));
    expect(cb.tryAcquire()).toBeDefined();
  });
});

describe('CircuitBreaker: permits, reconfiguration and recovery', () => {
  function setup(policy: Partial<typeof DEFAULT_CIRCUIT_POLICY> = {}) {
    let now = 0;
    const cb = new CircuitBreaker({ ...DEFAULT_CIRCUIT_POLICY, ...policy }, () => now);
    return { cb, tick: (ms: number) => (now += ms) };
  }

  it('hands out plain (non-probe) permits while closed or disabled', () => {
    expect(setup().cb.tryAcquire()).toMatchObject({ probe: false });
    expect(setup({ enabled: false }).cb.tryAcquire()).toMatchObject({ probe: false });
  });

  it('measures the cooldown from when the circuit opened', () => {
    const { cb, tick } = setup({ failureThreshold: 1, cooldownMs: 1000 });
    tick(5000);
    cb.recordFailure(err('server'));
    expect(cb.snapshot()).toMatchObject({ state: 'open', retryAt: 6000 });
    tick(999);
    expect(cb.tryAcquire()).toBeUndefined();
    tick(1);
    expect(cb.tryAcquire()).toMatchObject({ probe: true });
  });

  it('a disabled breaker records nothing', () => {
    const { cb } = setup({ enabled: false, failureThreshold: 1 });
    cb.recordFailure(err('server'));
    cb.recordFailure(err('authentication'));
    expect(cb.snapshot()).toEqual({ state: 'closed', consecutiveFailures: 0 });
  });

  it('disabling via updatePolicy closes an open circuit; it stays closed when re-enabled', () => {
    const { cb } = setup({ failureThreshold: 1 });
    cb.recordFailure(err('server'));
    expect(cb.snapshot().state).toBe('open');
    cb.updatePolicy({ ...DEFAULT_CIRCUIT_POLICY, enabled: false });
    expect(cb.snapshot()).toEqual({ state: 'closed', consecutiveFailures: 0 });
    cb.updatePolicy({ ...DEFAULT_CIRCUIT_POLICY, failureThreshold: 1 });
    expect(cb.tryAcquire()).toMatchObject({ probe: false });
  });

  it('updatePolicy applies a new threshold but keeps an enabled circuit open', () => {
    const { cb } = setup({ failureThreshold: 5 });
    cb.recordFailure(err('server'));
    cb.updatePolicy({ ...DEFAULT_CIRCUIT_POLICY, failureThreshold: 2 });
    cb.recordFailure(err('server'));
    expect(cb.snapshot()).toMatchObject({ state: 'open', consecutiveFailures: 2 });
    cb.updatePolicy({ ...DEFAULT_CIRCUIT_POLICY, failureThreshold: 10 });
    expect(cb.snapshot().state).toBe('open');
    expect(cb.tryAcquire()).toBeUndefined();
  });

  it('a failed probe re-opens the circuit even when the threshold is no longer reached', () => {
    const { cb, tick } = setup({ failureThreshold: 1, cooldownMs: 100 });
    cb.recordFailure(err('server'));
    cb.updatePolicy({ ...DEFAULT_CIRCUIT_POLICY, failureThreshold: 10, cooldownMs: 100 });
    tick(100);
    expect(cb.tryAcquire()?.probe).toBe(true);
    cb.recordFailure(err('timeout'));
    expect(cb.snapshot()).toMatchObject({ state: 'open', consecutiveFailures: 2, retryAt: 200 });
    expect(cb.tryAcquire()).toBeUndefined();
  });

  it('a probe answered with a caller-mistake error proves the target healthy and closes the circuit', () => {
    const { cb, tick } = setup({ failureThreshold: 1, cooldownMs: 100 });
    cb.recordFailure(err('server'));
    tick(100);
    expect(cb.tryAcquire()?.probe).toBe(true);
    cb.recordFailure(err('invalid_request'));
    expect(cb.snapshot()).toEqual({ state: 'closed', consecutiveFailures: 0 });
    expect(cb.tryAcquire()).toMatchObject({ probe: false });
    expect(cb.tryAcquire()).toMatchObject({ probe: false });
  });

  it('while closed, a caller-mistake error neither counts nor resets the failure streak', () => {
    const { cb } = setup({ failureThreshold: 2 });
    cb.recordFailure(err('server'));
    cb.recordFailure(err('invalid_request'));
    expect(cb.snapshot()).toEqual({ state: 'closed', consecutiveFailures: 1 });
    cb.recordFailure(err('server'));
    expect(cb.snapshot().state).toBe('open');
  });

  it('reset closes the circuit and clears the streak', () => {
    const { cb } = setup({ failureThreshold: 1 });
    cb.recordFailure(err('server'));
    cb.reset();
    expect(cb.snapshot()).toEqual({ state: 'closed', consecutiveFailures: 0 });
    expect(cb.tryAcquire()).toMatchObject({ probe: false });
  });
});

describe('countsAgainstCircuit', () => {
  it.each(['rate_limited', 'overloaded', 'server', 'timeout', 'network', 'authentication', 'permission', 'quota_exceeded', 'not_found', 'invalid_response'] as const)(
    '%s marks the target unhealthy',
    (code) => {
      expect(countsAgainstCircuit(err(code))).toBe(true);
    },
  );

  it.each(['invalid_request', 'content_blocked', 'unsupported', 'aborted', 'configuration', 'circuit_open'] as const)(
    '%s does not count against the target',
    (code) => {
      expect(countsAgainstCircuit(err(code))).toBe(false);
    },
  );

  it('ignores a retryable override: the code decides (a retried bad request is still a bad request)', () => {
    expect(countsAgainstCircuit(err('invalid_request', { retryable: true }))).toBe(false);
  });
});

describe('http helpers', () => {
  it('parses retry-after in seconds, milliseconds and HTTP-date forms', () => {
    expect(retryAfterFromHeaders(new Headers({ 'retry-after': '3' }))).toBe(3000);
    expect(retryAfterFromHeaders(new Headers({ 'retry-after-ms': '120', 'retry-after': '9' }))).toBe(120);
    const now = Date.parse('2026-12-08T10:00:00Z');
    expect(retryAfterFromHeaders(new Headers({ 'retry-after': 'Tue, 08 Dec 2026 10:00:05 GMT' }), now)).toBe(5000);
    expect(retryAfterFromHeaders(new Headers({ 'retry-after': 'soon' }))).toBeUndefined();
    expect(retryAfterFromHeaders(new Headers())).toBeUndefined();
  });

  it('parses protobuf durations', () => {
    expect(parseDurationMs('13s')).toBe(13_000);
    expect(parseDurationMs('1.5s')).toBe(1500);
    expect(parseDurationMs('250ms')).toBe(250);
    expect(parseDurationMs('bogus')).toBeUndefined();
  });

  it('redacts credentials in query strings', () => {
    expect(redactUrl('https://x/v1beta/decisions?key=SECRET&alt=json')).toBe('https://x/v1beta/decisions?key=***&alt=json');
  });

  it('maps HTTP status to normalized codes', () => {
    expect([400, 401, 402, 403, 404, 408, 422, 429, 500, 503, 529].map(codeForStatus)).toEqual([
      'invalid_request',
      'authentication',
      'quota_exceeded',
      'permission',
      'not_found',
      'timeout',
      'invalid_request',
      'rate_limited',
      'server',
      'overloaded',
      'overloaded',
    ]);
  });
});

describe('CircuitBreaker: outcomes of permits from an older generation are ignored', () => {
  const make = (failureThreshold: number) => {
    let now = 0;
    const cb = new CircuitBreaker({ enabled: true, failureThreshold, cooldownMs: 100 }, () => now);
    return { cb, tick: (ms: number) => (now += ms) };
  };

  it('failures of requests sent before reset() do not count against the fresh circuit', () => {
    const { cb } = make(2);
    const old1 = cb.tryAcquire()!;
    const old2 = cb.tryAcquire()!;
    cb.reset(); // e.g. updateProvider rotated the key while both were in flight
    cb.recordFailure(err('authentication'), old1);
    cb.recordFailure(err('authentication'), old2);
    expect(cb.snapshot()).toEqual({ state: 'closed', consecutiveFailures: 0 });
    // Requests admitted after the reset do count.
    cb.recordFailure(err('authentication'), cb.tryAcquire()!);
    cb.recordFailure(err('authentication'), cb.tryAcquire()!);
    expect(cb.snapshot().state).toBe('open');
  });

  it('a request admitted before the circuit opened cannot close it, or re-open the probe', () => {
    const { cb, tick } = make(1);
    const early = cb.tryAcquire()!;
    cb.recordFailure(err('server'), cb.tryAcquire()!);
    expect(cb.snapshot().state).toBe('open');
    cb.recordSuccess(early);
    expect(cb.snapshot().state).toBe('open');
    tick(100);
    const probe = cb.tryAcquire()!;
    expect(probe.probe).toBe(true);
    cb.recordFailure(err('server'), early); // stale: must not re-open around the probe
    expect(cb.tryAcquire()).toBeUndefined(); // the probe slot is still taken
    cb.recordSuccess(probe);
    expect(cb.snapshot()).toEqual({ state: 'closed', consecutiveFailures: 0 });
  });

  it('a permit-less outcome still counts (direct use of the breaker)', () => {
    const { cb } = make(1);
    cb.reset();
    cb.recordFailure(err('server'));
    expect(cb.snapshot().state).toBe('open');
  });
});
