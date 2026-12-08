import { describe, expect, it } from 'vitest';
import { CircuitBreaker, DEFAULT_CIRCUIT_POLICY } from '../../src/core/circuit.js';
import { DecisionError, codeForStatus } from '../../src/core/errors.js';
import { parseDurationMs, redactUrl, retryAfterFromHeaders } from '../../src/core/http.js';
import { DEFAULT_RETRY_POLICY, retryDelay } from '../../src/core/retry.js';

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
