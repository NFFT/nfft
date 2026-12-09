// Found in review of the retry and circuit policies: an error the provider
// marked not retryable (OpenAI's x-should-retry: false on a 503) never counted
// against the circuit and even closed it as a probe result; a cancelled probe
// gave its permit back only after decide() had returned; and backoff could be
// NaN (0 x Infinity), slipping past the deadline check.
import { describe, expect, it } from 'vitest';
import { createDecisionClient, type DecisionClient } from '../../src/index.js';
import { retryDelay, DEFAULT_RETRY_POLICY } from '../../src/core/retry.js';
import { DecisionError } from '../../src/core/errors.js';
import { createMockProvider, ManualClock } from '../../src/testing.js';
import { request, scripted } from './helpers.js';
import { fakeFetch } from '../helpers/fetch.js';

const circuit = (c: DecisionClient, provider: string) => c.status().targets.find((t) => t.provider === provider)!.circuit;

describe('an error marked not retryable still counts against the circuit by its code', () => {
  const overloaded = { status: 503, headers: { 'x-should-retry': 'false' }, json: { error: { message: 'overloaded', type: 'server_error' } } };

  it('repeated 503s open the circuit', async () => {
    const client = createDecisionClient({
      providers: { oa: { type: 'openai', apiKey: 'k', defaultModel: 'gpt-x' }, b: createMockProvider({ name: 'b' }) },
      route: ['oa', 'b'],
      fetch: fakeFetch(overloaded),
      circuitBreaker: { failureThreshold: 2 },
    });
    expect((await client.decide(request)).provider).toBe('b');
    expect((await client.decide(request)).provider).toBe('b');
    expect(circuit(client, 'oa').state).toBe('open');
  });

  it('a half-open probe answered with 503 re-opens the circuit instead of closing it', async () => {
    const clock = new ManualClock(false);
    const client = createDecisionClient({
      providers: { oa: { type: 'openai', apiKey: 'k', defaultModel: 'gpt-x' }, b: createMockProvider({ name: 'b' }) },
      route: ['oa', 'b'],
      clock,
      fetch: fakeFetch({ status: 500, json: { error: { message: 'boom' } } }, overloaded),
      retry: { maxRetries: 0 },
      circuitBreaker: { failureThreshold: 1, cooldownMs: 1000 },
    });
    await client.decide(request); // plain 500 opens it
    expect(circuit(client, 'oa').state).toBe('open');
    await clock.advance(1000);
    await client.decide(request); // probe gets 503 + x-should-retry: false
    expect(circuit(client, 'oa').state).toBe('open');
  });
});

describe('a cancelled half-open probe frees its slot before decide() returns', () => {
  it('the next call right after a hedge win may probe the half-open primary', async () => {
    const clock = new ManualClock(false);
    const a = scripted('a');
    const b = scripted('b');
    const client = createDecisionClient({
      providers: { a: a.provider, b: b.provider },
      route: ['a', 'b'],
      clock,
      retry: { maxRetries: 0 },
      attemptTimeoutMs: Infinity,
      timeoutMs: Infinity,
      hedge: { afterMs: 100 },
      circuitBreaker: { failureThreshold: 1, cooldownMs: 1000 },
    });
    a.failNext(1);
    const first = client.decide(request);
    await clock.advance(0);
    b.pending[0]!.resolve();
    await first; // a's circuit is open
    await clock.advance(1000);

    const probing = client.decide(request); // a is the half-open probe
    await clock.advance(100); // hedge to b
    b.pending[1]!.resolve(); // b wins, a (the probe) is cancelled
    expect((await probing).provider).toBe('b');

    const next = client.decide(request);
    // The probe was cancelled before decide() returned, so its slot is free:
    // this call should be the new probe of a, not skip it as circuit_open.
    await clock.advance(0);
    expect(a.pending).toHaveLength(2);
    a.pending[1]?.resolve();
    b.pending[2]?.resolve();
    const result = await next;
    expect(result.attempts.find((x) => x.target === 'a/mock-model')?.error?.code).not.toBe('circuit_open');
  });
});

describe('backoff is never NaN', () => {
  it('retryDelay stays a finite number', () => {
    const policy = { ...DEFAULT_RETRY_POLICY, maxRetries: 5000, initialDelayMs: 0, jitter: 'none' as const };
    const d = retryDelay(policy, new DecisionError({ code: 'server', message: 'x' }), 1024, () => 0.5);
    expect(d).toBe(0);
  });

  it('no cap with full jitter and random() = 0 gives 0, not NaN', () => {
    const policy = { ...DEFAULT_RETRY_POLICY, maxRetries: 5000, maxDelayMs: Infinity, jitter: 'full' as const };
    expect(retryDelay(policy, new DecisionError({ code: 'server', message: 'x' }), 2000, () => 0)).toBe(0);
    expect(retryDelay({ ...policy, jitter: 'equal' }, new DecisionError({ code: 'server', message: 'x' }), 1, () => 0.5)).toBe(375);
  });
});
