/**
 * removeProvider / updateProvider while a target is running: attempts and
 * events name the target that ran; a rotated key is not locked out by old failures.
 */
import { describe, expect, it } from 'vitest';
import { DecisionError, createDecisionClient } from '../../src/index.js';
import { createMockProvider } from '../../src/testing.js';
import { ManualClock, flushMicrotasks } from '../helpers/clock.js';
import { request, scripted } from './helpers.js';

describe('provider changes to the running target', () => {
  it('removeProvider(prune) of a running hedged target: its cancelled attempt is still in result.attempts', async () => {
    const clock = new ManualClock(false);
    const a = scripted('a');
    const b = scripted('b');
    const client = createDecisionClient({ providers: { a: a.provider, b: b.provider }, route: ['a', 'b'], clock, hedge: { afterMs: 10 } });
    const p = client.decide(request);
    await clock.advance(10);
    expect(a.pending).toHaveLength(1);
    expect(b.pending).toHaveLength(1);
    client.removeProvider('a', { prune: true });
    b.pending[0]!.resolve();
    const r = await p;
    expect(r.provider).toBe('b');
    expect(r.attempts.map((x) => x.target).sort()).toEqual(['a/mock-model', 'b/mock-model']);
  });

  it('updateProvider changing defaultModel of a running hedged target: its cancelled attempt is still in result.attempts', async () => {
    const clock = new ManualClock(false);
    const a = scripted('a');
    const b = scripted('b');
    const client = createDecisionClient({ providers: { a: a.provider, b: b.provider }, route: ['a', 'b'], clock, hedge: { afterMs: 10 } });
    const p = client.decide(request);
    await clock.advance(10);
    client.updateProvider('a', { ...a.provider, defaultModel: 'v2' } as never);
    b.pending[0]!.resolve();
    const r = await p;
    expect(r.attempts.map((x) => x.target).sort()).toEqual(['a/mock-model', 'b/mock-model']);
  });

  it('removeProvider(prune) of the running target, which then fails: onFallback.from names the target that ran', async () => {
    const a = scripted('a');
    const b = createMockProvider();
    const client = createDecisionClient({ providers: { a: a.provider, b }, route: ['a', 'b'], retry: { maxRetries: 0 } });
    const froms: unknown[] = [];
    client.on({ onFallback: (e) => froms.push(e.from) });
    const p = client.decide(request);
    await flushMicrotasks();
    client.removeProvider('a', { prune: true });
    a.pending[0]!.reject(new Error('boom'));
    const r = await p;
    expect(r.provider).toBe('b');
    expect(froms).toEqual([{ label: 'a/mock-model', provider: 'a', model: 'mock-model' }]);
  });

  it('removeProvider then addProvider with the same name: the new provider is not still disabled', () => {
    const client = createDecisionClient({ providers: { a: createMockProvider(), b: createMockProvider() }, route: ['a', 'b'] });
    client.disable('b');
    client.removeProvider('b', { prune: true });
    expect(client.status().disabled).toEqual([]); // stale: ['b'] though b no longer exists
  });

  it('re-added provider inherits the disable of its removed namesake', async () => {
    const client = createDecisionClient({ providers: { a: createMockProvider({ failures: ['server'] }), b: createMockProvider() }, route: ['a', 'b'], retry: { maxRetries: 0 } });
    client.disable('b');
    client.removeProvider('b', { prune: true });
    client.addProvider('b', createMockProvider());
    client.setFallbacks(['b']);
    expect(client.status().targets.find((t) => t.provider === 'b')!.enabled).toBe(true);
  });

  it('updateProvider (key rotation) resets the circuit, but failures of calls that used the OLD config re-open it', async () => {
    const clock = new ManualClock(false);
    const a = scripted('a');
    const b = createMockProvider();
    const client = createDecisionClient({
      providers: { a: a.provider, b },
      route: ['a', 'b'],
      clock,
      retry: { maxRetries: 0 },
      circuitBreaker: { failureThreshold: 2, cooldownMs: 60_000 },
    });
    const calls = [client.decide(request), client.decide(request)];
    await flushMicrotasks();
    expect(a.pending).toHaveLength(2);
    // Rotate the key: a fresh provider instance; README: "resets its circuits".
    const fresh = createMockProvider();
    client.updateProvider('a', fresh);
    // The two calls still running on the old key now fail with authentication.
    for (const p of a.pending) p.reject(new DecisionError({ code: 'authentication', message: 'bad key' }));
    await Promise.all(calls);
    // The rotated provider is healthy, but the circuit was opened by the old instance's failures.
    expect(client.status().targets[0]!.circuit.state).toBe('closed');
    const r = await client.decide(request);
    expect(r.provider).toBe('a');
  });
});
