/**
 * Hedging and policy objects under runtime reconfiguration: a target enabled
 * mid-call is hedged to; policy objects are snapshotted when stored.
 */
import { describe, expect, it } from 'vitest';
import { DecisionError, createDecisionClient, type HedgePolicy } from '../../src/index.js';
import { createMockProvider } from '../../src/testing.js';
import { ManualClock, flushMicrotasks } from '../helpers/clock.js';
import { request, scripted } from './helpers.js';

describe('hedging vs runtime changes', () => {
  it('enable() of a later target mid-call: the hedge to it fires (it was not reached yet)', async () => {
    const clock = new ManualClock(false);
    const a = scripted('a');
    const b = scripted('b');
    const client = createDecisionClient({ providers: { a: a.provider, b: b.provider }, route: ['a', 'b'], clock, hedge: { afterMs: 100 }, attemptTimeoutMs: 10_000 });
    client.disable('b');
    const p = client.decide(request);
    await clock.advance(50);
    client.enable('b');
    // The hedge delay still counts from a's launch: b starts at t=100, not t=150.
    await clock.advance(49);
    expect(b.pending).toHaveLength(0);
    await clock.advance(1);
    expect(b.pending).toHaveLength(1);
    b.pending[0]?.resolve();
    a.pending[0]!.resolve();
    await p;
  });

  it('while every later target is disabled, the call waits without a timer (afterMs: 0 cannot spin)', async () => {
    const clock = new ManualClock(false);
    const a = scripted('a');
    const b = scripted('b');
    const client = createDecisionClient({ providers: { a: a.provider, b: b.provider }, route: ['a', 'b'], clock, hedge: { afterMs: 0 }, attemptTimeoutMs: Infinity, timeoutMs: Infinity });
    client.disable('b');
    const p = client.decide(request);
    await clock.advance(1_000);
    expect(clock.pendingTimers).toBe(0);
    expect(b.pending).toHaveLength(0);
    client.enable('b');
    await clock.advance(0);
    expect(b.pending).toHaveLength(1); // afterMs has long passed: hedged at once
    a.pending[0]!.resolve();
    const result = await p;
    expect(result.provider).toBe('a');
    expect(b.pending[0]!.aborted).toBe(true);
  });

  it('disable() of the hedge target while the hedge timer runs: next enabled one is hedged, disabled one recorded as skipped', async () => {
    const clock = new ManualClock(false);
    const a = scripted('a');
    const b = scripted('b');
    const c = scripted('c');
    const client = createDecisionClient({ providers: { a: a.provider, b: b.provider, c: c.provider }, route: ['a', 'b', 'c'], clock, hedge: { afterMs: 100 } });
    const hedges: string[] = [];
    client.on({ onHedge: (e) => hedges.push(e.to.label) });
    const p = client.decide(request);
    await clock.advance(50);
    client.disable('b');
    await clock.advance(50);
    expect(c.pending).toHaveLength(1);
    expect(hedges).toEqual(['c/mock-model']);
    c.pending[0]!.resolve();
    const r = await p;
    expect(r.provider).toBe('c');
    expect(r.attempts.map((x) => [x.target, x.skipped ?? false])).toEqual(expect.arrayContaining([['b/mock-model', true]]));
  });

  it('configure({hedge:false}) and configure({hedge:{afterMs:1}}) mid-call do not change the running call', async () => {
    const clock = new ManualClock(false);
    const a = scripted('a');
    const b = scripted('b');
    const client = createDecisionClient({ providers: { a: a.provider, b: b.provider }, route: ['a', 'b'], clock, hedge: { afterMs: 100 } });
    const p1 = client.decide(request);
    client.configure({ hedge: false });
    const p2 = client.decide(request);
    await clock.advance(100);
    expect(b.pending).toHaveLength(1); // only p1 hedged
    client.configure({ hedge: { afterMs: 1 } });
    await clock.advance(10);
    expect(b.pending).toHaveLength(1);
    for (const x of [...a.pending, ...b.pending]) x.resolve();
    await Promise.all([p1, p2]);
  });

  it('the hedge policy object passed to configure() is snapshotted (mutating it later does not affect in-flight calls)', async () => {
    const clock = new ManualClock(false);
    const a = scripted('a');
    const b = scripted('b');
    const policy: HedgePolicy = { afterMs: 1_000 };
    const client = createDecisionClient({ providers: { a: a.provider, b: b.provider }, route: ['a', 'b'], clock, attemptTimeoutMs: 1e6 });
    client.configure({ hedge: policy });
    const p = client.decide(request);
    await flushMicrotasks();
    (policy as { afterMs: number }).afterMs = -5; // never validated
    expect(client.status().settings.hedge).toEqual({ afterMs: 1_000 }); // actual: { afterMs: -5 }
    const p2 = client.decide(request); // a new call hedges at once with the unvalidated -5
    await flushMicrotasks();
    expect(b.pending).toHaveLength(0);
    for (const x of [...a.pending, ...b.pending]) x.resolve();
    await Promise.all([p, p2]);
  });

  it('the escalate policy object is snapshotted too', async () => {
    const a = createMockProvider({ respond: () => ({ spam: { type: 'boolean', probability: 0.6 } }) });
    const b = createMockProvider();
    const policy = { minConfidence: 0.5 };
    const client = createDecisionClient({ providers: { a, b }, route: ['a', 'b'], escalate: policy });
    policy.minConfidence = 7; // invalid, never validated
    expect(client.status().settings.escalate).toEqual({ minConfidence: 0.5 });
    expect((await client.decide(request)).provider).toBe('a');
  });

  it('fallbackOn array passed to configure() is snapshotted', async () => {
    const a = createMockProvider({ failures: ['server'] });
    const b = createMockProvider();
    const codes = ['timeout'] as Array<'timeout' | 'server'>;
    const client = createDecisionClient({ providers: { a, b }, route: ['a', 'b'], retry: { maxRetries: 0 } });
    client.configure({ fallbackOn: codes });
    codes.push('server');
    await expect(client.decide(request)).rejects.toMatchObject({ code: 'server' });
  });
});

describe('concurrent calls and configure() between them', () => {
  it('each call keeps its own retry/attemptTimeout/route; status reflects the latest configure', async () => {
    const clock = new ManualClock(false);
    const a = scripted('a');
    const b = scripted('b');
    const client = createDecisionClient({ providers: { a: a.provider, b: b.provider }, route: ['a', 'b'], clock, retry: { maxRetries: 0 }, attemptTimeoutMs: 100 });
    const p1 = client.decide(request); // a then b, 100ms attempts, no retry
    client.configure({ attemptTimeoutMs: 1_000, retry: { maxRetries: 1, initialDelayMs: 0, jitter: 'none' } });
    client.setRoute(['b', 'a']);
    const p2 = client.decide(request); // b then a, 1000ms attempts, 1 retry
    const p3 = client.decide(request, { route: ['a'], attemptTimeoutMs: 10 }).catch((e) => e);
    await clock.advance(10);
    await flushMicrotasks();
    // p3's a attempt timed out after 10ms -> then retry (client retry 1) -> another a attempt
    await clock.advance(90);
    // p1's a timed out at 100ms -> b
    expect(b.pending.length).toBe(2); // p2's b, p1's b
    for (const x of [...a.pending, ...b.pending]) if (!x.aborted) x.resolve();
    const [r1, r2] = await Promise.all([p1, p2, p3]);
    expect(r1.attempts[0]).toMatchObject({ target: 'a/mock-model', error: { code: 'timeout' } });
    expect(r1.provider).toBe('b');
    expect(r2.provider).toBe('b');
    expect(client.status().settings.attemptTimeoutMs).toBe(1_000);
  });

  it('a call started inside onAttempt of another call after configure() uses the new settings', async () => {
    const a = createMockProvider({ failures: ['server', 'server'] });
    const b = createMockProvider();
    const client = createDecisionClient({ providers: { a, b }, route: ['a', 'b'], retry: { maxRetries: 0 } });
    let inner: Promise<unknown> | undefined;
    const off = client.on({
      onAttempt: () => {
        off();
        client.configure({ fallbackOn: ['timeout'] });
        inner = client.decide(request);
      },
    });
    const outer = await client.decide(request);
    expect(outer.provider).toBe('b'); // outer keeps default fallbackOn
    await expect(inner).rejects.toMatchObject({ code: 'server' });
  });
});

describe('escalation vs runtime changes', () => {
  it('removeProvider(prune) of the next target while escalating', async () => {
    const a = scripted('a');
    const b = scripted('b');
    const client = createDecisionClient({ providers: { a: a.provider, b: b.provider }, route: ['a', 'b'], escalate: { minConfidence: 0.8 } });
    client.on({ onEscalate: () => client.removeProvider('b', { prune: true }) });
    const p = client.decide(request);
    await flushMicrotasks();
    a.pending[0]!.resolve(0.55);
    const r = await p;
    expect(r.provider).toBe('a');
    expect(r.escalated).toBe(true);
  });

  it('disable of the running escalation target is ignored for that attempt; call ends with confident answer', async () => {
    const a = scripted('a');
    const b = scripted('b');
    const client = createDecisionClient({ providers: { a: a.provider, b: b.provider }, route: ['a', 'b'], escalate: { minConfidence: 0.8 } });
    const p = client.decide(request);
    await flushMicrotasks();
    a.pending[0]!.resolve(0.55);
    await flushMicrotasks();
    client.disable('b');
    b.pending[0]!.resolve(0.95);
    expect((await p).provider).toBe('b');
  });
});

void DecisionError;
