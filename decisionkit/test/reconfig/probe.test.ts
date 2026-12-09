/**
 * Circuit-breaker probe permits are never leaked (abort, deadline, hedge,
 * escalation, reset, provider changes), and stale outcomes are not charged.
 */
import { describe, expect, it } from 'vitest';
import { DecisionError, createDecisionClient, type DecisionClientConfig } from '../../src/index.js';
import { createMockProvider } from '../../src/testing.js';
import { ManualClock, flushMicrotasks } from '../helpers/clock.js';
import { request, scripted } from './helpers.js';

async function halfOpen(extra: Partial<DecisionClientConfig> = {}) {
  const clock = new ManualClock(false);
  const a = scripted('a');
  const b = scripted('b');
  const client = createDecisionClient({
    providers: { a: a.provider, b: b.provider },
    route: ['a', 'b'],
    clock,
    retry: { maxRetries: 0 },
    circuitBreaker: { failureThreshold: 1, cooldownMs: 1_000 },
    ...extra,
  });
  a.failNext(1);
  const first = client.decide(request);
  await flushMicrotasks();
  b.pending.shift()!.resolve();
  await first;
  expect(client.status().targets[0]!.circuit.state).toBe('open');
  await clock.advance(1_000);
  expect(client.status().targets[0]!.circuit.state).toBe('half_open');
  return { client, clock, a, b };
}

/** After the probing call is over: the next call must be able to probe a (no leaked permit). */
async function expectProbeAdmitted(ctx: Awaited<ReturnType<typeof halfOpen>>) {
  const { client, clock, a, b } = ctx;
  await clock.advance(1_000); // past any re-opened cooldown
  const before = a.pending.length;
  const p = client.decide(request, { hedge: false });
  await flushMicrotasks();
  if (a.pending.length === before) {
    // a was skipped: answer from b to let the call end, then fail the assertion
    b.pending[b.pending.length - 1]?.resolve();
    await p.catch(() => {});
    throw new Error(`probe not admitted; circuit=${JSON.stringify(client.status().targets[0]!.circuit)}`);
  }
  a.pending[a.pending.length - 1]!.resolve();
  expect((await p).provider).toBe('a');
  expect(client.status().targets[0]!.circuit.state).toBe('closed');
}

describe('probe permits are never leaked', () => {
  it('caller abort during the probe', async () => {
    const ctx = await halfOpen();
    const ac = new AbortController();
    const p = ctx.client.decide(request, { signal: ac.signal });
    await flushMicrotasks();
    expect(ctx.a.pending).toHaveLength(1);
    ac.abort();
    await expect(p).rejects.toMatchObject({ code: 'aborted' });
    await expectProbeAdmitted(ctx);
  });

  it('call deadline during the probe', async () => {
    const ctx = await halfOpen();
    const p = ctx.client.decide(request, { timeoutMs: 50, attemptTimeoutMs: 1e6 });
    const settled = p.catch((e) => e);
    await ctx.clock.advance(50);
    expect((await settled).code).toBe('timeout');
    await expectProbeAdmitted(ctx);
  });

  it('caller abort during the probe’s retry backoff', async () => {
    const ctx = await halfOpen();
    ctx.a.failNext(1);
    const ac = new AbortController();
    const p = ctx.client.decide(request, { signal: ac.signal, retry: { maxRetries: 2, initialDelayMs: 100, jitter: 'none' } });
    await flushMicrotasks();
    ac.abort();
    await expect(p).rejects.toMatchObject({ code: 'aborted' });
    await expectProbeAdmitted(ctx);
  });

  it('probe hedged away by a faster fallback', async () => {
    const ctx = await halfOpen();
    const p = ctx.client.decide(request, { hedge: { afterMs: 10 } });
    await ctx.clock.advance(10);
    expect(ctx.a.pending).toHaveLength(1);
    ctx.b.pending[ctx.b.pending.length - 1]!.resolve();
    expect((await p).provider).toBe('b');
    expect(ctx.a.pending[0]!.aborted).toBe(true);
    await expectProbeAdmitted(ctx);
  });

  it('probe cancelled because an earlier target failed terminally (hedge after it)', async () => {
    const clock = new ManualClock(false);
    const z = scripted('z');
    const a = scripted('a');
    const client = createDecisionClient({
      providers: { z: z.provider, a: a.provider },
      route: ['z', 'a'],
      clock,
      retry: { maxRetries: 0 },
      circuitBreaker: { failureThreshold: 1, cooldownMs: 1_000 },
      fallbackOn: ['server', 'timeout'],
    });
    a.failNext(1);
    await client.decide(request, { route: ['a'] }).catch(() => {});
    expect(client.status().targets[1]!.circuit.state).toBe('open');
    await clock.advance(1_000);
    const p = client.decide(request, { hedge: { afterMs: 10 } });
    const settled = p.catch((e) => e);
    await clock.advance(10);
    expect(a.pending).toHaveLength(1); // a is the probe, as the hedge
    z.pending[z.pending.length - 1]!.reject(new DecisionError({ code: 'invalid_request', message: 'no' }));
    expect(await settled).toMatchObject({ code: 'invalid_request' });
    await clock.advance(1_000);
    const q2 = client.decide(request, { route: ['a'] });
    await flushMicrotasks();
    expect(a.pending).toHaveLength(2);
    a.pending[1]!.resolve();
    await q2;
  });

  it('probe answers unsure and escalates (then the fallback answers)', async () => {
    const ctx = await halfOpen({ escalate: { minConfidence: 0.8 } });
    const p = ctx.client.decide(request);
    await flushMicrotasks();
    ctx.a.pending[0]!.resolve(0.55);
    await flushMicrotasks();
    ctx.b.pending[ctx.b.pending.length - 1]!.resolve();
    expect((await p).provider).toBe('b');
    expect(ctx.client.status().targets[0]!.circuit.state).toBe('closed');
  });

  it('probe hits a non-counting error (invalid_request): target answered, circuit closes', async () => {
    const ctx = await halfOpen();
    ctx.a.failNext(1, 'invalid_request');
    const p = ctx.client.decide(request);
    await flushMicrotasks();
    ctx.b.pending[ctx.b.pending.length - 1]!.resolve();
    await p;
    expect(ctx.client.status().targets[0]!.circuit.state).toBe('closed');
  });

  it('probe hits an attempt timeout: circuit re-opens (counts), and later admits a new probe', async () => {
    const ctx = await halfOpen({ attemptTimeoutMs: 20 });
    const p = ctx.client.decide(request);
    await ctx.clock.advance(20);
    await flushMicrotasks();
    expect(ctx.client.status().targets[0]!.circuit.state).toBe('open');
    ctx.b.pending[ctx.b.pending.length - 1]!.resolve();
    await p;
    await expectProbeAdmitted(ctx);
  });

  it('resetCircuits during the probe, then the probe is hedged away', async () => {
    const ctx = await halfOpen();
    const p = ctx.client.decide(request, { hedge: { afterMs: 10 } });
    await ctx.clock.advance(10);
    ctx.client.resetCircuits();
    expect(ctx.client.status().targets[0]!.circuit.state).toBe('closed');
    ctx.b.pending[ctx.b.pending.length - 1]!.resolve();
    await p;
    expect(ctx.client.status().targets[0]!.circuit).toEqual({ state: 'closed', consecutiveFailures: 0 });
    await expectProbeAdmitted(ctx);
  });

  it('resetCircuits during the probe, then the (stale) probe fails: a just-reset circuit is not charged', async () => {
    const ctx = await halfOpen();
    const p = ctx.client.decide(request);
    await flushMicrotasks();
    ctx.client.resetCircuits('a');
    ctx.a.pending[0]!.reject(new DecisionError({ code: 'server', message: 'x', retryable: true }));
    await flushMicrotasks();
    ctx.b.pending[ctx.b.pending.length - 1]!.resolve();
    await p;
    // threshold 1: the stale failure re-opened the circuit the operator just reset.
    expect(ctx.client.status().targets[0]!.circuit.state).toBe('closed');
  });

  it('configure(circuitBreaker.enabled false -> true) during the probe, then the probe is aborted', async () => {
    const ctx = await halfOpen();
    const ac = new AbortController();
    const p = ctx.client.decide(request, { signal: ac.signal });
    await flushMicrotasks();
    ctx.client.configure({ circuitBreaker: { enabled: false } });
    ctx.client.configure({ circuitBreaker: { enabled: true } });
    ac.abort();
    await p.catch(() => {});
    await expectProbeAdmitted(ctx);
  });

  it('removeProvider(prune) mid-probe then re-add: the re-added provider is probe-able / closed', async () => {
    const ctx = await halfOpen();
    const ac = new AbortController();
    const p = ctx.client.decide(request, { signal: ac.signal });
    await flushMicrotasks();
    ctx.client.removeProvider('a', { prune: true });
    ac.abort();
    await p.catch(() => {});
    ctx.client.addProvider('a', ctx.a.provider);
    ctx.client.setPrimary('a');
    await expectProbeAdmitted(ctx);
  });

  it('status() while the probe is in flight reports half_open; concurrent calls skip a', async () => {
    const ctx = await halfOpen();
    const p = ctx.client.decide(request);
    await flushMicrotasks();
    expect(ctx.client.status().targets[0]!.circuit.state).toBe('half_open');
    const other = ctx.client.decide(request);
    await flushMicrotasks();
    expect(ctx.a.pending).toHaveLength(1);
    ctx.b.pending[ctx.b.pending.length - 1]!.resolve();
    expect((await other).attempts[0]).toMatchObject({ skipped: true, error: { code: 'circuit_open' } });
    ctx.a.pending[0]!.resolve();
    await p;
    expect(ctx.client.status().targets[0]!.circuit.state).toBe('closed');
  });

  it('a provider ignoring abort: caller abort still releases the probe', async () => {
    const clock = new ManualClock(false);
    let n = 0;
    const deaf = createMockProvider({
      respond: () => {
        n++;
        if (n === 1) throw new DecisionError({ code: 'server', message: 'x', retryable: true });
        return new Promise(() => {});
      },
    });
    const client = createDecisionClient({ providers: { a: deaf, b: createMockProvider() }, route: ['a', 'b'], clock, retry: { maxRetries: 0 }, circuitBreaker: { failureThreshold: 1, cooldownMs: 1 } });
    await client.decide(request);
    await clock.advance(1);
    const ac = new AbortController();
    const p = client.decide(request, { signal: ac.signal });
    await flushMicrotasks();
    ac.abort();
    await p.catch(() => {});
    expect(client.status().targets[0]!.circuit.state).toBe('half_open');
    const p2 = client.decide(request, { attemptTimeoutMs: 5 });
    await clock.advance(5);
    await p2;
    expect(n).toBe(3); // the second probe was admitted
  });
});
