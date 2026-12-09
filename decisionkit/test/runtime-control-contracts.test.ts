/**
 * Runtime-control contracts that earlier suites left unpinned (found by
 * mutation testing): route edits through setPrimary / setFallbacks and the
 * per-call `route` option, provider lifecycle while a named route is
 * active, per-call switches, and what results and hooks report.
 */
import { describe, expect, it } from 'vitest';
import { DecisionError, createDecisionClient, q, type DecisionClientConfig, type DecisionProvider, type SuccessEvent } from '../src/index.js';
import { answer, createMockProvider } from '../src/testing.js';
import { ManualClock, flushMicrotasks } from './helpers/clock.js';

const ask = { input: 'Is this spam?', questions: { spam: q.boolean('Spam?') } };

function setup(providers: Record<string, DecisionProvider>, extra: Partial<DecisionClientConfig> = {}) {
  const clock = new ManualClock();
  const client = createDecisionClient({
    providers,
    route: Object.keys(providers),
    clock,
    random: () => 0.5,
    retry: { jitter: 'none', maxRetries: 0 },
    ...extra,
  });
  return { client, clock };
}

describe('route edits', () => {
  it('setPrimary with a target object applies that object, not the settings the route already had for it', async () => {
    const clock = new ManualClock(false);
    const hang = createMockProvider({ respond: (_r, ctx) => clock.sleep(10_000, ctx.signal).then(() => ({ spam: answer.boolean(0.9) })) });
    const client = createDecisionClient({
      providers: { a: createMockProvider(), b: hang },
      route: ['a', { provider: 'b', attemptTimeoutMs: 5_000 }],
      clock,
      retry: { maxRetries: 0 },
    });
    client.setPrimary({ provider: 'b', attemptTimeoutMs: 50 });
    const pending = client.decide(ask).then((r) => r.provider);
    await clock.advance(50);
    // b timed out after the new 50 ms budget and a answered; the old 5 s budget would still be running.
    await expect(pending).resolves.toBe('a');
    expect(client.status().route).toEqual(['b/mock-model', 'a/mock-model']);
  });

  it("setFallbacks('') leaves just the primary, like setFallbacks([])", () => {
    const { client } = setup({ a: createMockProvider(), b: createMockProvider() });
    client.setFallbacks('  ');
    expect(client.status().route).toEqual(['a/mock-model']);
  });

  it('setFallbacks that repeats the primary keeps it once, at the front', () => {
    const { client } = setup({ a: createMockProvider(), b: createMockProvider(), c: createMockProvider() });
    client.setFallbacks(['c', 'a', 'b']);
    expect(client.status().route).toEqual(['a/mock-model', 'c/mock-model', 'b/mock-model']);
  });

  it('the per-call route option takes a target list, and a route name with surrounding spaces', async () => {
    const a = createMockProvider();
    const b = createMockProvider();
    const { client } = setup({ a, b }, { routes: { spare: ['b'] } });
    expect((await client.decide(ask, { route: ['b', 'a'] })).provider).toBe('b');
    expect((await client.decide(ask, { route: [{ provider: 'b' }] })).provider).toBe('b');
    expect((await client.decide(ask, { route: ' spare ' })).provider).toBe('b');
    expect(a.calls).toHaveLength(0);
  });
});

describe('provider lifecycle', () => {
  it('updateProvider is rolled back when a non-active named route would lose its model', async () => {
    const original = createMockProvider({ defaultModel: 'a-1' });
    const { client } = setup({ a: original, b: createMockProvider() }, { route: ['b'], routes: { spare: ['a'] } });
    expect(() => client.updateProvider('a', createMockProvider({ defaultModel: '' }))).toThrow(/target "a" has no model/);
    expect(client.getProvider('a')).toBe(original);
    expect(client.status().routes).toEqual({ spare: ['a/a-1'] });
    expect((await client.decide(ask, { route: 'spare' })).model).toBe('a-1');
  });

  it('removeProvider works while a named route is active, with or without prune', () => {
    const client = createDecisionClient({
      providers: { a: createMockProvider(), b: createMockProvider(), c: createMockProvider() },
      routes: { main: ['a', 'b'] },
      defaultRoute: 'main',
    });
    client.removeProvider('c'); // unused by any route
    client.removeProvider('b', { prune: true });
    expect(client.status()).toMatchObject({ routeName: 'main', route: ['a/mock-model'], providers: ['a'] });
  });

  it('a removed provider is gone for updateProvider too, and can be added afresh', () => {
    const { client } = setup({ a: createMockProvider(), b: createMockProvider() }, { route: ['a'] });
    client.removeProvider('b');
    expect(() => client.updateProvider('b', createMockProvider())).toThrow(/unknown provider "b"/);
    client.addProvider('b', createMockProvider());
    expect(client.status().providers).toEqual(['a', 'b']);
  });

  it('removing a provider drops its disables, so a provider re-added under the name starts enabled', () => {
    const { client } = setup({ a: createMockProvider(), b: createMockProvider() }, { route: ['a'] });
    client.disable('b');
    client.disable('b/mock-model');
    client.removeProvider('b');
    expect(client.status().disabled).toEqual([]);
    expect(() => client.enable('b')).toThrow(/unknown provider "b"/);
    client.addProvider('b', createMockProvider());
    expect(client.status().disabled).toEqual([]);
  });
});

describe('per-call switches', () => {
  it('escalate: false on a call returns an unsure primary answer without asking the fallback', async () => {
    const b = createMockProvider();
    const { client } = setup(
      { a: createMockProvider({ respond: () => ({ spam: answer.boolean(0.55) }) }), b },
      { escalate: { minConfidence: 0.9 } },
    );
    const result = await client.decide(ask, { escalate: false });
    expect(result).toMatchObject({ provider: 'a', escalated: false });
    expect(b.calls).toHaveLength(0);
  });

  it('hedge: false on a call waits for a slow primary instead of hedging', async () => {
    const clock = new ManualClock(false);
    const a = createMockProvider({ respond: (_r, ctx) => clock.sleep(500, ctx.signal).then(() => ({ spam: answer.boolean(0.9) })) });
    const b = createMockProvider();
    const client = createDecisionClient({ providers: { a, b }, route: ['a', 'b'], clock, hedge: { afterMs: 100 } });
    const pending = client.decide(ask, { hedge: false });
    await clock.advance(500);
    await expect(pending).resolves.toMatchObject({ provider: 'a', hedged: false });
    expect(b.calls).toHaveLength(0);
  });
});

describe('what results, status and hooks report', () => {
  it('status() reports the circuit-breaker settings in effect, as a copy', () => {
    const { client } = setup({ a: createMockProvider() }, { circuitBreaker: { failureThreshold: 7, cooldownMs: 1234 } });
    const snapshot = client.status().settings.circuitBreaker;
    expect(snapshot).toMatchObject({ failureThreshold: 7, cooldownMs: 1234 });
    (snapshot as { failureThreshold: number }).failureThreshold = 1;
    expect(client.status().settings.circuitBreaker.failureThreshold).toBe(7);
  });

  it('result.model is the model the provider reports serving, not only the one requested', async () => {
    const a = createMockProvider({
      defaultModel: 'jev-latest',
      respond: () => ({ model: 'jev-1.14.2', answers: { spam: answer.boolean(0.9) }, usage: {}, raw: {} }),
    });
    const { client } = setup({ a });
    const result = await client.decide(ask);
    expect(result).toMatchObject({ model: 'jev-1.14.2', target: 'a/jev-latest' });
    expect(a.calls[0]?.model).toBe('jev-latest');
  });

  it('a skipped target records its model on the skip error', async () => {
    const { client } = setup({ a: createMockProvider({ defaultModel: 'a-1' }), b: createMockProvider() });
    client.disable('a');
    const result = await client.decide(ask);
    const skipped = result.attempts.find((x) => x.skipped);
    expect(skipped?.error).toBeInstanceOf(DecisionError);
    expect(skipped?.error).toMatchObject({ code: 'configuration', provider: 'a', model: 'a-1' });
  });

  it('attempt records of an unchunked request carry no chunk index', async () => {
    const { client } = setup({ a: createMockProvider() });
    const result = await client.decide(ask);
    expect(result.attempts).toHaveLength(1);
    expect(result.attempts[0]).not.toHaveProperty('chunk');
  });

  it('when an escalated answer is returned, onSuccess reports its own attempt and duration, not the failed fallback\'s', async () => {
    const clock = new ManualClock();
    const a = createMockProvider({ respond: (_r, ctx) => clock.sleep(100, ctx.signal).then(() => ({ spam: answer.boolean(0.55) })) });
    const b = createMockProvider({ failures: ['server', 'server'] });
    const client = createDecisionClient({
      providers: { a, b },
      route: ['a', 'b'],
      clock,
      random: () => 0.5,
      retry: { jitter: 'none', maxRetries: 1, initialDelayMs: 10 },
      escalate: { minConfidence: 0.9 },
    });
    const successes: SuccessEvent[] = [];
    client.on({ onSuccess: (e) => successes.push(e) });
    const pending = client.decide(ask);
    await clock.advance(100);
    await flushMicrotasks();
    await clock.advance(10);
    const result = await pending;
    expect(result).toMatchObject({ provider: 'a', escalated: true });
    expect(b.calls.map((c) => c.attempt)).toEqual([1, 2]);
    expect(successes).toHaveLength(1);
    expect(successes[0]).toMatchObject({ attempt: 1, durationMs: 100, targetIndex: 0 });
  });
});
