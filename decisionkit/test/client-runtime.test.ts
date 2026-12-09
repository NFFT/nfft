/**
 * Runtime control surface and routing policies in detail: named routes,
 * provider lifecycle, circuit resets, status(), configure(), fallback and
 * escalation policies, time accounting and chunk merging.
 */
import { describe, expect, it } from 'vitest';
import {
  AllTargetsFailedError,
  DecisionError,
  createDecisionClient,
  q,
  type DecisionClientConfig,
  type DecisionProvider,
} from '../src/index.js';
import { answer, createMockProvider, type MockProvider } from '../src/testing.js';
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

const spam = (p: number) => () => ({ spam: answer.boolean(p) });

/** Answers after `ms` of virtual time (via the client's clock). */
function slow(clock: ManualClock, ms: number, p = 0.9): MockProvider {
  return createMockProvider({
    respond: async (_req, ctx) => {
      await clock.sleep(ms, ctx.signal);
      return { spam: answer.boolean(p) };
    },
  });
}

describe('named routes', () => {
  it('defaultRoute activates a named route, which follows later redefinitions', async () => {
    const a = createMockProvider();
    const b = createMockProvider();
    const client = createDecisionClient({ providers: { a, b }, routes: { main: ['a'], spare: ['b'] }, defaultRoute: 'main' });

    expect(client.status()).toMatchObject({ routeName: 'main', route: ['a/mock-model'], routes: { main: ['a/mock-model'], spare: ['b/mock-model'] } });
    client.defineRoute('main', ['b', 'a']);
    expect(client.status().route).toEqual(['b/mock-model', 'a/mock-model']);
    expect((await client.decide(ask)).provider).toBe('b');
  });

  it('the active named route cannot be removed; others can', () => {
    const { client } = setup({ a: createMockProvider(), b: createMockProvider() }, { routes: { x: ['a'], y: ['b'] } });
    client.useRoute('x');
    expect(() => client.removeRoute('x')).toThrow(/route "x" is active/);
    client.removeRoute('y');
    expect(Object.keys(client.status().routes)).toEqual(['x']);
    expect(() => client.useRoute('y')).toThrow(/unknown route "y" \(known routes: /);
  });

  it('setRoute leaves named-route mode', () => {
    const { client } = setup({ a: createMockProvider(), b: createMockProvider() }, { routes: { x: ['a'] } });
    client.useRoute('x');
    client.setRoute('b');
    expect(client.status()).toMatchObject({ routeName: undefined, route: ['b/mock-model'] });
  });
});

describe('provider lifecycle', () => {
  it('addProvider refuses an existing name; updateProvider an unknown one', () => {
    const { client } = setup({ a: createMockProvider() });
    expect(() => client.addProvider('a', createMockProvider())).toThrow(/already exists; use updateProvider/);
    expect(() => client.updateProvider('zzz', createMockProvider())).toThrow(/unknown provider "zzz"/);
    expect(() => client.updateProvider('a', { apiKey: 'k' })).toThrow(/custom instance; pass a new instance/);
  });

  it('removeProvider with prune drops it from the active and named routes, its circuits and status', async () => {
    const a = createMockProvider({ failures: ['server'] });
    const b = createMockProvider();
    const { client } = setup({ a, b }, { routes: { onlyA: ['a', 'b'], onlyB: ['b'] } });
    await client.decide(ask); // records a's failure

    client.removeProvider('a', { prune: true });

    const status = client.status();
    expect(status.providers).toEqual(['b']);
    expect(status.route).toEqual(['b/mock-model']);
    expect(status.routes).toEqual({ onlyA: ['b/mock-model'], onlyB: ['b/mock-model'] });
    expect(status.targets.map((t) => t.label)).toEqual(['b/mock-model']);
    expect(client.getProvider('a')).toBeUndefined();
  });

  it('removeProvider names every route that still uses it, and is a no-op for unknown names', () => {
    const { client } = setup({ a: createMockProvider(), b: createMockProvider() }, { routes: { r1: ['a'], r2: ['b'], r3: ['a', 'b'] } });
    expect(() => client.removeProvider('a')).toThrow(/used by route\(s\) <active route>, r1, r3; pass \{ prune: true \}/);
    expect(() => client.removeProvider('a', { prune: true })).toThrow(/would leave route "r1" empty/);
    expect(client.status().providers).toEqual(['a', 'b']); // nothing changed
    client.removeProvider('nope');
    client.addProvider('c', createMockProvider());
    client.removeProvider('c'); // unused: no prune needed
    expect(client.status().providers).toEqual(['a', 'b']);
  });
});

describe('circuits and status()', () => {
  async function opened() {
    const failing = () => createMockProvider({ failures: Array(10).fill('server') });
    const setupResult = setup(
      { a: failing(), b: failing(), c: createMockProvider() },
      { route: ['a', 'a/second', 'b', 'c'], circuitBreaker: { failureThreshold: 1, cooldownMs: 60_000 } },
    );
    await setupResult.client.decide(ask);
    return setupResult;
  }
  const states = (client: Awaited<ReturnType<typeof opened>>['client']) =>
    Object.fromEntries(client.status().targets.map((t) => [t.label, t.circuit.state]));

  it('resetCircuits targets one label, one provider, or everything', async () => {
    const { client } = await opened();
    expect(states(client)).toEqual({ 'a/mock-model': 'open', 'a/second': 'open', 'b/mock-model': 'open', 'c/mock-model': 'closed' });
    client.resetCircuits('a/second');
    expect(states(client)).toMatchObject({ 'a/mock-model': 'open', 'a/second': 'closed', 'b/mock-model': 'open' });
    client.resetCircuits('a');
    expect(states(client)).toMatchObject({ 'a/mock-model': 'closed', 'b/mock-model': 'open' });
    client.resetCircuits();
    expect(states(client)['b/mock-model']).toBe('closed');
  });

  it('status lists targets of every route with their enabled flag and circuit', async () => {
    const { client } = setup({ a: createMockProvider(), b: createMockProvider() }, { routes: { other: ['b/x'] } });
    client.disable('b');
    expect(client.status()).toMatchObject({
      disabled: ['b'],
      targets: [
        { label: 'a/mock-model', provider: 'a', model: 'mock-model', enabled: true, circuit: { state: 'closed', consecutiveFailures: 0 } },
        { label: 'b/mock-model', enabled: false },
        { label: 'b/x', model: 'x', enabled: false },
      ],
    });
  });
});

describe('configure()', () => {
  it('changes circuit thresholds of existing breakers', async () => {
    const a = createMockProvider({ failures: Array(10).fill('server') });
    const b = createMockProvider();
    const { client } = setup({ a, b }, { circuitBreaker: { failureThreshold: 3 } });
    await client.decide(ask);
    expect(client.status().targets[0]!.circuit).toMatchObject({ state: 'closed', consecutiveFailures: 1 });
    client.configure({ circuitBreaker: { failureThreshold: 2 } });
    await client.decide(ask);
    expect(client.status().targets[0]!.circuit.state).toBe('open');
  });

  it('timeoutMs: Infinity removes the overall deadline, undefined keeps it; escalate/hedge can be set and cleared', async () => {
    const { client, clock } = setup({ a: createMockProvider() }, { timeoutMs: 1000 });
    client.configure({ timeoutMs: undefined });
    expect(client.status().settings.timeoutMs).toBe(1000);
    client.configure({ timeoutMs: Infinity, escalate: { minConfidence: 0.5 }, hedge: { afterMs: 10 }, fallbackOn: ['server'], maxConcurrentChunks: 2 });
    expect(client.status().settings).toMatchObject({ timeoutMs: Infinity, escalate: { minConfidence: 0.5 }, hedge: { afterMs: 10 }, fallbackOn: ['server'], maxConcurrentChunks: 2 });
    client.configure({ escalate: undefined, hedge: undefined }); // undefined: unchanged
    expect(client.status().settings).toMatchObject({ escalate: { minConfidence: 0.5 }, hedge: { afterMs: 10 } });
    client.configure({ escalate: false, hedge: false }); // false: off
    expect(client.status().settings).toMatchObject({ escalate: undefined, hedge: undefined });
    await client.decide(ask);
    expect(clock.pendingTimers).toBe(0);
  });

  it('an invalid patch changes nothing', () => {
    const { client } = setup({ a: createMockProvider() });
    const before = client.status().settings;
    expect(() => client.configure({ attemptTimeoutMs: 5, retry: { maxRetries: -1 } })).toThrow(/maxRetries/);
    expect(() => client.configure({ hedge: { afterMs: 5, maxParallel: 0 } })).toThrow(/maxParallel/);
    expect(() => client.configure({ circuitBreaker: { failureThreshold: 0 } })).toThrow(/failureThreshold/);
    expect(client.status().settings).toEqual(before);
  });
});

describe('fallback policy', () => {
  it('a predicate decides per error; a throwing predicate means "do not fall back"', async () => {
    const a = createMockProvider({ failures: ['authentication', 'server'] });
    const b = createMockProvider();
    const seen: string[] = [];
    const { client } = setup({ a, b }, {
      fallbackOn: (e) => {
        seen.push(e.code);
        if (e.code === 'server') throw new Error('policy bug');
        return true;
      },
    });
    expect((await client.decide(ask)).provider).toBe('b');
    await expect(client.decide(ask)).rejects.toMatchObject({ code: 'server' });
    expect(seen).toEqual(['authentication', 'server']);
  });

  it('a caller abort never falls back, even if the policy says so', async () => {
    const a = createMockProvider({ respond: (_r, ctx) => new Promise((_, reject) => ctx.signal.addEventListener('abort', () => reject(ctx.signal.reason))) });
    const b = createMockProvider();
    const { client } = setup({ a, b }, { fallbackOn: () => true });
    const controller = new AbortController();
    const pending = client.decide(ask, { signal: controller.signal });
    await flushMicrotasks();
    controller.abort();
    await expect(pending).rejects.toMatchObject({ code: 'aborted' });
    expect(b.calls).toHaveLength(0);
  });
});

describe('escalation policy details', () => {
  it('an uncertain multi-select option triggers escalation; a confident one does not', async () => {
    const questions = { tags: q.multi('Tags?', ['x', 'y']) };
    const run = async (py: number) => {
      const a = createMockProvider({ respond: () => ({ 'tags[0]': answer.boolean(0.99), 'tags[1]': answer.boolean(py) }) });
      const b = createMockProvider();
      const { client } = setup({ a, b }, { escalate: { minConfidence: 0.9 } });
      return (await client.decide({ input: 'x', questions })).provider;
    };
    expect(await run(0.05)).toBe('a'); // confidently "no"
    expect(await run(0.5)).toBe('b');
  });

  it('a refusal (with allowRefusals) asks the next target', async () => {
    const a = createMockProvider({ respond: () => ({ spam: answer.refusal() }) });
    const b = createMockProvider({ respond: spam(0.95) });
    const { client } = setup({ a, b }, { escalate: { minConfidence: 0.5 } });
    const result = await client.decide(ask, { allowRefusals: true });
    expect(result).toMatchObject({ provider: 'b', escalated: true, answers: { spam: { probability: 0.95 } } });
  });

  it('a confidence exactly at the threshold is enough', async () => {
    const a = createMockProvider({ respond: spam(0.8) });
    const b = createMockProvider();
    const { client } = setup({ a, b }, { escalate: { minConfidence: 0.8 } });
    expect((await client.decide(ask)).provider).toBe('a');
  });

  it('when every target is unsure, the last answer is returned and marked escalated', async () => {
    const providers = { a: createMockProvider({ respond: spam(0.6) }), b: createMockProvider({ respond: spam(0.7) }), c: createMockProvider({ respond: spam(0.65) }) };
    const { client } = setup(providers, { escalate: { minConfidence: 0.9 } });
    const result = await client.decide(ask);
    expect(result).toMatchObject({ provider: 'c', targetIndex: 2, escalated: true });
    expect(result.attempts.map((a) => a.escalated ?? false)).toEqual([true, true, false]);
  });

  it('a throwing predicate never escalates', async () => {
    const b = createMockProvider();
    const { client } = setup({ a: createMockProvider({ respond: spam(0.5) }), b }, {
      escalate: () => {
        throw new Error('bug');
      },
    });
    expect((await client.decide(ask)).provider).toBe('a');
    expect(b.calls).toHaveLength(0);
  });

  it('a non-fallback error after an escalation returns the earlier answer', async () => {
    const a = createMockProvider({ respond: spam(0.6) });
    const b = createMockProvider({ failures: ['invalid_request'] });
    const { client } = setup({ a, b }, { escalate: { minConfidence: 0.9 }, fallbackOn: ['server'] });
    const result = await client.decide(ask);
    expect(result).toMatchObject({ provider: 'a', escalated: true });
    expect(result.attempts.map((x) => x.error?.code)).toEqual([undefined, 'invalid_request']);
  });
});

describe('time accounting', () => {
  it('reports durations of attempts, targets and the whole call in clock time', async () => {
    const clock = new ManualClock();
    const a = slow(clock, 300);
    a.fail('server');
    const b = slow(clock, 200);
    const events: unknown[] = [];
    const client = createDecisionClient({
      providers: { a, b },
      route: ['a', 'b'],
      clock,
      retry: { maxRetries: 1, initialDelayMs: 100, jitter: 'none' },
      hooks: { onSuccess: (e) => events.push(e), onAttemptFailed: (e) => events.push({ failed: e.durationMs, retryInMs: e.retryInMs }) },
    });
    await clock.advance(1_000); // durations must not depend on the epoch

    const pending = client.decide(ask);
    await clock.advance(100); // a#1 fails at once, backoff 100
    await clock.advance(300); // a#2 answers after 300
    const result = await pending;

    expect(result).toMatchObject({ provider: 'a', durationMs: 400 });
    expect(result.attempts.map((x) => [x.attempt, x.durationMs])).toEqual([[1, 0], [2, 300]]);
    expect(events).toEqual([
      { failed: 0, retryInMs: 100 },
      expect.objectContaining({ attempt: 2, targetIndex: 0, durationMs: 400, totalDurationMs: 400 }),
    ]);
    expect(b.calls).toHaveLength(0);
  });

  it('retries only when the backoff ends strictly before the deadline', async () => {
    const run = async (timeoutMs: number) => {
      const a = createMockProvider({ failures: ['server'] });
      const b = createMockProvider();
      const { client } = setup({ a, b }, { retry: { maxRetries: 1, initialDelayMs: 100, jitter: 'none' }, timeoutMs });
      return (await client.decide(ask)).provider;
    };
    expect(await run(100)).toBe('b'); // a retry at t=100 would hit the deadline
    expect(await run(101)).toBe('a');
  });

  it('onFailure reports the total time spent', async () => {
    const clock = new ManualClock();
    const a = slow(clock, 250);
    a.fail('server');
    let total = -1;
    const client = createDecisionClient({ providers: { a }, clock, retry: { maxRetries: 0 }, hooks: { onFailure: (e) => (total = e.totalDurationMs) } });
    const pending = client.decide(ask).catch((e: unknown) => e);
    await clock.advance(10);
    expect(await pending).toBeInstanceOf(AllTargetsFailedError);
    expect(total).toBe(0);
  });
});

describe('chunked requests', () => {
  const questions = Object.fromEntries(Array.from({ length: 5 }, (_, i) => [`q${i}`, q.boolean(`Question ${i}?`)]));

  it('merges usage, request ids, warnings and raw bodies across chunks', async () => {
    let n = 0;
    const a = createMockProvider({
      limits: { maxQuestions: 2 },
      respond: (req) => {
        n++;
        const answers = Object.fromEntries(req.questions.map(([id]) => [id, answer.boolean(0.9)]));
        return { answers, raw: { chunk: n }, model: 'm-1', requestId: `req-${n}`, usage: { inputTokens: 10, totalTokens: 10 }, warnings: [`w${n}`] };
      },
    });
    const { client } = setup({ a }, { maxConcurrentChunks: 1 });
    const result = await client.decide({ input: 'x', questions });

    expect(result).toMatchObject({
      model: 'm-1',
      usage: { inputTokens: 30, totalTokens: 30 },
      requestIds: ['req-1', 'req-2', 'req-3'],
      warnings: ['w1', 'w2', 'w3'],
      raw: [{ chunk: 1 }, { chunk: 2 }, { chunk: 3 }],
    });
    expect(result.attempts.map((x) => x.chunk)).toEqual([0, 1, 2]);
  });

  it('never has more than maxConcurrentChunks requests in flight', async () => {
    const clock = new ManualClock();
    let inFlight = 0;
    let peak = 0;
    const a = createMockProvider({
      limits: { maxQuestions: 1 },
      respond: async (_req, ctx) => {
        peak = Math.max(peak, ++inFlight);
        await clock.sleep(10, ctx.signal);
        inFlight--;
        return {};
      },
    });
    const client = createDecisionClient({ providers: { a }, clock, maxConcurrentChunks: 2 });
    const pending = client.decide({ input: 'x', questions });
    for (let i = 0; i < 3; i++) await clock.advance(10);
    await pending;
    expect(peak).toBe(2);
    expect(a.calls).toHaveLength(5);
  });

  it('reports the failing chunk’s error, not the sibling cancellations it caused', async () => {
    const clock = new ManualClock();
    const a = createMockProvider({
      limits: { maxQuestions: 1 },
      respond: async (req, ctx) => {
        if (req.questions[0]![0] === 'q3') throw new DecisionError({ code: 'authentication', message: 'bad key' });
        await clock.sleep(1000, ctx.signal);
        return {};
      },
    });
    const { client } = setup({ a }, { clock, maxConcurrentChunks: 5 } as never);
    const error = (await client.decide({ input: 'x', questions }).catch((e: unknown) => e)) as AllTargetsFailedError;
    expect(error.lastError?.code).toBe('authentication');
  });

  it('a response without an answers object is a retryable invalid response', async () => {
    const a = createMockProvider();
    let calls = 0;
    a.decide = async () => (++calls === 1 ? ({ raw: null } as never) : { answers: { spam: answer.boolean(0.9) }, raw: null });
    const { client } = setup({ a }, { retry: { maxRetries: 1, jitter: 'none' } });
    const result = await client.decide(ask);
    expect(result.attempts.map((x) => x.error?.code)).toEqual(['invalid_response', undefined]);
  });
});

describe('ask()', () => {
  it('never returns a refusal, even on a client that allows them', async () => {
    const a = createMockProvider({ respond: () => ({ answer: answer.refusal() }) });
    const b = createMockProvider({ respond: () => ({ answer: answer.boolean(0.2) }) });
    const client = createDecisionClient({ providers: { a, b }, route: ['a', 'b'], allowRefusals: true });
    const result = await client.ask('x', q.boolean('?'));
    expect(result).toMatchObject({ type: 'boolean', probability: 0.2 });
  });
});

describe('construction', () => {
  it('rejects a non-object config and a runtime without fetch', () => {
    expect(() => createDecisionClient(null as never)).toThrow(/config must be an object/);
    const original = globalThis.fetch;
    try {
      (globalThis as { fetch?: unknown }).fetch = undefined;
      expect(() => createDecisionClient({ providers: { a: createMockProvider() } })).toThrow(/no fetch implementation/);
      expect(() => createDecisionClient({ providers: { a: createMockProvider() }, fetch: original })).not.toThrow();
    } finally {
      globalThis.fetch = original;
    }
  });

  it('accepts an array of hook objects', async () => {
    const seen: string[] = [];
    const client = createDecisionClient({
      providers: { a: createMockProvider() },
      hooks: [{ onAttempt: () => seen.push('one') }, { onSuccess: () => seen.push('two') }],
    });
    await client.decide(ask);
    expect(seen).toEqual(['one', 'two']);
  });
});

describe('validation boundaries', () => {
  const make = (extra: Partial<DecisionClientConfig>) => () => createDecisionClient({ providers: { a: createMockProvider() }, ...extra });

  it.each<[string, Partial<DecisionClientConfig>]>([
    ['hedge afterMs 0, maxParallel 1', { hedge: { afterMs: 0, maxParallel: 1 } }],
    ['escalate at 0 and 1', { escalate: { minConfidence: 0 } }],
    ['escalate at 1', { escalate: { minConfidence: 1 } }],
    ['retry multiplier 1 with zero delays', { retry: { multiplier: 1, initialDelayMs: 0, maxDelayMs: 0, maxRetryAfterMs: 0 } }],
    ['circuit threshold 1', { circuitBreaker: { failureThreshold: 1 } }],
  ])('accepts %s', (_name, extra) => {
    expect(make(extra)).not.toThrow();
  });

  it.each<[string, Partial<DecisionClientConfig>, RegExp]>([
    ['hedge maxParallel 0', { hedge: { afterMs: 0, maxParallel: 0 } }, /maxParallel/],
    ['hedge afterMs Infinity', { hedge: { afterMs: Infinity } }, /afterMs/],
    ['escalate below 0', { escalate: { minConfidence: -0.1 } }, /minConfidence/],
    ['retry multiplier below 1', { retry: { multiplier: 0.5 } }, /multiplier/],
    ['negative delay', { retry: { initialDelayMs: -1 } }, /initialDelayMs/],
    ['NaN delay', { retry: { maxDelayMs: Number.NaN } }, /maxDelayMs/],
    ['zero chunks', { maxConcurrentChunks: 0 }, /maxConcurrentChunks/],
    ['target attemptTimeoutMs 0', { route: [{ provider: 'a', attemptTimeoutMs: 0 }] }, /^target "a\/mock-model": attemptTimeoutMs must be a positive number \(Infinity for no limit\), got 0$/],
  ])('rejects %s', (_name, extra, message) => {
    expect(make(extra)).toThrow(message);
  });

  it.each([' a', 'a b/c', ''])('rejects the provider name %j', (name) => {
    expect(() => createDecisionClient({ providers: { [name]: createMockProvider() }, route: [] as never })).toThrow(/provider name|route/);
  });
});

describe('hook subscriptions', () => {
  it('calling an unsubscribe function twice does not remove other hooks', async () => {
    const seen: string[] = [];
    const client = createDecisionClient({ providers: { a: createMockProvider() }, hooks: { onSuccess: () => seen.push('config') } });
    const off = client.on({ onSuccess: () => seen.push('temp') });
    client.on({ onSuccess: () => seen.push('last') });
    off();
    off();
    await client.decide(ask);
    expect(seen).toEqual(['config', 'last']);
  });
});
