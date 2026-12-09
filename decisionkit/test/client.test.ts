import { describe, expect, expectTypeOf, it, vi } from 'vitest';
import {
  AllTargetsFailedError,
  DecisionError,
  createDecisionClient,
  q,
  type DecisionClientConfig,
  type DecisionHooks,
  type DecisionProvider,
} from '../src/index.js';
import { answer, createMockProvider, type MockProvider } from '../src/testing.js';
import { ManualClock } from './helpers/clock.js';

const ask = { input: 'The package arrived crushed and I want my money back.', questions: { damaged: q.boolean('Is the item damaged?') } };

function setup(providers: Record<string, DecisionProvider>, extra: Partial<DecisionClientConfig> = {}) {
  const clock = new ManualClock();
  const events: string[] = [];
  const hooks: DecisionHooks = {
    onAttempt: (e) => events.push(`attempt ${e.target.label}#${e.attempt}`),
    onAttemptFailed: (e) => events.push(`failed ${e.target.label}#${e.attempt} ${e.error.code}${e.retryInMs !== undefined ? ` retry ${e.retryInMs}` : ''}`),
    onTargetSkipped: (e) => events.push(`skipped ${e.target.label} ${e.reason.code}`),
    onFallback: (e) => events.push(`fallback ${e.from.label} -> ${e.to.label} (${e.error.code})`),
    onEscalate: (e) => events.push(`escalate ${e.from.label} -> ${e.to?.label}`),
    onSuccess: (e) => events.push(`success ${e.target.label}`),
    onFailure: (e) => events.push(`failure ${e.error.code}`),
  };
  const client = createDecisionClient({
    providers,
    route: Object.keys(providers),
    clock,
    random: () => 0.5,
    retry: { jitter: 'none' },
    hooks,
    ...extra,
  });
  return { client, clock, events };
}

/** A provider whose calls hang until their signal aborts. */
function hanging(name: string): MockProvider {
  return createMockProvider({
    name,
    respond: (_req, ctx) =>
      new Promise((_, reject) => {
        ctx.signal.addEventListener('abort', () => reject(ctx.signal.reason), { once: true });
      }),
  });
}

describe('routing: primary, retries and fallbacks', () => {
  it('answers from the primary without touching fallbacks', async () => {
    const primary = createMockProvider({ respond: () => ({ damaged: answer.boolean(0.91) }) });
    const backup = createMockProvider();
    const { client, events } = setup({ primary, backup });

    const result = await client.decide(ask);

    expect(result.answers.damaged).toEqual({ type: 'boolean', probability: 0.91, value: true, confidence: 0.91 });
    expect(result).toMatchObject({ provider: 'primary', model: 'mock-model', target: 'primary/mock-model' });
    expect(result.attempts).toHaveLength(1);
    expect(backup.calls).toHaveLength(0);
    expect(events).toEqual(['attempt primary/mock-model#1', 'success primary/mock-model']);
  });

  it('retries transient failures on the same target with exponential backoff before succeeding', async () => {
    const primary = createMockProvider({ failures: ['overloaded', 'server'] });
    const { client, clock, events } = setup({ primary }, { retry: { jitter: 'none', initialDelayMs: 100, maxRetries: 3 } });

    const result = await client.decide(ask);

    expect(result.provider).toBe('primary');
    expect(primary.calls.map((c) => c.attempt)).toEqual([1, 2, 3]);
    expect(clock.sleeps).toEqual([100, 200]);
    expect(result.attempts.map((a) => a.error?.code ?? 'ok')).toEqual(['overloaded', 'server', 'ok']);
    expect(events).toContain('failed primary/mock-model#1 overloaded retry 100');
  });

  it('honours a server Retry-After instead of the computed backoff', async () => {
    const primary = createMockProvider({
      failures: [new DecisionError({ code: 'rate_limited', message: 'slow down', retryAfterMs: 1234 })],
    });
    const { client, clock } = setup({ primary });
    await client.decide(ask);
    expect(clock.sleeps).toEqual([1234]);
  });

  it('falls back immediately on non-retryable errors and reports the hop', async () => {
    const primary = createMockProvider({ failures: ['authentication'] });
    const backup = createMockProvider({ respond: () => ({ damaged: answer.boolean(0.2) }) });
    const { client, events } = setup({ primary, backup });

    const result = await client.decide(ask);

    expect(primary.calls).toHaveLength(1);
    expect(result.provider).toBe('backup');
    expect(result.answers.damaged.value).toBe(false);
    expect(events).toEqual([
      'attempt primary/mock-model#1',
      'failed primary/mock-model#1 authentication',
      'fallback primary/mock-model -> backup/mock-model (authentication)',
      'attempt backup/mock-model#1',
      'success backup/mock-model',
    ]);
  });

  it('exhausts retries, then falls back', async () => {
    const primary = createMockProvider({ failures: ['server', 'server', 'server'] });
    const backup = createMockProvider();
    const { client } = setup({ primary, backup }, { retry: { maxRetries: 2, jitter: 'none' } });
    const result = await client.decide(ask);
    expect(primary.calls).toHaveLength(3);
    expect(result.provider).toBe('backup');
  });

  it('skips waiting on a Retry-After longer than maxRetryAfterMs and falls back instead', async () => {
    const primary = createMockProvider({
      failures: [new DecisionError({ code: 'rate_limited', message: 'later', retryAfterMs: 60_000 })],
    });
    const backup = createMockProvider();
    const { client, clock } = setup({ primary, backup });
    const result = await client.decide(ask);
    expect(result.provider).toBe('backup');
    expect(clock.sleeps).toEqual([]);
  });

  it('throws AllTargetsFailedError with the full, ordered attempt trail', async () => {
    const a = createMockProvider({ failures: ['server', 'server', 'server'] });
    const b = createMockProvider({ failures: ['permission'] });
    const { client, events } = setup({ a, b }, { retry: { maxRetries: 2, jitter: 'none' } });

    const error = await client.decide(ask).catch((e: unknown) => e);

    expect(error).toBeInstanceOf(AllTargetsFailedError);
    const failure = error as AllTargetsFailedError;
    expect(failure.code).toBe('all_targets_failed');
    expect(failure.attempts.map((x) => `${x.target}#${x.attempt}:${x.error?.code}`)).toEqual([
      'a/mock-model#1:server',
      'a/mock-model#2:server',
      'a/mock-model#3:server',
      'b/mock-model#1:permission',
    ]);
    expect(failure.lastError?.code).toBe('permission');
    expect(failure.message).toContain('b/mock-model#1 permission');
    expect(events.at(-1)).toBe('failure all_targets_failed');
  });

  it('respects a restrictive fallbackOn policy and attaches attempts to the thrown error', async () => {
    const primary = createMockProvider({ failures: ['invalid_request'] });
    const backup = createMockProvider();
    const { client } = setup({ primary, backup }, { fallbackOn: ['overloaded', 'server', 'timeout', 'network', 'rate_limited'] });

    const error = (await client.decide(ask).catch((e: unknown) => e)) as DecisionError;

    expect(error.code).toBe('invalid_request');
    expect(error.attempts).toHaveLength(1);
    expect(backup.calls).toHaveLength(0);
  });
});

describe('routing: cancellation and time budgets', () => {
  it('stops immediately on caller abort: no retries, no fallback', async () => {
    const primary = hanging('primary');
    const backup = createMockProvider();
    const { client } = setup({ primary, backup });
    const controller = new AbortController();

    const pending = client.decide(ask, { signal: controller.signal });
    await vi.waitFor(() => expect(primary.calls).toHaveLength(1));
    controller.abort();

    await expect(pending).rejects.toMatchObject({ code: 'aborted' });
    expect(primary.calls).toHaveLength(1);
    expect(backup.calls).toHaveLength(0);
  });

  it('rejects at once when the signal is already aborted', async () => {
    const primary = createMockProvider();
    const { client } = setup({ primary });
    await expect(client.decide(ask, { signal: AbortSignal.abort() })).rejects.toMatchObject({ code: 'aborted' });
    expect(primary.calls).toHaveLength(0);
  });

  it('times out a hung attempt, retries it, then falls back', async () => {
    const primary = hanging('primary');
    const backup = createMockProvider();
    const { client, clock } = setup({ primary, backup }, { attemptTimeoutMs: 1000, retry: { maxRetries: 1, jitter: 'none', initialDelayMs: 10 } });

    const pending = client.decide(ask);
    await clock.advance(1000); // first attempt times out, 10 ms backoff is auto-advanced
    await clock.advance(1000); // second attempt times out
    const result = await pending;

    expect(result.provider).toBe('backup');
    expect(result.attempts.slice(0, 2).map((a) => a.error?.code)).toEqual(['timeout', 'timeout']);
    expect(primary.calls).toHaveLength(2);
  });

  it('enforces the overall deadline across targets', async () => {
    const a = hanging('a');
    const b = hanging('b');
    const { client, clock } = setup({ a, b }, { timeoutMs: 2500, attemptTimeoutMs: 2000, retry: { maxRetries: 0 } });

    const pending = client.decide(ask).catch((e: unknown) => e);
    await clock.advance(2000); // a times out, b starts
    await clock.advance(500); // the overall budget expires while b is in flight
    const error = (await pending) as DecisionError;

    expect(error.code).toBe('timeout');
    expect(error.message).toContain('2500 ms budget');
    expect(a.calls).toHaveLength(1);
    expect(b.calls).toHaveLength(1);
    expect(clock.pendingTimers).toBe(0); // no leaked timers
  });

  it('a per-call timeout overrides the client default', async () => {
    const a = hanging('a');
    const { client, clock } = setup({ a }, { timeoutMs: 60_000 });
    const pending = client.decide(ask, { timeoutMs: 300 }).catch((e: unknown) => e);
    await clock.advance(300);
    expect(await pending).toMatchObject({ code: 'timeout' });
  });
});

describe('routing: circuit breaker', () => {
  it('opens after repeated failures, skips the target while open, and probes after cooldown', async () => {
    const flaky = createMockProvider({ failures: ['server', 'server'] });
    const backup = createMockProvider();
    const { client, clock, events } = setup(
      { flaky, backup },
      { retry: { maxRetries: 0 }, circuitBreaker: { failureThreshold: 2, cooldownMs: 5000 } },
    );

    await client.decide(ask); // failure 1 -> backup
    await client.decide(ask); // failure 2 -> circuit opens -> backup
    expect(client.status().targets.find((t) => t.provider === 'flaky')?.circuit.state).toBe('open');

    events.length = 0;
    const skipped = await client.decide(ask);
    expect(skipped.provider).toBe('backup');
    expect(flaky.calls).toHaveLength(2); // not called while open
    expect(events[0]).toBe('skipped flaky/mock-model circuit_open');
    expect(skipped.attempts[0]).toMatchObject({ skipped: true, error: { code: 'circuit_open' } });

    await clock.advance(5000);
    const probe = await client.decide(ask);
    expect(probe.provider).toBe('flaky');
    expect(client.status().targets.find((t) => t.provider === 'flaky')?.circuit.state).toBe('closed');
  });

  it('does not open on caller mistakes', async () => {
    const strict = createMockProvider({ failures: ['invalid_request', 'invalid_request', 'invalid_request'] });
    const backup = createMockProvider();
    const { client } = setup({ strict, backup }, { circuitBreaker: { failureThreshold: 1 } });
    await client.decide(ask);
    await client.decide(ask);
    expect(client.status().targets.find((t) => t.provider === 'strict')?.circuit.state).toBe('closed');
  });

  it('resetCircuits closes an open breaker', async () => {
    const flaky = createMockProvider({ failures: ['server'] });
    const backup = createMockProvider();
    const { client } = setup({ flaky, backup }, { retry: { maxRetries: 0 }, circuitBreaker: { failureThreshold: 1 } });
    await client.decide(ask);
    client.resetCircuits('flaky');
    expect((await client.decide(ask)).provider).toBe('flaky');
  });
});

describe('routing: capability checks and chunking', () => {
  it('skips targets that cannot accept the input and uses the next one', async () => {
    const textOnly = createMockProvider({ limits: { modalities: ['text', 'json'] } });
    const vision = createMockProvider();
    const { client, events } = setup({ textOnly, vision });

    const result = await client.decide({
      input: [
        { type: 'text', text: 'Is this the right product?' },
        { type: 'image', data: 'iVBORw0KGgo=', mimeType: 'image/png' },
      ],
      questions: { ok: q.boolean('Does the photo match?') },
    });

    expect(result.provider).toBe('vision');
    expect(textOnly.calls).toHaveLength(0);
    expect(events[0]).toBe('skipped textOnly/mock-model unsupported');
  });

  it('skips targets whose option/level limits are exceeded', async () => {
    const small = createMockProvider({ limits: { maxChoiceOptions: 3 } });
    const big = createMockProvider();
    const { client } = setup({ small, big });
    const result = await client.decide({ input: 'x', questions: { c: q.choice('Pick', ['a', 'b', 'c', 'd']) } });
    expect(result.provider).toBe('big');
    expect(result.attempts[0]?.error?.message).toMatch(/4 options; supported range is 2–3/);
  });

  it('splits large question sets into chunks, keeps multi questions together, and merges results', async () => {
    const provider = createMockProvider({
      limits: { maxQuestions: 3 },
      respond: (req) => {
        const out: Record<string, ReturnType<typeof answer.boolean>> = {};
        for (const [id] of req.questions) out[id] = answer.boolean(0.6);
        return { answers: out, raw: req.questions.length, usage: { inputTokens: 10, outputTokens: 0 }, requestId: `r${req.questions.length}` };
      },
    });
    const { client } = setup({ provider });

    const result = await client.decide({
      input: 'Release notes',
      questions: {
        a: q.boolean('A?'),
        tags: q.multi('Which areas changed?', ['api', 'ui', 'docs']),
        b: q.boolean('B?'),
        c: q.boolean('C?'),
      },
    });

    // [a] + [tags×3] cannot share a chunk of 3; then [b, c].
    expect(provider.calls.map((c) => c.request.questions.map(([id]) => id))).toEqual([
      ['a'],
      ['tags[0]', 'tags[1]', 'tags[2]'],
      ['b', 'c'],
    ]);
    expect(result.answers.tags).toEqual({
      type: 'multi',
      selected: ['api', 'ui', 'docs'],
      probabilities: { api: 0.6, ui: 0.6, docs: 0.6 },
    });
    expect(result.usage).toEqual({ inputTokens: 30, outputTokens: 0, totalTokens: 30 });
    expect(result.requestIds).toEqual(['r1', 'r3', 'r2']);
  });

  it('a failing chunk fails the whole target and the full request falls back', async () => {
    let call = 0;
    const chunky = createMockProvider({
      limits: { maxQuestions: 1 },
      respond: () => {
        call++;
        if (call === 2) throw new DecisionError({ code: 'invalid_request', message: 'bad chunk' });
        return {};
      },
    });
    const backup = createMockProvider();
    const { client } = setup({ chunky, backup }, { maxConcurrentChunks: 1 });

    const result = await client.decide({ input: 'x', questions: { a: q.boolean('A?'), b: q.boolean('B?'), c: q.boolean('C?') } });

    expect(result.provider).toBe('backup');
    expect(backup.calls[0]?.request.questions.map(([id]) => id)).toEqual(['a', 'b', 'c']);
    expect(chunky.calls).toHaveLength(2); // the third chunk never started
  });
});

describe('answer normalization', () => {
  it('computes argmax, comparable confidence and complete distributions for every type', async () => {
    const provider = createMockProvider({
      respond: () => ({
        flag: { type: 'boolean', probability: 0.3, providerConfidence: 0.12 },
        team: { type: 'choice', probabilities: { billing: 0.25, tech: 0.7 } }, // "sales" omitted
        urgency: { type: 'score', probabilities: [0.1, 0.3, 0.6] }, // no expected score reported
      }),
    });
    const { client } = setup({ provider });

    const { answers } = await client.decide({
      input: 'x',
      questions: {
        flag: q.boolean('Flag?'),
        team: q.choice('Team?', ['billing', 'tech', 'sales']),
        urgency: q.score('Urgency?', ['low', 'medium', { label: 'high', description: 'today' }]),
      },
    });

    expect(answers.flag).toEqual({ type: 'boolean', probability: 0.3, value: false, confidence: 0.7, providerConfidence: 0.12 });
    expect(answers.team).toEqual({
      type: 'choice',
      choice: 'tech',
      confidence: 0.7,
      probabilities: { billing: 0.25, tech: 0.7, sales: 0 },
    });
    expect(answers.urgency.level).toBe(2);
    expect(answers.urgency.label).toBe('high');
    expect(answers.urgency.confidence).toBe(0.6);
    expect(answers.urgency.score).toBeCloseTo(0.3 + 1.2); // expected index
  });

  it('treats out-of-range probabilities as an invalid response from that target', async () => {
    let calls = 0;
    const provider = createMockProvider({
      respond: () => (++calls === 1 ? { damaged: answer.boolean(1.7) } : { damaged: answer.boolean(0.4) }),
    });
    const backup = createMockProvider();
    const { client } = setup({ provider, backup }, { retry: { maxRetries: 0 } });
    const result = await client.decide(ask);
    // Finalization errors fail the target (no same-target retry), so the backup answers.
    expect(result.provider).toBe('backup');
    expect(result.attempts[0]?.error?.code).toBe('invalid_response');
  });

  it('retries a response that is missing answers', async () => {
    let calls = 0;
    const provider = createMockProvider({
      respond: (req) => (++calls === 1 ? { answers: {}, raw: null } : { answers: { damaged: answer.boolean(0.9) }, raw: req }),
    });
    const { client } = setup({ provider });
    const result = await client.decide(ask);
    expect(result.attempts.map((a) => a.error?.code ?? 'ok')).toEqual(['invalid_response', 'ok']);
  });

  it('by default treats a refusal as a failure and falls back', async () => {
    const shy = createMockProvider({ respond: () => ({ damaged: answer.refusal('policy') }) });
    const backup = createMockProvider();
    const { client } = setup({ shy, backup });
    const result = await client.decide(ask);
    expect(result.provider).toBe('backup');
    expect(result.attempts[0]?.error?.code).toBe('content_blocked');
  });

  it('returns refusals when allowRefusals is set', async () => {
    const shy = createMockProvider({ respond: () => ({ damaged: answer.refusal('policy') }) });
    const { client } = setup({ shy });
    const result = await client.decide(
      { input: 'x', questions: { damaged: q.boolean('Damaged?'), other: q.boolean('Other?') } },
      { allowRefusals: true },
    );
    expect(result.refusals).toEqual(['damaged']);
    expect(result.answers.damaged).toEqual({ type: 'refusal', reason: 'policy' });
    expect(result.answers.other.type).toBe('boolean');
  });
});

describe('confidence-based escalation', () => {
  const lowThenHigh = () => {
    const cheap = createMockProvider({ respond: () => ({ damaged: answer.boolean(0.55) }) });
    const strong = createMockProvider({ respond: () => ({ damaged: answer.boolean(0.97) }) });
    return { cheap, strong };
  };

  it('asks the next target when confidence is below the threshold', async () => {
    const { cheap, strong } = lowThenHigh();
    const { client, events } = setup({ cheap, strong }, { escalate: { minConfidence: 0.8 } });
    const result = await client.decide(ask);
    expect(result.provider).toBe('strong');
    expect(result.answers.damaged.probability).toBe(0.97);
    expect(result.attempts.map((a) => [a.target, a.escalated ?? false])).toEqual([
      ['cheap/mock-model', true],
      ['strong/mock-model', false],
    ]);
    expect(events).toContain('escalate cheap/mock-model -> strong/mock-model');
  });

  it('keeps the escalated answer if the next target fails', async () => {
    const { cheap } = lowThenHigh();
    const broken = createMockProvider({ failures: ['server', 'server', 'server'] });
    const { client } = setup({ cheap, broken }, { escalate: { minConfidence: 0.8 }, retry: { maxRetries: 0 } });
    const result = await client.decide(ask);
    expect(result.provider).toBe('cheap');
    expect(result.answers.damaged.probability).toBe(0.55);
  });

  it('can be disabled per call and supports predicate policies', async () => {
    const { cheap, strong } = lowThenHigh();
    const { client } = setup({ cheap, strong }, { escalate: (r) => r.provider === 'cheap' });
    expect((await client.decide(ask, { escalate: false })).provider).toBe('cheap');
    expect((await client.decide(ask)).provider).toBe('strong');
  });
});

describe('runtime reconfiguration', () => {
  function three() {
    const a = createMockProvider();
    const b = createMockProvider();
    const c = createMockProvider();
    return { a, b, c };
  }

  it('setPrimary / setFallbacks / setRoute rewire the active route', async () => {
    const { client } = setup(three());
    expect(client.status().route).toEqual(['a/mock-model', 'b/mock-model', 'c/mock-model']);
    client.setPrimary('c');
    expect(client.status().route).toEqual(['c/mock-model', 'a/mock-model', 'b/mock-model']);
    client.setFallbacks(['b']);
    expect(client.status().route).toEqual(['c/mock-model', 'b/mock-model']);
    client.setRoute('a/other-model, b');
    expect(client.status().route).toEqual(['a/other-model', 'b/mock-model']);
    expect((await client.decide(ask)).model).toBe('other-model');
  });

  it('named routes can be selected globally or per call', async () => {
    const providers = three();
    const { client } = setup(providers, { routes: { cheap: ['c'], careful: ['b', 'a'] } });
    expect((await client.decide(ask, { route: 'cheap' })).provider).toBe('c');
    client.useRoute('careful');
    expect((await client.decide(ask)).provider).toBe('b');
    expect((await client.decide(ask, { route: 'a/x' })).target).toBe('a/x');
    expect(() => client.useRoute('nope')).toThrow(/unknown route/);
  });

  it('disable/enable skip a provider or a single target without changing the route', async () => {
    const providers = three();
    const { client } = setup(providers);
    client.disable('a');
    expect((await client.decide(ask)).provider).toBe('b');
    client.disable('b/mock-model');
    expect((await client.decide(ask)).provider).toBe('c');
    client.enable('a');
    expect((await client.decide(ask)).provider).toBe('a');
    expect(providers.b.calls).toHaveLength(1);
  });

  it('updateProvider swaps the implementation and resets its circuit', async () => {
    const a = createMockProvider({ failures: ['authentication'] });
    const b = createMockProvider();
    const { client } = setup({ a, b }, { circuitBreaker: { failureThreshold: 1 } });
    await client.decide(ask);
    expect(client.status().targets[0]?.circuit.state).toBe('open');
    const fixed = createMockProvider({ respond: () => ({ damaged: answer.boolean(0.99) }) });
    client.updateProvider('a', fixed);
    const result = await client.decide(ask);
    expect(result.provider).toBe('a');
    expect(fixed.calls).toHaveLength(1);
  });

  it('updateProvider merges declarative config changes (e.g. key rotation)', async () => {
    const seen: string[] = [];
    const fetch = async (_url: string, init: RequestInit) => {
      seen.push(new Headers(init.headers).get('authorization') ?? '');
      return new Response(JSON.stringify({ model: 'jev-1.14.0', answers: { damaged: { type: 'noul', noul: 0.9 } }, usage: {} }));
    };
    const client = createDecisionClient({ providers: { jev: { type: 'jev', apiKey: 'old' } }, fetch });
    await client.decide(ask);
    client.updateProvider('jev', { apiKey: 'new' });
    await client.decide(ask);
    expect(seen).toEqual(['Bearer old', 'Bearer new']);
  });

  it('addProvider / removeProvider keep routes consistent', async () => {
    const { client } = setup(three());
    expect(() => client.setRoute(['d'])).toThrow(/unknown provider "d"/);
    client.addProvider('d', createMockProvider());
    client.setRoute(['d', 'a']);
    expect(() => client.removeProvider('d')).toThrow(/used by route/);
    client.removeProvider('d', { prune: true });
    expect(client.status().route).toEqual(['a/mock-model']);
    expect(() => client.removeProvider('a', { prune: true })).toThrow(/empty/);
  });

  it('in-flight calls keep the route they started with', async () => {
    const slow = createMockProvider({ latencyMs: 20 });
    const other = createMockProvider();
    const client = createDecisionClient({ providers: { slow, other }, route: ['slow', 'other'] });
    const pending = client.decide(ask);
    client.setRoute(['other']);
    expect((await pending).provider).toBe('slow');
    expect((await client.decide(ask)).provider).toBe('other');
  });

  it('configure changes policies at runtime', async () => {
    const a = createMockProvider({ failures: ['server', 'server'] });
    const b = createMockProvider();
    const { client } = setup({ a, b }, { retry: { maxRetries: 2, jitter: 'none' } });
    client.configure({ retry: { maxRetries: 0 } });
    expect((await client.decide(ask)).provider).toBe('b');
    expect(a.calls).toHaveLength(1);
    expect(() => client.configure({ attemptTimeoutMs: -1 })).toThrow(/attemptTimeoutMs/);
  });

  it('on() subscriptions can be removed, and throwing hooks never break requests', async () => {
    const { client } = setup({ a: createMockProvider() });
    const seen: string[] = [];
    const off = client.on({ onSuccess: (e) => seen.push(e.target.label) });
    client.on({
      onAttempt: () => {
        throw new Error('boom');
      },
    });
    await client.decide(ask);
    off();
    await client.decide(ask);
    expect(seen).toEqual(['a/mock-model']);
  });
});

describe('validation and configuration errors', () => {
  it('rejects malformed requests before calling any provider', async () => {
    const a = createMockProvider();
    const { client } = setup({ a });
    const cases: Array<[unknown, RegExp]> = [
      [{ input: '', questions: { x: q.boolean('?') } }, /input must not be empty/],
      [{ input: 'x', questions: {} }, /at least one question/],
      [{ input: 'x', questions: { x: q.choice('Pick', ['a']) } }, /at least 2 options/],
      [{ input: 'x', questions: { x: q.choice('Pick', ['a', 'a']) } }, /duplicate option "a"/],
      [{ input: 'x', questions: { x: q.choice('Pick', ['a', ' b']) } }, /leading\/trailing whitespace/],
      [{ input: 'x', questions: { x: q.score('Rate', ['only']) } }, /at least 2 levels/],
      [{ input: 'x', questions: { x: q.boolean('  ') } }, /instructions must be a non-empty string/],
      [{ input: 'x', questions: { x: q.multi('Tags', ['a'], { threshold: 2 }) } }, /threshold/],
      [{ input: [{ type: 'image' }], questions: { x: q.boolean('?') } }, /exactly one of `data` or `url`/],
      [{ input: 'x', questions: { x: { type: 'ranking', instructions: 'r' } } }, /unknown question type/],
    ];
    for (const [request, message] of cases) {
      const error = (await client.decide(request as never).catch((e: unknown) => e)) as DecisionError;
      expect(error.code, String(message)).toBe('invalid_request');
      expect(error.message).toMatch(message);
    }
    expect(a.calls).toHaveLength(0);
  });

  it('reports configuration mistakes eagerly', () => {
    const a = createMockProvider();
    expect(() => createDecisionClient({ providers: {} })).toThrow(/at least one provider/);
    expect(() => createDecisionClient({ providers: { a, b: a } })).toThrow(/route/);
    expect(() => createDecisionClient({ providers: { a }, route: ['a', 'a'] })).toThrow(/duplicate target/);
    expect(() => createDecisionClient({ providers: { 'a/b': a } })).toThrow(/invalid provider name/);
    expect(() => createDecisionClient({ providers: { x: { type: 'nope' } as never } })).toThrow(/unknown type "nope"/);
    expect(() => createDecisionClient({ providers: { a }, defaultRoute: 'missing' })).toThrow(/defaultRoute/);
    // Both given: one would be silently ignored, so neither wins.
    expect(() => createDecisionClient({ providers: { a }, route: ['a'], routes: { r: ['a'] }, defaultRoute: 'r' })).toThrow(
      /either `route` or `defaultRoute` \("r"\), not both/,
    );
    expect(() => createDecisionClient({ providers: { a }, escalate: { minConfidence: 3 } })).toThrow(/minConfidence/);
  });

  it('a single provider needs no explicit route', async () => {
    const a = createMockProvider();
    const client = createDecisionClient({ providers: { a } });
    expect((await client.decide(ask)).provider).toBe('a');
  });

  it('a target without a model and no provider default is rejected when the route is configured', () => {
    const noDefault = { ...createMockProvider(), defaultModel: undefined } as DecisionProvider;
    const b = createMockProvider();
    expect(() => setup({ noDefault, b })).toThrow(/target "noDefault" has no model/);
    const { client } = setup({ noDefault, b }, { route: ['noDefault/m1', 'b'] });
    expect(() => client.setPrimary('noDefault')).toThrow(/has no model/);
    expect(client.status().route).toEqual(['noDefault/m1', 'b/mock-model']);
  });
});

describe('typing', () => {
  it('infers answer types from the question set', async () => {
    const { client } = setup({ a: createMockProvider() });
    const result = await client.decide({
      input: 'x',
      questions: {
        spam: q.boolean('Spam?'),
        team: q.choice('Team?', ['billing', { value: 'tech', description: 'bugs' }]),
        urgency: q.score('Urgency?', ['low', 'high']),
        tags: q.multi('Tags?', ['a', 'b']),
      },
    });
    expectTypeOf(result.answers.spam.probability).toEqualTypeOf<number>();
    expectTypeOf(result.answers.team.choice).toEqualTypeOf<'billing' | 'tech'>();
    expectTypeOf(result.answers.urgency.level).toEqualTypeOf<number>();
    expectTypeOf(result.answers.tags.selected).toEqualTypeOf<Array<'a' | 'b'>>();
    expect(result.answers.team.choice).toBe('billing');

    const withRefusals = await client.decide({ input: 'x', questions: { spam: q.boolean('Spam?') } }, { allowRefusals: true });
    expectTypeOf(withRefusals.answers.spam).toEqualTypeOf<import('../src/index.js').BooleanAnswer | import('../src/index.js').RefusalAnswer>();

    const single = await client.ask('x', q.choice('Team?', ['x', 'y']));
    expectTypeOf(single.choice).toEqualTypeOf<'x' | 'y'>();
  });
});
