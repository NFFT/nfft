/**
 * Regression tests for routing edge cases found in review: each test pins a
 * behaviour that used to be wrong.
 */
import { describe, expect, expectTypeOf, it } from 'vitest';
import {
  AllTargetsFailedError,
  DecisionClient,
  DecisionError,
  createDecisionClient,
  q,
  type BooleanAnswer,
  type DecisionClientConfig,
  type DecisionProvider,
  type RefusalAnswer,
} from '../src/index.js';
import { answer, createMockProvider, type MockProvider } from '../src/testing.js';
import { ManualClock, flushMicrotasks } from './helpers/clock.js';

const request = { input: 'Is this spam?', questions: { spam: q.boolean('Is it spam?') } };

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

/** Never settles and ignores its abort signal (a badly behaved custom provider). */
function deaf(name: string): MockProvider {
  return createMockProvider({ name, respond: () => new Promise(() => {}) });
}

/** Hangs until aborted. */
function hanging(name: string): MockProvider {
  return createMockProvider({
    name,
    respond: (_req, ctx) =>
      new Promise((_, reject) => ctx.signal.addEventListener('abort', () => reject(ctx.signal.reason), { once: true })),
  });
}

const spam = (p: number) => () => ({ spam: answer.boolean(p) });

describe('timeouts and deadlines', () => {
  it('treats a TimeoutError thrown by the transport as a retryable timeout, not a caller abort', async () => {
    const primary = createMockProvider({
      respond: () => {
        throw new DOMException('The operation timed out.', 'TimeoutError');
      },
    });
    const backup = createMockProvider({ respond: spam(0.9) });
    const { client } = setup({ primary, backup });

    const result = await client.decide(request);

    expect(result.provider).toBe('backup');
    expect(result.attempts[0]!.error).toMatchObject({ code: 'timeout', retryable: true });
  });

  it('does not sleep through the deadline for a long Retry-After; it falls back instead', async () => {
    const primary = createMockProvider({
      failures: [new DecisionError({ code: 'rate_limited', message: 'slow down', retryAfterMs: 15_000 })],
    });
    const backup = createMockProvider({ respond: spam(0.8) });
    const { client, clock } = setup({ primary, backup }, { retry: { maxRetries: 3 }, timeoutMs: 10_000 });

    const result = await client.decide(request);

    expect(result.provider).toBe('backup');
    expect(clock.sleeps).toEqual([]);
    expect(primary.calls).toHaveLength(1);
  });

  it('still retries when the Retry-After fits in the remaining budget', async () => {
    const primary = createMockProvider({
      failures: [new DecisionError({ code: 'rate_limited', message: 'slow down', retryAfterMs: 2_000 })],
    });
    const { client, clock } = setup({ primary }, { retry: { maxRetries: 3 }, timeoutMs: 10_000 });

    expect((await client.decide(request)).provider).toBe('primary');
    expect(clock.sleeps).toEqual([2_000]);
  });

  it('a provider that ignores its abort signal cannot stall the router past the attempt timeout', async () => {
    const primary = deaf('primary');
    const backup = createMockProvider({ respond: spam(0.7) });
    const { client, clock } = setup({ primary, backup }, { attemptTimeoutMs: 100 });

    const pending = client.decide(request);
    await clock.advance(100);
    const result = await pending;

    expect(result.provider).toBe('backup');
    expect(result.attempts[0]).toMatchObject({ target: 'primary/mock-model', error: { code: 'timeout' } });
  });

  it('a half-open probe that hangs and ignores its signal times out and re-opens the circuit', async () => {
    // Fails once (opening the circuit), then hangs forever, deaf to aborts.
    let calls = 0;
    const primary = createMockProvider({
      name: 'primary',
      respond: () => {
        if (calls++ === 0) throw new DecisionError({ code: 'server', message: 'down', retryable: true });
        return new Promise(() => {});
      },
    });
    const backup = createMockProvider({ respond: spam(0.7) });
    const { client, clock } = setup(
      { primary, backup },
      { attemptTimeoutMs: 100, circuitBreaker: { failureThreshold: 1, cooldownMs: 1_000 } },
    );
    await client.decide(request); // opens primary's circuit
    await clock.advance(1_000);
    expect(client.status().targets[0]!.circuit.state).toBe('half_open');

    const pending = client.decide(request);
    await clock.advance(100);
    expect((await pending).provider).toBe('backup');
    expect(primary.calls).toHaveLength(2); // the probe was sent
    expect(client.status().targets[0]!.circuit.state).toBe('open'); // and its slot is not stuck

    await clock.advance(1_000);
    expect(client.status().targets[0]!.circuit.state).toBe('half_open');
  });

  it('timeoutMs: Infinity means no overall deadline (no 1 ms timer overflow)', async () => {
    const primary = createMockProvider({ respond: spam(0.9), latencyMs: 5 });
    const client = createDecisionClient({ providers: { primary }, timeoutMs: Infinity });
    expect((await client.decide(request)).provider).toBe('primary');
    expect((await client.decide(request, { timeoutMs: Infinity, attemptTimeoutMs: Infinity })).provider).toBe('primary');
  });

  it.each([
    [{ timeoutMs: 0 }, 'timeoutMs'],
    [{ timeoutMs: Number.NaN }, 'timeoutMs'],
    [{ attemptTimeoutMs: -1 }, 'attemptTimeoutMs'],
    [{ retry: { maxRetries: 1.5 } }, 'maxRetries'],
    [{ hedge: { afterMs: -1 } }, 'hedge.afterMs'],
    [{ escalate: { minConfidence: 2 } }, 'minConfidence'],
  ])('rejects invalid per-call option %o as a configuration error', async (options, field) => {
    const primary = createMockProvider();
    const { client } = setup({ primary });
    const error = await client.decide(request, options).catch((e: unknown) => e);
    expect(error).toMatchObject({ code: 'configuration', retryable: false });
    expect((error as Error).message).toContain(field);
    expect(primary.calls).toHaveLength(0);
  });
});

describe('escalation edge cases', () => {
  it('ignores escalation question ids that the request did not ask', async () => {
    const primary = createMockProvider({ respond: () => ({ answer: answer.boolean(0.99) }) });
    const backup = createMockProvider({ respond: () => ({ answer: answer.boolean(0.6) }) });
    const { client } = setup({ primary, backup }, { escalate: { minConfidence: 0.9, questions: ['spam'] } });

    const result = await client.ask('hello', q.boolean('Is it a greeting?'));

    expect(result.probability).toBe(0.99);
    expect(backup.calls).toHaveLength(0);
  });

  it('keeps the first answer when the overall deadline expires during the second opinion', async () => {
    const primary = createMockProvider({ respond: spam(0.6) });
    const backup = hanging('backup');
    const { client, clock } = setup({ primary, backup }, { escalate: { minConfidence: 0.9 }, timeoutMs: 1_000, attemptTimeoutMs: 5_000 });

    const pending = client.decide(request);
    await clock.advance(1_000);
    const result = await pending;

    expect(result.provider).toBe('primary');
    expect(result.answers.spam.probability).toBe(0.6);
    expect(result.attempts.map((a) => [a.target, a.escalated ?? false, a.error?.code])).toEqual([
      ['primary/mock-model', true, undefined],
      ['backup/mock-model', false, 'timeout'],
    ]);
  });

  it('a caller abort during the second opinion still aborts the call', async () => {
    const primary = createMockProvider({ respond: spam(0.6) });
    const backup = hanging('backup');
    const { client } = setup({ primary, backup }, { escalate: { minConfidence: 0.9 } });
    const controller = new AbortController();

    const pending = client.decide(request, { signal: controller.signal });
    await flushMicrotasks();
    controller.abort();

    await expect(pending).rejects.toMatchObject({ code: 'aborted' });
  });
});

describe('attempt trail', () => {
  it('records the in-flight chunk with its attempt number when the caller aborts', async () => {
    let calls = 0;
    const primary = createMockProvider({
      limits: { maxQuestions: 1 },
      respond: (_req, ctx) => {
        calls++;
        if (calls === 1) return {};
        return new Promise((_, reject) => ctx.signal.addEventListener('abort', () => reject(ctx.signal.reason), { once: true }));
      },
    });
    const { client } = setup({ primary }, { maxConcurrentChunks: 1 });
    const controller = new AbortController();

    const pending = client.decide(
      { input: 'x', questions: { a: q.boolean('A?'), b: q.boolean('B?') } },
      { signal: controller.signal },
    );
    await flushMicrotasks();
    controller.abort();
    const error = (await pending.catch((e: unknown) => e)) as DecisionError;

    expect(error.code).toBe('aborted');
    expect(error.attempts.map((a) => [a.chunk, a.attempt, a.error?.code])).toEqual([
      [0, 1, undefined],
      [1, 1, 'aborted'],
    ]);
    expect(error.attempts[1]!.error).toBe(error);
  });

  it('records an abort during a retry with the retry attempt number', async () => {
    const primary = createMockProvider({
      respond: (_req, ctx) =>
        ctx.attempt === 1
          ? Promise.reject(new DecisionError({ code: 'server', message: 'boom' }))
          : new Promise((_, reject) => ctx.signal.addEventListener('abort', () => reject(ctx.signal.reason), { once: true })),
    });
    const { client, clock } = setup({ primary }, { retry: { maxRetries: 2, initialDelayMs: 10 } });
    const controller = new AbortController();

    const pending = client.decide(request, { signal: controller.signal });
    await clock.advance(10);
    controller.abort();
    const error = (await pending.catch((e: unknown) => e)) as DecisionError;

    expect(error.attempts.map((a) => [a.attempt, a.error?.code])).toEqual([
      [1, 'server'],
      [2, 'aborted'],
    ]);
  });
});

describe('route bookkeeping', () => {
  it('setPrimary does not duplicate a target that the route spells with its default model', async () => {
    const p = createMockProvider({ failures: ['server', 'server', 'server', 'server'] });
    const b = createMockProvider({ respond: spam(0.9) });
    const { client } = setup({ p, b }, { route: ['b', 'p/mock-model'] });

    client.setPrimary('p');

    expect(client.status().route).toEqual(['p/mock-model', 'b/mock-model']);
    await client.decide(request);
    expect(p.calls).toHaveLength(1);
  });

  it('setPrimary with a plain string keeps the per-target settings already in the route', async () => {
    const p = deaf('p');
    const b = createMockProvider({ respond: spam(0.9) });
    const { client, clock } = setup({ p, b }, { route: ['b', { provider: 'p', attemptTimeoutMs: 50 }] });

    client.setPrimary('p');
    const pending = client.decide(request);
    await clock.advance(50);

    expect((await pending).provider).toBe('b');
  });

  it('rejects a route that names the same target twice under different spellings', () => {
    const p = createMockProvider();
    expect(() => createDecisionClient({ providers: { p }, route: ['p', 'p/mock-model'] })).toThrow(/twice/);
  });

  it('setFallbacks([]) leaves just the primary', () => {
    const { client } = setup({ a: createMockProvider(), b: createMockProvider() });
    client.setFallbacks([]);
    expect(client.status().route).toEqual(['a/mock-model']);
  });
});

describe('untrusted keys', () => {
  it('rejects a non-object question entry as invalid_request (not a retryable network error)', async () => {
    const primary = createMockProvider();
    const { client } = setup({ primary });
    const error = await client.decide({ input: 'x', questions: { a: null as never } }).catch((e: unknown) => e);
    expect(error).toMatchObject({ code: 'invalid_request', retryable: false });
    expect(primary.calls).toHaveLength(0);
  });

  it('option values that shadow Object.prototype keys are looked up as own properties', async () => {
    const primary = createMockProvider({ respond: () => ({ role: answer.choice({ architect: 0.8 }) }) });
    const { client } = setup({ primary });

    const result = await client.decide({ input: 'x', questions: { role: q.choice('Role?', ['constructor', 'architect']) } });

    expect(result.answers.role).toMatchObject({ choice: 'architect', probabilities: { constructor: 0, architect: 0.8 } });
  });

  it('a question id like "toString" that the provider omitted is detected as missing', async () => {
    const primary = createMockProvider({ respond: () => ({ answers: {}, raw: {} }) });
    const { client } = setup({ primary });
    const error = (await client.decide({ input: 'x', questions: { toString: q.boolean('?') } }).catch((e: unknown) => e)) as AllTargetsFailedError;
    expect(error.lastError).toMatchObject({ code: 'invalid_response' });
    expect(error.lastError?.message).toContain('missing answers for "toString"');
  });

  it('reserves "__proto__" as a question id and as an option value', async () => {
    const { client } = setup({ primary: createMockProvider() });
    const ids = JSON.parse('{"__proto__": {"type": "boolean", "instructions": "?"}}') as Record<string, never>;
    await expect(client.decide({ input: 'x', questions: ids })).rejects.toMatchObject({ code: 'invalid_request' });
    await expect(client.decide({ input: 'x', questions: { c: q.choice('?', ['__proto__', 'b']) } })).rejects.toMatchObject({
      code: 'invalid_request',
    });
  });
});

describe('answer validation', () => {
  it('a choice whose probabilities are all zero is an invalid response, and the next target is tried', async () => {
    const primary = createMockProvider({ respond: () => ({ c: answer.choice({ a: 0, b: 0 }) }) });
    const backup = createMockProvider({ respond: () => ({ c: answer.choice({ a: 0.3, b: 0.7 }) }) });
    const { client } = setup({ primary, backup }, { retry: { maxRetries: 2 } });

    const result = await client.decide({ input: 'x', questions: { c: q.choice('?', ['a', 'b']) } });

    expect(result.provider).toBe('backup');
    expect(primary.calls).toHaveLength(1); // deterministic: not retried on the same target
    expect(result.attempts[0]!.error).toMatchObject({ code: 'invalid_response', retryable: false });
  });
});

describe('refusal typing follows the client config', () => {
  it('types answers with refusals when the client enables them', () => {
    const provider = createMockProvider();
    const strict = createDecisionClient({ providers: { provider } });
    const lenient = createDecisionClient({ providers: { provider }, allowRefusals: true });

    expectTypeOf(strict).toEqualTypeOf<DecisionClient<false>>();
    expectTypeOf(lenient).toEqualTypeOf<DecisionClient<true>>();

    const run = async () => {
      const s = await strict.decide(request);
      expectTypeOf(s.answers.spam).toEqualTypeOf<BooleanAnswer>();
      const a = await lenient.decide(request);
      expectTypeOf(a.answers.spam).toEqualTypeOf<BooleanAnswer | RefusalAnswer>();
      const b = await lenient.decide(request, { allowRefusals: false });
      expectTypeOf(b.answers.spam).toEqualTypeOf<BooleanAnswer>();
      const flag: boolean = Math.random() > 2;
      const c = await strict.decide(request, { allowRefusals: flag });
      expectTypeOf(c.answers.spam).toEqualTypeOf<BooleanAnswer | RefusalAnswer>();
    };
    expect(run).toBeTypeOf('function');
  });

  it('returns refusals at runtime when enabled in the config', async () => {
    const provider = createMockProvider({ respond: () => ({ spam: answer.refusal('policy') }) });
    const client = createDecisionClient({ providers: { provider }, allowRefusals: true });
    const result = await client.decide(request);
    expect(result.answers.spam).toEqual({ type: 'refusal', reason: 'policy' });
    expect(result.refusals).toEqual(['spam']);
  });
});

describe('error serialisation', () => {
  it('JSON.stringify(error) includes a flat attempt trail without cycles', async () => {
    const a = createMockProvider({ failures: ['server'] });
    const b = createMockProvider({ failures: ['authentication'] });
    const { client } = setup({ a, b });
    const error = await client.decide(request).catch((e: unknown) => e);

    const json = JSON.parse(JSON.stringify(error)) as { code: string; attempts: unknown[] };

    expect(json.code).toBe('all_targets_failed');
    expect(json.attempts).toEqual([
      expect.objectContaining({ target: 'a/mock-model', error: { code: 'server', message: 'mock failure: server' } }),
      expect.objectContaining({ target: 'b/mock-model', error: { code: 'authentication', message: 'mock failure: authentication' } }),
    ]);
  });
});
