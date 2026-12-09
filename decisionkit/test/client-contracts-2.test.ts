/**
 * Router contracts left unpinned by the earlier suites (second mutation pass
 * over src/client.ts): what results, errors, attempt records and hook events
 * report in less common paths, runtime changes while a call is in flight,
 * and the validation messages a misconfigured client gets.
 */
import { getEventListeners } from 'node:events';
import { describe, expect, it } from 'vitest';
import {
  AllTargetsFailedError,
  DecisionError,
  createDecisionClient,
  q,
  type DecisionClientConfig,
  type DecisionProvider,
  type UntypedDecisionResult,
} from '../src/index.js';
import type { EscalationEvent, FallbackEvent, SuccessEvent, TargetSkippedEvent } from '../src/core/events.js';
import type { ProviderCallContext, ProviderResponse } from '../src/providers/types.js';
import { MOCK_LIMITS, answer, createMockProvider } from '../src/testing.js';
import { ManualClock } from './helpers/clock.js';
import { fakeFetch } from './helpers/fetch.js';

const ask = { input: 'WIN A FREE CRUISE, click now', questions: { spam: q.boolean('Is it spam?') } };
const two = { input: 'Order #77 arrived broken', questions: { damaged: q.boolean('Damaged?'), refund: q.boolean('Refund wanted?') } };

const build = (config: Record<string, unknown>) => createDecisionClient(config as unknown as DecisionClientConfig);

function setup(providers: Record<string, DecisionProvider>, extra: Partial<DecisionClientConfig> = {}) {
  return createDecisionClient({
    providers,
    route: Object.keys(providers),
    clock: new ManualClock(),
    random: () => 0.5,
    retry: { jitter: 'none', maxRetries: 0 },
    ...extra,
  });
}

/** A custom provider (model `v1`, never reports a served model) whose `decide` is the given function. */
function custom(decide: (ctx: ProviderCallContext) => unknown, limits = () => MOCK_LIMITS): DecisionProvider {
  return {
    name: 'inhouse',
    protocol: 'custom',
    defaultModel: 'v1',
    limits,
    decide: async (_request, ctx) => (await decide(ctx)) as ProviderResponse,
  };
}

/** A mock that answers `spam` with `p` after `ms` of virtual time (abortable). */
const slow = (clock: ManualClock, ms: number, p = 0.9) =>
  createMockProvider({ respond: (_r, ctx) => clock.sleep(ms, ctx.signal).then(() => ({ spam: answer.boolean(p) })) });

async function rejection(promise: Promise<unknown>): Promise<DecisionError> {
  const outcome = await promise.then(
    () => undefined,
    (e: unknown) => e,
  );
  expect(outcome, 'expected the call to fail with a DecisionError').toBeInstanceOf(DecisionError);
  return outcome as DecisionError;
}

function thrown(fn: () => unknown): DecisionError {
  try {
    fn();
  } catch (error) {
    expect(error).toBeInstanceOf(DecisionError);
    return error as DecisionError;
  }
  return expect.unreachable('expected a DecisionError');
}

describe('skipped targets', () => {
  it('a disabled primary is skipped (not a terminal failure) even when fallbackOn lists only server errors, with onTargetSkipped and no onFallback', async () => {
    const skipped: TargetSkippedEvent[] = [];
    const fallbacks: FallbackEvent[] = [];
    const client = setup(
      { a: createMockProvider({ defaultModel: 'a-1' }), b: createMockProvider() },
      { fallbackOn: ['server'], hooks: { onTargetSkipped: (e) => skipped.push(e), onFallback: (e) => fallbacks.push(e) } },
    );
    client.disable('a');

    const result = await client.decide(ask);

    expect(result.provider).toBe('b');
    expect(fallbacks).toEqual([]);
    expect(skipped).toHaveLength(1);
    expect(skipped[0]!.target).toStrictEqual({ label: 'a/a-1', provider: 'a', model: 'a-1' });
    expect(skipped[0]!.reason).toMatchObject({ code: 'disabled', message: 'target a/a-1 is disabled', retryable: false });
    expect(result.attempts[0]).toMatchObject({ target: 'a/a-1', provider: 'a', model: 'a-1', attempt: 0, durationMs: 0, skipped: true });
  });

  it('a provider whose limits() throws is skipped as a configuration problem that names the cause', async () => {
    const skipped: TargetSkippedEvent[] = [];
    const broken = custom(
      () => ({ answers: { spam: answer.boolean(0.9) }, raw: null }),
      () => {
        throw new Error('limits table missing');
      },
    );
    const client = setup({ a: broken, b: createMockProvider() }, { hooks: { onTargetSkipped: (e) => skipped.push(e) } });

    expect((await client.decide(ask)).provider).toBe('b');
    expect(skipped.map((e) => [e.reason.code, e.reason.message])).toEqual([
      ['configuration', 'limits() failed or returned invalid limits: limits table missing'],
    ]);
  });

  it('an open circuit is skipped with its reopen time; a half-open circuit whose probe is in flight without one', async () => {
    const clock = new ManualClock(false);
    let failNext = true;
    const a = createMockProvider({
      respond: async (_r, ctx) => {
        if (failNext) {
          failNext = false;
          throw new DecisionError({ code: 'server', message: 'down' });
        }
        await clock.sleep(500, ctx.signal);
        return { spam: answer.boolean(0.9) };
      },
    });
    const skipped: string[] = [];
    const client = createDecisionClient({
      providers: { a, b: createMockProvider() },
      route: ['a', 'b'],
      clock,
      retry: { maxRetries: 0 },
      circuitBreaker: { failureThreshold: 1, cooldownMs: 1_000 },
      hooks: { onTargetSkipped: (e) => skipped.push(e.reason.message) },
    });
    await client.decide(ask); // a fails: the circuit opens
    await client.decide(ask); // skipped while open
    await clock.advance(1_000);
    const probe = client.decide(ask); // the probe runs (and hangs on a)
    await clock.advance(1);
    await client.decide(ask); // skipped: the probe slot is taken
    await clock.advance(500);
    expect((await probe).provider).toBe('a');

    expect(skipped).toEqual(['circuit for a/mock-model is open for another 1000 ms', 'circuit for a/mock-model is open (its probe is running)']);
  });
});

describe('runtime changes while a call is in flight', () => {
  it('a fallback whose provider was removed meanwhile is skipped as not configured, not a crash', async () => {
    const clock = new ManualClock(false);
    const a = createMockProvider({
      respond: (_r, ctx) =>
        clock.sleep(100, ctx.signal).then(() => {
          throw new DecisionError({ code: 'server', message: 'down' });
        }),
    });
    const b = createMockProvider();
    const fallbacks: FallbackEvent[] = [];
    const skipped: TargetSkippedEvent[] = [];
    const client = createDecisionClient({
      providers: { a, b },
      route: ['a', 'b'],
      clock,
      retry: { maxRetries: 0 },
      hooks: { onFallback: (e) => fallbacks.push(e), onTargetSkipped: (e) => skipped.push(e) },
    });

    const pending = rejection(client.decide(ask));
    client.removeProvider('b', { prune: true });
    await clock.advance(100);
    const error = await pending;

    expect(error).toBeInstanceOf(AllTargetsFailedError);
    expect(b.calls).toHaveLength(0);
    expect(fallbacks.map((e) => e.to)).toStrictEqual([{ label: 'b', provider: 'b', model: '' }]);
    expect(skipped).toHaveLength(1);
    expect(skipped[0]!.target).toStrictEqual({ label: 'b', provider: 'b', model: '' });
    expect(skipped[0]!.reason).toMatchObject({ code: 'configuration', message: 'provider "b" is not configured' });
    expect(error.attempts?.at(-1)).toMatchObject({ target: 'b', provider: 'b', model: '', attempt: 0, skipped: true });
    expect(client.status().route).toEqual(['a/mock-model']);
  });
});

describe('route edits and provider lifecycle', () => {
  it('the implicit route of a single-provider client protects its provider from removal', () => {
    const client = createDecisionClient({ providers: { a: createMockProvider() } });
    client.addProvider('b', createMockProvider());
    expect(() => client.removeProvider('a')).toThrow(/provider "a" is used by route\(s\) <active route>/);
    expect(() => client.removeProvider('a', { prune: true })).toThrow('removing provider "a" would leave the active route empty');
    expect(client.status().providers).toEqual(['a', 'b']);
  });

  it('a route made by setFallbacks protects its providers from removal like setRoute', () => {
    const client = setup({ a: createMockProvider(), b: createMockProvider() }, { route: ['a'] });
    client.setFallbacks(['b']);
    expect(() => client.removeProvider('b')).toThrow(/provider "b" is used by route\(s\) <active route>/);
    client.removeProvider('b', { prune: true });
    expect(client.status().route).toEqual(['a/mock-model']);
  });

  it('setFallbacks takes a route string, like setRoute', () => {
    const client = setup({ a: createMockProvider(), b: createMockProvider(), c: createMockProvider() }, { route: ['a'] });
    client.setFallbacks('c, b');
    expect(client.status().route).toEqual(['a/mock-model', 'c/mock-model', 'b/mock-model']);
  });

  it('setFallbacks given a single target object (not a list) is a configuration error, not a TypeError', () => {
    const client = setup({ a: createMockProvider(), b: createMockProvider() }, { route: ['a'] });
    expect(thrown(() => client.setFallbacks({ provider: 'b' } as never)).message).toBe('route must be an array or a string');
    expect(client.status().route).toEqual(['a/mock-model']);
  });

  it('updateProvider with the same type merges into the existing config (baseUrl, model and key survive)', async () => {
    const fetch = fakeFetch({ json: { model: 'jev-1.14.0', answers: { spam: { type: 'noul', noul: 0.9 } }, usage: {} } });
    const client = createDecisionClient({
      providers: { jev: { type: 'jev', apiKey: 'old', baseUrl: 'http://gpu-box:8080', defaultModel: 'jev-1.14.0' } },
      fetch,
    });
    client.updateProvider('jev', { type: 'jev', headers: { 'x-team': 'ops' } });
    await client.decide(ask);
    expect(fetch.calls[0]!.url.startsWith('http://gpu-box:8080/')).toBe(true);
    expect(fetch.calls[0]!.headers).toMatchObject({ authorization: 'Bearer old', 'x-team': 'ops' });
    expect(fetch.calls[0]!.body.model).toBe('jev-1.14.0');
  });
});

describe('escalation details', () => {
  it('a custom escalation predicate sees the candidate answer with its target and the time spent so far', async () => {
    const clock = new ManualClock();
    const seen: Array<Pick<UntypedDecisionResult, 'target' | 'targetIndex' | 'durationMs'>> = [];
    const client = setup(
      { a: slow(clock, 40), b: createMockProvider() },
      {
        clock,
        escalate: (r) => {
          seen.push({ target: r.target, targetIndex: r.targetIndex, durationMs: r.durationMs });
          return false;
        },
      },
    );
    const result = await client.decide(ask);
    expect(result.provider).toBe('a');
    expect(seen).toEqual([{ target: 'a/mock-model', targetIndex: 0, durationMs: 40 }]);
  });

  it('only the unsure answer’s own attempts are marked escalated, not a successful chunk of a failed target', async () => {
    const a = createMockProvider({
      limits: { maxQuestions: 1 },
      respond: (request) => {
        if (request.questions[0]![0] === 'refund') throw new DecisionError({ code: 'invalid_request', message: 'too long' });
        return {};
      },
    });
    const b = createMockProvider({ respond: () => ({ damaged: answer.boolean(0.6), refund: answer.boolean(0.6) }) });
    const c = createMockProvider();
    const client = setup({ a, b, c }, { maxConcurrentChunks: 1, escalate: { minConfidence: 0.75 } });

    const result = await client.decide(two);

    expect(result).toMatchObject({ provider: 'c', escalated: true });
    expect(result.attempts.map((x) => [x.target, x.chunk, x.error?.code])).toEqual([
      ['a/mock-model', 0, undefined],
      ['a/mock-model', 1, 'invalid_request'],
      ['b/mock-model', undefined, undefined],
      ['c/mock-model', undefined, undefined],
    ]);
    expect(result.attempts.filter((x) => x.escalated).map((x) => x.target)).toEqual(['b/mock-model']);
  });

  it('with hedging, an unsure hedge escalates to the primary still running; if both stay unsure the hedge answer wins and onSuccess reports its own attempt', async () => {
    const clock = new ManualClock(false);
    const escalations: EscalationEvent[] = [];
    const successes: SuccessEvent[] = [];
    const client = createDecisionClient({
      providers: { a: slow(clock, 300, 0.6), b: slow(clock, 50, 0.65) },
      route: ['a', 'b'],
      clock,
      retry: { maxRetries: 0 },
      hedge: { afterMs: 100 },
      escalate: { minConfidence: 0.9 },
      hooks: { onEscalate: (e) => escalations.push(e), onSuccess: (e) => successes.push(e) },
    });

    const pending = client.decide(ask);
    await clock.advance(300);
    const result = await pending;

    expect(result).toMatchObject({ provider: 'b', targetIndex: 1, escalated: true, hedged: true, durationMs: 300 });
    expect(result.answers.spam.probability).toBe(0.65);
    expect(escalations.map((e) => [e.from.label, e.to?.label])).toEqual([
      ['b/mock-model', 'a/mock-model'],
      ['a/mock-model', undefined],
    ]);
    expect(escalations[1]).not.toHaveProperty('to');
    expect(successes).toHaveLength(1);
    expect(successes[0]).toMatchObject({ target: { label: 'b/mock-model' }, attempt: 1, targetIndex: 1, durationMs: 50, totalDurationMs: 300 });
  });
});

describe('what hook events and attempt records report', () => {
  it('onAttempt and onFallback name targets with their resolved model; events of a call without metadata carry no metadata key', async () => {
    const attempts: unknown[] = [];
    const fallbacks: FallbackEvent[] = [];
    const client = setup(
      { a: createMockProvider({ failures: ['server'] }), b: createMockProvider({ defaultModel: 'b-2' }) },
      { hooks: { onAttempt: (e) => attempts.push(e.target), onFallback: (e) => fallbacks.push(e) } },
    );
    const result = await client.decide(ask, { requestId: 'req-1' });
    expect(result.model).toBe('b-2');
    expect(attempts).toStrictEqual([
      { label: 'a/mock-model', provider: 'a', model: 'mock-model' },
      { label: 'b/b-2', provider: 'b', model: 'b-2' },
    ]);
    expect(fallbacks).toHaveLength(1);
    const { error, ...rest } = fallbacks[0]!;
    expect(error.code).toBe('server');
    expect(rest).toStrictEqual({
      requestId: 'req-1',
      from: { label: 'a/mock-model', provider: 'a', model: 'mock-model' },
      to: { label: 'b/b-2', provider: 'b', model: 'b-2' },
    });
  });

  it('a hedge loser’s in-flight attempt is recorded as cancelled because the winner answered first', async () => {
    const clock = new ManualClock(false);
    const client = createDecisionClient({
      providers: { a: slow(clock, 1_000), b: slow(clock, 50) },
      route: ['a', 'b'],
      clock,
      retry: { maxRetries: 0 },
      hedge: { afterMs: 100 },
    });
    const pending = client.decide(ask);
    await clock.advance(150);
    const result = await pending;
    expect(result.provider).toBe('b');
    expect(result.attempts.find((x) => x.target === 'a/mock-model')?.error).toMatchObject({
      code: 'aborted',
      message: 'cancelled: b/mock-model answered first',
    });
  });

  it('a hedge cancelled by an earlier target’s non-fallback failure is recorded with that reason', async () => {
    const clock = new ManualClock(false);
    const a = createMockProvider({
      respond: (_r, ctx) =>
        clock.sleep(150, ctx.signal).then(() => {
          throw new DecisionError({ code: 'invalid_request', message: 'schema mismatch' });
        }),
    });
    const client = createDecisionClient({
      providers: { a, b: slow(clock, 1_000) },
      route: ['a', 'b'],
      clock,
      retry: { maxRetries: 0 },
      hedge: { afterMs: 100 },
      fallbackOn: ['server'],
    });
    const pending = rejection(client.decide(ask));
    await clock.advance(150);
    const error = await pending;
    expect(error.code).toBe('invalid_request');
    expect(error.attempts?.find((x) => x.target === 'b/mock-model')?.error).toMatchObject({
      code: 'aborted',
      message: 'cancelled: a/mock-model failed with invalid_request, which does not fall back',
    });
  });

  it('a chunk cancelled because its sibling failed is recorded as such; the sibling keeps the real error', async () => {
    const clock = new ManualClock(false);
    const a = createMockProvider({
      limits: { maxQuestions: 1 },
      respond: async (request, ctx) => {
        if (request.questions[0]![0] === 'refund') throw new DecisionError({ code: 'invalid_request', message: 'bad option' });
        await clock.sleep(1_000, ctx.signal);
        return {};
      },
    });
    const client = setup({ a, b: createMockProvider() }, { clock });
    const result = await client.decide(two);
    expect(result.provider).toBe('b');
    const records = result.attempts.filter((x) => x.target === 'a/mock-model');
    expect(records.map((x) => [x.chunk, x.error?.code, x.error?.message])).toEqual([
      [1, 'invalid_request', 'bad option'],
      [0, 'aborted', 'cancelled: another chunk failed'],
    ]);
  });

  it('an attempt timeout names the target and the budget', async () => {
    const clock = new ManualClock(false);
    const client = createDecisionClient({
      providers: { a: slow(clock, 10_000), b: createMockProvider() },
      route: ['a', 'b'],
      clock,
      retry: { maxRetries: 0 },
      attemptTimeoutMs: 50,
    });
    const pending = client.decide(ask);
    await clock.advance(50);
    const result = await pending;
    expect(result.attempts[0]!.error).toMatchObject({ code: 'timeout', message: 'a/mock-model: attempt timed out after 50 ms' });
  });

  it('the overall deadline error names the budget, is not retryable, and a caller abort says it was aborted', async () => {
    const clock = new ManualClock(false);
    const client = createDecisionClient({ providers: { a: slow(clock, 10_000) }, clock, retry: { maxRetries: 0 }, timeoutMs: 500 });

    const late = rejection(client.decide(ask));
    await clock.advance(500);
    expect(await late).toMatchObject({ code: 'timeout', message: 'decide() exceeded its 500 ms budget', retryable: false });

    const controller = new AbortController();
    const cancelled = rejection(client.decide(ask, { signal: controller.signal }));
    const reason = new Error('user left');
    controller.abort(reason);
    const error = await cancelled;
    expect(error).toMatchObject({ code: 'aborted', message: 'The decision request was aborted' });
    expect(error.cause).toBe(reason);
  });

  it('a call leaves no abort listeners on the caller’s signal, whether it succeeds or fails', async () => {
    const controller = new AbortController();
    const client = setup({ a: createMockProvider({ failures: ['server'] }), b: createMockProvider() });
    await client.decide(ask, { signal: controller.signal });
    expect(getEventListeners(controller.signal, 'abort')).toHaveLength(0);
    const failing = setup({ a: createMockProvider({ failures: ['server'] }) });
    await rejection(failing.decide(ask, { signal: controller.signal }));
    expect(getEventListeners(controller.signal, 'abort')).toHaveLength(0);
  });
});

describe('custom providers', () => {
  it('ctx.now() is the client’s clock', async () => {
    const clock = new ManualClock();
    const seen: number[] = [];
    const client = setup(
      {
        a: custom((ctx) => {
          seen.push(ctx.now());
          return { answers: { spam: answer.boolean(0.9) }, raw: null };
        }),
      },
      { clock },
    );
    await client.decide(ask);
    expect(seen).toEqual([clock.now()]);
  });

  it('the abort reason a provider sees names the budget that ran out: the attempt timeout or the whole call’s', async () => {
    const clock = new ManualClock(false);
    const reasons: unknown[] = [];
    const hang = custom(
      (ctx) =>
        new Promise((_resolve, reject) => {
          ctx.signal.addEventListener('abort', () => {
            reasons.push(ctx.signal.reason);
            reject(ctx.signal.reason);
          });
        }),
    );
    const client = createDecisionClient({ providers: { a: hang }, clock, retry: { maxRetries: 0 }, attemptTimeoutMs: 50, timeoutMs: 500 });

    const first = rejection(client.decide(ask));
    await clock.advance(50);
    await first;
    const second = rejection(client.decide(ask, { attemptTimeoutMs: 1_000 }));
    await clock.advance(500);
    await second;

    expect(reasons.map((r) => [(r as Error).name, (r as Error).message])).toEqual([
      ['TimeoutError', 'attempt timed out after 50 ms'],
      ['TimeoutError', 'decide() exceeded its 500 ms budget'],
    ]);
  });

  it('a non-DecisionError thrown by a provider becomes a network error carrying the provider, model and original cause', async () => {
    const bug = new TypeError("Cannot read properties of undefined (reading 'scores')");
    const client = setup({
      a: custom(() => {
        throw bug;
      }),
      b: createMockProvider(),
    });
    const result = await client.decide(ask);
    expect(result.attempts[0]!.error).toMatchObject({ code: 'network', provider: 'a', model: 'v1', message: bug.message });
    expect(result.attempts[0]!.error?.cause).toBe(bug);
  });

  it('an AbortError raised by the provider’s own transport is a timeout naming the target', async () => {
    const own = new DOMException('The operation timed out.', 'TimeoutError');
    const client = setup({
      a: custom(() => {
        throw own;
      }),
      b: createMockProvider(),
    });
    const result = await client.decide(ask);
    expect(result.attempts[0]!.error).toMatchObject({ code: 'timeout', message: 'a/v1: the request was aborted by the transport' });
    expect(result.attempts[0]!.error?.cause).toBe(own);
  });

  it('a null response is an invalid response, not a network error', async () => {
    const client = setup({ a: custom(() => null), b: createMockProvider() });
    const result = await client.decide(ask);
    expect(result.attempts[0]!.error).toMatchObject({ code: 'invalid_response', message: 'a/v1: provider returned no answers object' });
  });

  it('a response missing several answers lists every missing id', async () => {
    const client = setup({ a: custom(() => ({ answers: {}, raw: null })), b: createMockProvider() });
    const result = await client.decide(two);
    expect(result.attempts[0]!.error?.message).toBe('a/v1: response is missing answers for "damaged", "refund"');
  });

  it('a refusal error names the model that served it, or the requested model when the provider reports none', async () => {
    const silent = custom(() => ({ answers: { spam: answer.refusal('policy') }, raw: null }));
    const reporting = createMockProvider({ respond: () => ({ model: 'm-served', answers: { spam: answer.refusal() }, raw: null }) });
    const client = setup({ a: silent, b: reporting, c: createMockProvider() });
    const result = await client.decide(ask);
    expect(result.attempts.map((x) => [x.target, x.error?.code, x.error?.model])).toEqual([
      ['a/v1', 'content_blocked', 'v1'],
      ['b/mock-model', 'content_blocked', 'm-served'],
      ['c/mock-model', undefined, undefined],
    ]);
  });
});

describe('request shape mistakes', () => {
  it('decide(undefined) and decide(null) reject with invalid_request (and onFailure), not a TypeError', async () => {
    const failures: string[] = [];
    const a = createMockProvider();
    const client = setup({ a }, { hooks: { onFailure: (e) => failures.push(e.error.code) } });
    expect((await rejection(client.decide(undefined as never))).code).toBe('invalid_request');
    const error = await rejection(client.decide(null as never));
    expect(error.code).toBe('invalid_request');
    expect(error.message).toMatch(/^decide\(\) takes a request object: decide\(\{ input, questions \}, options\), got null;/);
    expect(failures).toEqual(['invalid_request', 'invalid_request']);
    expect(a.calls).toHaveLength(0);
  });
});

describe('configuration errors', () => {
  it.each([
    ['a string', 'gemini'],
    ['an empty object', {}],
  ])('providers given as %s needs at least one provider', (_name, providers) => {
    expect(thrown(() => build({ providers })).message).toBe('at least one provider must be configured');
  });

  it('a config that is a string (e.g. a route) is rejected as not an object', () => {
    expect(thrown(() => build('gemini, jev' as never)).message).toBe('config must be an object');
  });

  it('provider names with surrounding spaces are rejected, at construction and in addProvider', () => {
    expect(thrown(() => build({ providers: { 'local ': createMockProvider(), b: createMockProvider() }, route: ['b'] })).message).toMatch(
      /^invalid provider name "local "/,
    );
    const client = setup({ a: createMockProvider() });
    expect(() => client.addProvider(' b', createMockProvider())).toThrow(/invalid provider name " b"/);
    expect(client.status().providers).toEqual(['a']);
  });

  it('a route naming an unknown provider lists the known ones', () => {
    expect(() => setup({ a: createMockProvider(), b: createMockProvider() }, { route: ['a', 'c'] })).toThrow(
      'route references unknown provider "c" (known: a, b)',
    );
  });

  it('an unknown per-call route name lists the named routes, or says there are none', async () => {
    const withRoutes = setup({ a: createMockProvider() }, { routes: { cheap: ['a'], careful: ['a'] } });
    expect((await rejection(withRoutes.decide(ask, { route: 'cheep' }))).message).toBe(
      'unknown route or provider "cheep" (did you mean "cheap"?) (routes: cheap, careful; providers: a)',
    );
    const without = setup({ a: createMockProvider() });
    expect((await rejection(without.decide(ask, { route: 'cheep' }))).message).toBe('unknown route or provider "cheep" (routes: none; providers: a)');
  });

  it('circuitBreaker.cooldownMs must be a non-negative number; 0 is allowed', () => {
    for (const [cooldownMs, shown] of [[-1, '-1'], ['30000', '"30000"']] as const) {
      expect(thrown(() => build({ providers: { a: createMockProvider() }, circuitBreaker: { cooldownMs } })).message).toBe(
        `circuitBreaker.cooldownMs must be a non-negative number, got ${shown}`,
      );
    }
    expect(() => build({ providers: { a: createMockProvider() }, circuitBreaker: { cooldownMs: 0 } })).not.toThrow();
  });

  it("retry jitter 'equal' is accepted", () => {
    const client = setup({ a: createMockProvider() }, { retry: { jitter: 'equal' } });
    expect(client.status().settings.retry.jitter).toBe('equal');
  });

  it('a misspelled escalation key names the escalate policy and the right spelling', () => {
    expect(thrown(() => build({ providers: { a: createMockProvider() }, escalate: { minConfidance: 0.8 } })).message).toMatch(
      /^config\.escalate: unknown option "minConfidance" \(did you mean "minConfidence"\?\)/,
    );
  });

  it('fallbackOn with an unknown code lists the valid codes; a non-string code is reported, not a TypeError', () => {
    const codes =
      'authentication, permission, invalid_request, not_found, rate_limited, quota_exceeded, overloaded, server, timeout, network, aborted, unsupported, invalid_response, content_blocked, circuit_open, disabled, configuration, all_targets_failed';
    expect(thrown(() => build({ providers: { a: createMockProvider() }, fallbackOn: ['xyzzy'] })).message).toBe(
      `config.fallbackOn: unknown error code "xyzzy"; codes: ${codes}`,
    );
    expect(thrown(() => build({ providers: { a: createMockProvider() }, fallbackOn: [503] })).message).toMatch(
      /^config\.fallbackOn: unknown error code 503;/,
    );
  });

  it('values of the wrong kind are described as an array, null or an object', async () => {
    expect(thrown(() => build({ providers: { a: createMockProvider() }, retry: [] })).message).toMatch(/config\.retry must be an object .*got an array$/);
    const client = setup({ a: createMockProvider() });
    expect((await rejection(client.decide(ask, { signal: {} } as never))).message).toMatch(/got an object$/);
  });

  it('a signal-like object needs both aborted and addEventListener to pass as an AbortSignal', async () => {
    const a = createMockProvider();
    const client = setup({ a });
    for (const signal of [{ aborted: false }, { addEventListener() {} }]) {
      const error = await rejection(client.decide(ask, { signal } as never));
      expect(error.message).toMatch(/^decide\(\) options\.signal must be an AbortSignal/);
    }
    expect(a.calls).toHaveLength(0);
  });

  it('configure() points every construction-only key to its dedicated method', () => {
    const client = setup({ a: createMockProvider() });
    for (const key of ['providers', 'route', 'routes', 'defaultRoute', 'hooks', 'onHookError', 'fetch', 'clock', 'random']) {
      expect(() => client.configure({ [key]: {} } as never), key).toThrow(
        `configure() cannot change \`${key}\`; use the dedicated method (setRoute, addProvider, on, ...)`,
      );
    }
    expect(() => client.configure({ fallbacks: ['a'] } as never)).toThrow(/^configure\(\): unknown option "fallbacks" \(use setFallbacks\(\)\)/);
  });

  it('on(null) is rejected up front instead of breaking every later call', async () => {
    const client = setup({ a: createMockProvider() });
    expect(() => client.on(null as never)).toThrow(/^on\(\) takes a hooks object/);
    expect((await client.decide(ask)).provider).toBe('a');
  });

  it('a hooks object may hold non-function fields named like hooks and helpers with "on" inside their name', async () => {
    const seen: string[] = [];
    const metrics = {
      onSuccessCount: 0,
      jsonLine(label: string) {
        return JSON.stringify({ label });
      },
      onSuccess(e: SuccessEvent) {
        metrics.onSuccessCount++;
        seen.push(metrics.jsonLine(e.target.label));
      },
    };
    const client = setup({ a: createMockProvider() });
    expect(() => client.on(metrics)).not.toThrow();
    await client.decide(ask);
    expect(seen).toEqual(['{"label":"a/mock-model"}']);
  });
});

describe('unlimited budgets with a custom clock', () => {
  it('attemptTimeoutMs and timeoutMs Infinity start no timer at all', async () => {
    const clock = new ManualClock();
    const requested: number[] = [];
    const setTimer = clock.setTimer.bind(clock);
    clock.setTimer = (fn: () => void, ms: number) => {
      requested.push(ms);
      return setTimer(fn, ms);
    };
    const client = createDecisionClient({ providers: { a: createMockProvider() }, clock, attemptTimeoutMs: Infinity, timeoutMs: Infinity });
    await client.decide({ input: 'x', questions: { d: q.boolean('D?') } });
    expect(requested).toEqual([]);
  });
});

