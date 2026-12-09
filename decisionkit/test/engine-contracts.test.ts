/**
 * Contracts of the router's engine that a user can observe but that are easy
 * to break silently: retry backoff against the overall deadline, aborts during
 * a backoff, escalation edge cases, malformed custom-provider responses, chunk
 * bookkeeping, the attempt audit trail and per-call option validation.
 */
import { afterEach, describe, expect, it } from 'vitest';
import {
  AllTargetsFailedError,
  DecisionError,
  createDecisionClient,
  q,
  type DecideOptions,
  type DecisionClientConfig,
  type DecisionProvider,
} from '../src/index.js';
import type { AttemptFailedEvent } from '../src/core/events.js';
import type { Clock } from '../src/core/runtime.js';
import type { ProviderResponse } from '../src/providers/types.js';
import { MOCK_LIMITS, answer, createMockProvider, respondWith } from '../src/testing.js';
import { ManualClock, flushMicrotasks } from './helpers/clock.js';

const ask = { input: 'WIN A FREE CRUISE, click now', questions: { spam: q.boolean('Is it spam?') } };

function setup(providers: Record<string, DecisionProvider>, extra: Partial<DecisionClientConfig> = {}) {
  const clock = extra.clock instanceof ManualClock ? extra.clock : new ManualClock();
  const failed: AttemptFailedEvent[] = [];
  const attempts: string[] = [];
  const client = createDecisionClient({
    providers,
    route: Object.keys(providers),
    clock,
    random: () => 0.5,
    retry: { jitter: 'none', maxRetries: 0 },
    hooks: {
      onAttempt: (e) => attempts.push(`${e.target.label}#${e.attempt}`),
      onAttemptFailed: (e) => failed.push(e),
    },
    ...extra,
  });
  return { client, clock, failed, attempts };
}

/** A custom provider that returns (or throws) the scripted values in order, ignoring its signal. */
function scripted(name: string, script: ReadonlyArray<() => unknown>): DecisionProvider & { calls: number } {
  const provider = {
    name,
    protocol: 'custom',
    defaultModel: 'v1',
    calls: 0,
    limits: () => MOCK_LIMITS,
    async decide(): Promise<ProviderResponse> {
      const step = script[Math.min(provider.calls++, script.length - 1)]!;
      return step() as ProviderResponse;
    },
  };
  return provider;
}

const spamAnswer = (p: number) => () => ({ answers: { spam: answer.boolean(p) }, raw: null });

async function rejection(promise: Promise<unknown>): Promise<DecisionError> {
  const outcome = await promise.then(
    () => undefined,
    (e: unknown) => e,
  );
  expect(outcome, 'expected the call to fail').toBeInstanceOf(DecisionError);
  return outcome as DecisionError;
}

describe('retry backoff vs the overall deadline', () => {
  it('skips a retry whose backoff would end exactly at the deadline and falls back at once, without sleeping', async () => {
    const a = createMockProvider({ failures: ['server'] });
    const b = createMockProvider();
    const { client, clock, failed } = setup(
      { a, b },
      { timeoutMs: 400, retry: { maxRetries: 2, initialDelayMs: 400, jitter: 'none' } },
    );

    const result = await client.decide(ask);

    expect(result.provider).toBe('b');
    expect(result.durationMs).toBe(0);
    expect(a.calls).toHaveLength(1);
    expect(clock.sleeps).toEqual([]);
    expect(result.attempts.map((x) => [x.target, x.error?.code])).toEqual([
      ['a/mock-model', 'server'],
      ['b/mock-model', undefined],
    ]);
    // No retry is announced when none will happen: the key is absent, not undefined.
    expect(failed).toHaveLength(1);
    expect(Object.hasOwn(failed[0]!, 'retryInMs')).toBe(false);
  });

  it('with no fallback left, reports the real failure immediately instead of sleeping into a deadline timeout', async () => {
    const a = createMockProvider({ failures: ['overloaded', 'overloaded'] });
    const { client, clock } = setup({ a }, { timeoutMs: 400, retry: { maxRetries: 2, initialDelayMs: 500, jitter: 'none' } });

    const error = await rejection(client.decide(ask));

    expect(error).toBeInstanceOf(AllTargetsFailedError);
    expect((error as AllTargetsFailedError).lastError?.code).toBe('overloaded');
    expect(a.calls).toHaveLength(1);
    expect(clock.sleeps).toEqual([]);
  });

  it('without a deadline (timeoutMs: Infinity) the retry waits however long the backoff is', async () => {
    const tenMinutes = 600_000;
    const a = createMockProvider({ failures: ['server'], respond: () => ({ spam: answer.boolean(0.9) }) });
    const b = createMockProvider();
    const { client, clock, failed } = setup(
      { a, b },
      { timeoutMs: Infinity, retry: { maxRetries: 1, initialDelayMs: tenMinutes, maxDelayMs: tenMinutes, jitter: 'none' } },
    );

    const result = await client.decide(ask);

    expect(result.provider).toBe('a');
    expect(a.calls.map((c) => c.attempt)).toEqual([1, 2]);
    expect(b.calls).toHaveLength(0);
    expect(clock.sleeps).toEqual([tenMinutes]);
    expect(failed.map((e) => e.retryInMs)).toEqual([tenMinutes]);
  });
});

describe('aborts during a retry backoff', () => {
  it('a caller abort while waiting to retry rejects with aborted (caller reason as cause): no retry, no fallback, no extra attempt record', async () => {
    const clock = new ManualClock(false);
    const a = createMockProvider({ failures: ['server'] });
    const b = createMockProvider();
    const { client } = setup({ a, b }, { clock, retry: { maxRetries: 2, initialDelayMs: 1000, jitter: 'none' } });
    const controller = new AbortController();
    const reason = new Error('user navigated away');

    const pending = rejection(client.decide(ask, { signal: controller.signal }));
    await clock.advance(400); // a#1 failed at once; 600 ms of backoff remain
    controller.abort(reason);
    const error = await pending;

    expect(error.code).toBe('aborted');
    expect(error.cause).toBe(reason);
    expect(a.calls).toHaveLength(1);
    expect(b.calls).toHaveLength(0);
    expect(error.attempts?.map((x) => [x.target, x.attempt, x.error?.code])).toEqual([['a/mock-model', 1, 'server']]);
    expect(clock.pendingTimers).toBe(0);
  });

  it('a clock whose sleep fails turns the backoff into a target failure recorded as attempt 0 and reported as lastError', async () => {
    const inner = new ManualClock(false);
    const brokenSleep: Clock = {
      now: () => inner.now(),
      setTimer: (fn, ms) => inner.setTimer(fn, ms),
      sleep: () => Promise.reject(new Error('timer service unavailable')),
    };
    // One request per question, one at a time, 250 ms each; the second one fails retryably.
    let calls = 0;
    const a = createMockProvider({
      limits: { maxQuestions: 1 },
      respond: (req, ctx) =>
        new Promise((resolve, reject) => {
          const failNow = ++calls === 2;
          inner.setTimer(() => {
            if (failNow) reject(new DecisionError({ code: 'server', message: 'upstream 500', retryable: true }));
            else resolve({ [req.questions[0]![0]]: answer.boolean(0.9) });
          }, 250);
          ctx.signal.addEventListener('abort', () => reject(ctx.signal.reason), { once: true });
        }),
    });
    const client = createDecisionClient({
      providers: { a },
      clock: brokenSleep,
      random: () => 0.5,
      maxConcurrentChunks: 1,
      retry: { maxRetries: 2, initialDelayMs: 100, jitter: 'none' },
    });

    const pending = rejection(client.decide({ input: 'x', questions: { first: q.boolean('1?'), second: q.boolean('2?') } }));
    await inner.advance(500);
    const error = (await pending) as AllTargetsFailedError;

    expect(error).toBeInstanceOf(AllTargetsFailedError);
    expect(a.calls).toHaveLength(2);
    expect(error.attempts.map((x) => [x.chunk, x.attempt, x.durationMs, x.error?.code])).toEqual([
      [0, 1, 250, undefined],
      [1, 1, 250, 'server'],
      [undefined, 0, 500, 'network'],
    ]);
    expect(error.lastError?.message).toBe('timer service unavailable');
  });
});

describe('escalation edge cases', () => {
  it('escalate.questions may name ids the request did not ask: they are ignored and the asked ones still escalate', async () => {
    const a = createMockProvider({ respond: () => ({ spam: answer.boolean(0.6) }) });
    const b = createMockProvider({ respond: () => ({ spam: answer.boolean(0.97) }) });
    const { client } = setup({ a, b }, { escalate: { minConfidence: 0.9, questions: ['not_asked', 'spam'] } });

    const result = await client.decide(ask);

    expect(result).toMatchObject({ provider: 'b', escalated: true });
    expect(result.answers.spam.probability).toBe(0.97);
  });

  it('a multi-select option whose confidence equals minConfidence is confident enough; just below escalates', async () => {
    const questions = { topics: q.multi('Which topics are mentioned?', ['refund', 'delivery']) };
    const run = async (refund: number) => {
      const a = createMockProvider({ respond: respondWith(questions, { topics: { refund, delivery: 0.2 } }) });
      const b = createMockProvider();
      const { client } = setup({ a, b }, { escalate: { minConfidence: 0.8 } });
      const result = await client.decide({ input: 'Where is my parcel? I want my money back.', questions });
      return { provider: result.provider, escalated: result.escalated, secondOpinions: b.calls.length };
    };

    // refund 0.8 and delivery 0.2 both have confidence exactly 0.8.
    expect(await run(0.8)).toEqual({ provider: 'a', escalated: false, secondOpinions: 0 });
    expect(await run(0.79)).toEqual({ provider: 'b', escalated: true, secondOpinions: 1 });
  });
});

describe('custom providers returning malformed responses', () => {
  it.each<[string, () => unknown]>([
    ['null', () => null],
    ['undefined', () => undefined],
    ['a string', () => 'yes'],
    ['an object without answers', () => ({ raw: { ok: true } })],
    ['answers: null', () => ({ answers: null, raw: null })],
  ])('a response that is %s fails the attempt as a retryable invalid_response', async (_name, malformed) => {
    const a = scripted('a', [malformed, spamAnswer(0.9)]);
    const { client } = setup({ a }, { retry: { maxRetries: 1, initialDelayMs: 10, jitter: 'none' } });

    const result = await client.decide(ask);

    expect(result.answers.spam.probability).toBe(0.9);
    expect(a.calls).toBe(2);
    const [first] = result.attempts;
    expect(first?.error).toMatchObject({ code: 'invalid_response', retryable: true });
    expect(first?.error?.message).toMatch(/provider returned no answers object/);
  });
});

describe('multi-request (chunked) calls', () => {
  const three = { q0: q.boolean('Q0?'), q1: q.boolean('Q1?'), q2: q.boolean('Q2?') };

  it('requestIds lists only the ids providers actually returned', async () => {
    const ids: Record<string, string | undefined> = { q0: 'req-q0', q1: undefined, q2: '' };
    const a = createMockProvider({
      limits: { maxQuestions: 1 },
      respond: (req) => {
        const id = req.questions[0]![0];
        const response: ProviderResponse = { answers: { [id]: answer.boolean(0.9) }, raw: id };
        if (ids[id] !== undefined) response.requestId = ids[id];
        return response;
      },
    });
    const single = createMockProvider();
    const { client } = setup({ a });

    expect((await client.decide({ input: 'x', questions: three })).requestIds).toEqual(['req-q0']);
    // A provider that returns no request id at all yields an empty list.
    const { client: plain } = setup({ single });
    expect((await plain.decide(ask)).requestIds).toEqual([]);
  });

  it('answers, raw bodies and request ids follow chunk order even when chunks finish out of order', async () => {
    const clock = new ManualClock(false);
    const latency: Record<string, number> = { q0: 30, q1: 10, q2: 20 };
    const a = createMockProvider({
      limits: { maxQuestions: 1 },
      respond: async (req, ctx) => {
        const id = req.questions[0]![0];
        await clock.sleep(latency[id]!, ctx.signal);
        return { answers: { [id]: answer.boolean(latency[id]! / 100) }, raw: id, requestId: `req-${id}` };
      },
    });
    const { client } = setup({ a }, { clock, maxConcurrentChunks: 3 });

    const pending = client.decide({ input: 'x', questions: three });
    await clock.advance(30);
    const result = await pending;

    expect(result.durationMs).toBe(30);
    expect(result.raw).toEqual(['q0', 'q1', 'q2']);
    expect(result.requestIds).toEqual(['req-q0', 'req-q1', 'req-q2']);
    expect([result.answers.q0.probability, result.answers.q1.probability, result.answers.q2.probability]).toEqual([0.3, 0.1, 0.2]);
  });

  it('reports the failing chunk’s own error when the chunks before it already answered', async () => {
    const clock = new ManualClock(false);
    const a = createMockProvider({
      limits: { maxQuestions: 1 },
      respond: async (req, ctx) => {
        const id = req.questions[0]![0];
        if (id === 'q1') {
          await clock.sleep(10, ctx.signal);
          throw new DecisionError({ code: 'authentication', message: 'key revoked' });
        }
        return {};
      },
    });
    const { client } = setup({ a }, { clock, maxConcurrentChunks: 2 });

    const pending = rejection(client.decide({ input: 'x', questions: { q0: three.q0, q1: three.q1 } }));
    await clock.advance(10);
    const error = (await pending) as AllTargetsFailedError;

    expect(error).toBeInstanceOf(AllTargetsFailedError);
    expect(error.lastError).toMatchObject({ code: 'authentication', message: 'key revoked' });
    expect(error.attempts.map((x) => [x.chunk, x.error?.code])).toEqual([
      [0, undefined],
      [1, 'authentication'],
    ]);
  });

  it('a chunk failure cancels its in-flight siblings (recorded as aborted, not as the sibling’s error) and starts no further chunks', async () => {
    const clock = new ManualClock(false);
    const four = { ...three, q3: q.boolean('Q3?') };
    const a = createMockProvider({
      limits: { maxQuestions: 1 },
      respond: async (req, ctx) => {
        const id = req.questions[0]![0];
        if (id === 'q1') throw new DecisionError({ code: 'authentication', message: 'key revoked' });
        await clock.sleep(1000, ctx.signal);
        return {};
      },
    });
    const b = createMockProvider();
    const { client } = setup({ a, b }, { clock, maxConcurrentChunks: 2 });

    const pending = client.decide({ input: 'x', questions: four });
    await clock.advance(0);
    const result = await pending;

    expect(result.provider).toBe('b');
    expect(a.calls.map((c) => c.request.questions[0]![0])).toEqual(['q0', 'q1']);
    const ofA = result.attempts.filter((x) => x.provider === 'a');
    expect(ofA.map((x) => [x.chunk, x.error?.code])).toEqual(
      expect.arrayContaining([
        [0, 'aborted'],
        [1, 'authentication'],
      ]),
    );
    expect(ofA).toHaveLength(2);
    expect(clock.pendingTimers).toBe(0);
  });
});

describe('cancellation before an attempt starts', () => {
  it('an already-aborted caller signal starts no attempt: no provider call, no onAttempt event, the reason is the cause', async () => {
    const a = createMockProvider();
    const { client, attempts } = setup({ a });
    const reason = new Error('request superseded');

    const error = await rejection(client.decide(ask, { signal: AbortSignal.abort(reason) }));

    expect(error.code).toBe('aborted');
    expect(error.cause).toBe(reason);
    expect(a.calls).toHaveLength(0);
    expect(attempts).toEqual([]);
    expect(error.attempts).toEqual([]);
  });
});

describe('providers that ignore their abort signal', () => {
  const unhandled: unknown[] = [];
  const onUnhandled = (reason: unknown): void => {
    unhandled.push(reason);
  };
  afterEach(() => {
    process.off('unhandledRejection', onUnhandled);
    unhandled.length = 0;
  });

  /** A provider that is busy (advancing the auto-advancing clock synchronously) before it settles. */
  function busy(clock: ManualClock, ms: number, settle: () => ProviderResponse): DecisionProvider {
    return {
      name: 'busy',
      protocol: 'custom',
      defaultModel: 'v1',
      limits: () => MOCK_LIMITS,
      decide() {
        void clock.sleep(ms); // no signal: this provider ignores cancellation
        return Promise.resolve().then(settle);
      },
    };
  }

  it('an attempt that overran attemptTimeoutMs before returning is a timeout, even though the provider answered', async () => {
    const clock = new ManualClock(true);
    const a = busy(clock, 2000, spamAnswer(0.9));
    const b = createMockProvider({ respond: () => ({ spam: answer.boolean(0.1) }) });
    const { client } = setup({ a, b }, { clock, attemptTimeoutMs: 1000 });

    const result = await client.decide(ask);

    expect(result.provider).toBe('b');
    expect(result.attempts[0]).toMatchObject({ target: 'a/v1', attempt: 1, error: { code: 'timeout' } });
  });

  it('its late rejection, after the attempt was given up, is not an unhandled rejection', async () => {
    process.on('unhandledRejection', onUnhandled);
    const clock = new ManualClock(true);
    const a = busy(clock, 2000, () => {
      throw new Error('late failure');
    });
    const b = createMockProvider();
    const { client } = setup({ a, b }, { clock, attemptTimeoutMs: 1000 });

    const result = await client.decide(ask);
    await flushMicrotasks(5);

    expect(result.provider).toBe('b');
    expect(unhandled).toEqual([]);
  });
});

describe('fallback policy', () => {
  /** A target that itself reports `aborted`, although the caller never aborted. */
  const abortingProvider = () =>
    scripted('a', [
      () => {
        throw new DecisionError({ code: 'aborted', message: 'upstream cancelled the job' });
      },
    ]);

  it.each<[string, DecisionClientConfig['fallbackOn']]>([
    ['a predicate accepting every error', () => true],
    ['a code list naming aborted', ['aborted', 'server']],
  ])('an aborted error never falls back, even with %s', async (_name, fallbackOn) => {
    const a = abortingProvider();
    const b = createMockProvider();
    const { client } = setup({ a, b }, { fallbackOn: fallbackOn! });

    const error = await rejection(client.decide(ask));

    expect(error.code).toBe('aborted');
    expect(error.message).toBe('upstream cancelled the job');
    expect(b.calls).toHaveLength(0);
  });
});

describe('attempt audit trail', () => {
  it('a hedge cancelled during its retry backoff (an earlier target failed terminally) adds no attempt record', async () => {
    const clock = new ManualClock(false);
    const after = (ms: number, outcome: () => Record<string, ReturnType<typeof answer.boolean>>) =>
      createMockProvider({
        respond: async (_req, ctx) => {
          await clock.sleep(ms, ctx.signal);
          return outcome();
        },
      });
    const a = after(500, () => ({ spam: answer.boolean(0.9) }));
    const b = after(200, () => {
      throw new DecisionError({ code: 'invalid_request', message: 'rejected by b' });
    });
    const c = createMockProvider({ failures: ['server'] });
    const { client } = setup(
      { a, b, c },
      {
        clock,
        hedge: { afterMs: 100, maxParallel: 3 },
        fallbackOn: ['server'],
        retry: { maxRetries: 1, initialDelayMs: 1000, jitter: 'none' },
      },
    );

    const pending = client.decide(ask);
    await clock.advance(200); // b starts at 100, c at 200: c fails and waits 1000 ms to retry
    await clock.advance(100); // b fails terminally at 300: c (after it) is cancelled mid-backoff
    await clock.advance(200); // a answers at 500
    const result = await pending;

    expect(result.provider).toBe('a');
    expect(c.calls).toHaveLength(1);
    expect(result.attempts.map((x) => [x.target, x.attempt, x.error?.code])).toEqual([
      ['c/mock-model', 1, 'server'],
      ['b/mock-model', 1, 'invalid_request'],
      ['a/mock-model', 1, undefined],
    ]);
  });

  it('an answer that breaks the schema after a successful round-trip is recorded on that attempt, not as an extra one', async () => {
    const clock = new ManualClock(false);
    const a = createMockProvider({
      respond: async (_req, ctx) => {
        await clock.sleep(40, ctx.signal);
        return { spam: answer.choice({ yes: 1 }) }; // a choice for a yes/no question
      },
    });
    const b = createMockProvider();
    const { client } = setup({ a, b }, { clock });

    const pending = client.decide(ask);
    await clock.advance(40);
    const result = await pending;

    expect(result.provider).toBe('b');
    const ofA = result.attempts.filter((x) => x.provider === 'a');
    expect(ofA).toEqual([expect.objectContaining({ attempt: 1, durationMs: 40, error: expect.objectContaining({ code: 'invalid_response' }) })]);
  });

  it('with several chunks, such an error is recorded on the last attempt of that target only', async () => {
    const a = createMockProvider({
      limits: { maxQuestions: 1 },
      respond: (req) => {
        const id = req.questions[0]![0];
        return { [id]: id === 'second' ? answer.score([0.5, 0.5]) : answer.boolean(0.9) };
      },
    });
    const b = createMockProvider();
    const { client } = setup({ a, b }, { maxConcurrentChunks: 1 });

    const result = await client.decide({ input: 'x', questions: { first: q.boolean('1?'), second: q.boolean('2?') } });

    expect(result.provider).toBe('b');
    expect(result.attempts.filter((x) => x.provider === 'a').map((x) => [x.chunk, x.attempt, x.error?.code])).toEqual([
      [0, 1, undefined],
      [1, 1, 'invalid_response'],
    ]);
  });

  it('a plain provider failure is recorded exactly once per round-trip', async () => {
    const a = createMockProvider({ failures: ['server', 'invalid_request'] });
    const b = createMockProvider();
    const { client } = setup({ a, b }, { retry: { maxRetries: 1, initialDelayMs: 5, jitter: 'none' } });

    const result = await client.decide(ask);

    expect(result.attempts.map((x) => [x.target, x.attempt, x.error?.code])).toEqual([
      ['a/mock-model', 1, 'server'],
      ['a/mock-model', 2, 'invalid_request'],
      ['b/mock-model', 1, undefined],
    ]);
  });
});

describe('option validation', () => {
  const bad = <T>(value: unknown) => value as T;

  it.each<[string, DecideOptions, RegExp]>([
    ['timeoutMs 0', { timeoutMs: 0 }, /timeoutMs must be a positive number/],
    ['timeoutMs negative', { timeoutMs: -5 }, /timeoutMs must be a positive number/],
    ['timeoutMs NaN', { timeoutMs: Number.NaN }, /timeoutMs must be a positive number/],
    ['timeoutMs as a string', { timeoutMs: bad<number>('5000') }, /timeoutMs must be a positive number/],
    ['attemptTimeoutMs 0', { attemptTimeoutMs: 0 }, /attemptTimeoutMs must be a positive number/],
    ['retry.maxRetries negative', { retry: { maxRetries: -1 } }, /retry\.maxRetries/],
    ['retry.maxRetries fractional', { retry: { maxRetries: 1.5 } }, /retry\.maxRetries/],
    ['retry.initialDelayMs NaN', { retry: { initialDelayMs: Number.NaN } }, /retry\.initialDelayMs must be a non-negative number/],
    ['retry.maxDelayMs negative', { retry: { maxDelayMs: -1 } }, /retry\.maxDelayMs must be a non-negative number/],
    ['retry.maxRetryAfterMs NaN', { retry: { maxRetryAfterMs: Number.NaN } }, /retry\.maxRetryAfterMs must be a non-negative number/],
    ['retry.maxRetryAfterMs as a string', { retry: { maxRetryAfterMs: bad<number>('20000') } }, /retry\.maxRetryAfterMs/],
    ['retry.multiplier NaN', { retry: { multiplier: Number.NaN } }, /retry\.multiplier/],
    ['retry.jitter unknown', { retry: { jitter: bad<'full'>('random') } }, /retry\.jitter/],
    ['hedge.afterMs negative', { hedge: { afterMs: -1 } }, /hedge\.afterMs/],
    ['escalate.minConfidence above 1', { escalate: { minConfidence: 1.5 } }, /escalate\.minConfidence/],
  ])('rejects the per-call option %s as a configuration error before any request', async (_name, options, message) => {
    const a = createMockProvider();
    let failures = 0;
    const { client } = setup({ a }, { hooks: { onFailure: () => failures++ } });

    const error = await rejection(client.decide(ask, options));

    expect(error.code).toBe('configuration');
    expect(error.message).toMatch(message);
    expect(a.calls).toHaveLength(0);
    expect(failures).toBe(1);
  });

  it('accepts undefined fields (the client setting applies), Infinity budgets and zero retry delays', async () => {
    const a = createMockProvider({ failures: ['server'] });
    const { client, clock } = setup({ a }, { retry: { maxRetries: 0 } });

    const result = await client.decide(ask, {
      timeoutMs: Infinity,
      attemptTimeoutMs: undefined,
      retry: { maxRetries: 1, initialDelayMs: 0, maxDelayMs: 0, maxRetryAfterMs: 0 },
      hedge: undefined,
      escalate: undefined,
    });

    expect(result.provider).toBe('a');
    expect(a.calls).toHaveLength(2);
    expect(clock.sleeps).toEqual([0]);
  });

  it.each<[string, Partial<DecisionClientConfig>, RegExp]>([
    ['timeoutMs as a string', { timeoutMs: bad<number>('5000') }, /timeoutMs must be a positive number/],
    ['attemptTimeoutMs NaN', { attemptTimeoutMs: Number.NaN }, /attemptTimeoutMs must be a positive number/],
    ['retry.maxRetryAfterMs NaN', { retry: { maxRetryAfterMs: Number.NaN } }, /retry\.maxRetryAfterMs/],
    ['retry.initialDelayMs as a string', { retry: { initialDelayMs: bad<number>('250') } }, /retry\.initialDelayMs/],
  ])('the client config rejects %s at construction', (_name, extra, message) => {
    expect(() => createDecisionClient({ providers: { a: createMockProvider() }, ...extra })).toThrow(message);
  });
});

