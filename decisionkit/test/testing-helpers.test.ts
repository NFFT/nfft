/**
 * The contracts of `decisionkit/testing` that users' own tests rely on: the
 * mock's default answers, latency that honours aborts, verbatim responses,
 * and respondWith's handling of partial and raw answers.
 */
import { describe, expect, it } from 'vitest';
import { DecisionError, createDecisionClient, q } from '../src/index.js';
import type { PreparedRequest, ProviderCallContext } from '../src/providers/types.js';
import { prepareRequest } from '../src/questions.js';
import { MOCK_LIMITS, ManualClock, answer, createMockProvider, defaultAnswers, respondWith } from '../src/testing.js';

const questions = {
  yes: q.boolean('Yes?'),
  pick: q.choice('Pick', ['a', 'b', 'c']),
  level: q.score('Level', ['low', 'mid', 'high']),
  two: q.choice('Two', ['x', 'y']),
};
const prepared = (): PreparedRequest => prepareRequest('input', questions).request;
const ctx = (signal = new AbortController().signal): ProviderCallContext => ({
  model: 'm',
  signal,
  fetch: () => Promise.reject(new Error('no network')),
  attempt: 1,
  now: () => Date.now(),
});

describe('createMockProvider', () => {
  it('answers left out get the documented defaults: 0.8 for yes, the first option, the highest level', () => {
    expect(defaultAnswers(prepared())).toEqual({
      yes: answer.boolean(0.8),
      pick: answer.choice({ a: 0.8, b: 0.1, c: 0.1 }),
      level: answer.score([0.1, 0.1, 0.8]),
      two: answer.choice({ x: 0.8, y: 0.2 }),
    });
  });

  it('is named "mock" with model "mock-model" by default, accepts every input, and records calls', async () => {
    const mock = createMockProvider();
    expect(mock.name).toBe('mock');
    expect(mock.defaultModel).toBe('mock-model');
    expect(mock.limits('mock-model')).toEqual(MOCK_LIMITS);
    expect(MOCK_LIMITS.mediaUrls).toBe(true);
    const response = await mock.decide(prepared(), ctx());
    expect(response.model).toBe('m');
    expect(mock.calls).toEqual([{ request: prepared(), model: 'm', attempt: 1 }]);
  });

  it('simulated latency is real time and is cut short by an abort', async () => {
    const slow = createMockProvider({ latencyMs: 60_000 });
    const controller = new AbortController();
    const started = Date.now();
    const pending = slow.decide(prepared(), ctx(controller.signal));
    setTimeout(() => controller.abort(), 10);
    await expect(pending).rejects.toMatchObject({ name: 'AbortError' });
    expect(Date.now() - started).toBeLessThan(5_000);

    const aborted = new AbortController();
    aborted.abort();
    await expect(slow.decide(prepared(), ctx(aborted.signal))).rejects.toMatchObject({ name: 'AbortError' });

    const quick = createMockProvider({ latencyMs: 20 });
    const t0 = Date.now();
    await quick.decide(prepared(), ctx());
    expect(Date.now() - t0).toBeGreaterThanOrEqual(15);
  });

  it('returns a full ProviderResponse verbatim (e.g. to simulate a missing answer)', async () => {
    const response = { answers: { yes: answer.boolean(0.3) }, raw: { custom: true }, model: 'other' };
    const mock = createMockProvider({ respond: () => response });
    expect(await mock.decide(prepared(), ctx())).toBe(response);
    // Through a client, the missing answers are an invalid_response.
    const client = createDecisionClient({ providers: { mock }, retry: { maxRetries: 0 } });
    await expect(client.decide({ input: 'x', questions })).rejects.toMatchObject({
      lastError: { code: 'invalid_response' },
    });
  });

  it('queued failures are thrown one per call before respond is used', async () => {
    const mock = createMockProvider({ failures: ['rate_limited'] });
    mock.fail('server');
    await expect(mock.decide(prepared(), ctx())).rejects.toMatchObject({ code: 'rate_limited', provider: 'mock', model: 'm' });
    await expect(mock.decide(prepared(), ctx())).rejects.toMatchObject({ code: 'server' });
    await expect(mock.decide(prepared(), ctx())).resolves.toMatchObject({ model: 'm' });
  });
});

describe('respondWith', () => {
  it('skips undefined answers (defaults apply) and passes raw answer objects through', async () => {
    const respond = respondWith(questions, { yes: undefined, pick: answer.choice({ c: 1 }), level: [0.5, 0.3, 0.2] });
    const mock = createMockProvider({ respond });
    const { answers } = await mock.decide(prepared(), ctx());
    expect(answers).toMatchObject({
      yes: answer.boolean(0.8),
      pick: answer.choice({ c: 1 }),
      level: answer.score([0.5, 0.3, 0.2]),
    });
  });

  it('a raw answer for a multi question applies to every option', async () => {
    const multi = { topics: q.multi('Topics?', ['refund', 'delivery']) };
    const { request } = prepareRequest('x', multi);
    const answers = respondWith(multi, { topics: answer.boolean(0.9) })(request);
    expect(Object.values(answers)).toEqual([answer.boolean(0.9), answer.boolean(0.9)]);
  });

  it('each call gets its own copy, so a test mutating one answer map does not leak into the next', () => {
    const respond = respondWith(questions, { yes: 0.4 });
    const first = respond(prepared());
    first['yes'] = answer.boolean(0.99);
    expect(respond(prepared())['yes']).toEqual(answer.boolean(0.4));
  });

  it('rejects a misspelled option, and undefined limits keep the defaults', () => {
    expect(() => createMockProvider({ failure: ['server'] } as never)).toThrow(/createMockProvider\(\): unknown option "failure" \(did you mean "failures"\?\)/);
    expect(createMockProvider({ limits: { maxQuestions: undefined } }).limits('m').maxQuestions).toBe(MOCK_LIMITS.maxQuestions);
  });
});

describe('ManualClock from decisionkit/testing (README "Testing your code")', () => {
  it('the README example: fallback after three failures, with the backoffs on virtual time', async () => {
    const primary = createMockProvider({ failures: ['overloaded', 'overloaded', 'overloaded'] });
    const backup = createMockProvider({ respond: () => ({ spam: answer.boolean(0.97) }) });
    const clock = new ManualClock();
    const client = createDecisionClient({ providers: { primary, backup }, route: ['primary', 'backup'], clock });
    const realStart = Date.now();
    const result = await client.decide({ input: 'WIN A PRIZE', questions: { spam: q.boolean('Spam?') } });
    expect(result.provider).toBe('backup');
    expect(result.answers.spam.probability).toBe(0.97);
    expect(primary.calls).toHaveLength(3);
    expect(clock.sleeps).toHaveLength(2);
    expect(clock.now()).toBeGreaterThanOrEqual(1_000_000 + clock.sleeps[0]! + clock.sleeps[1]!);
    expect(Date.now() - realStart).toBeLessThan(100);
  });

  it('mock latency runs on the client clock, so an attempt timeout is deterministic', async () => {
    const clock = new ManualClock(false);
    const slow = createMockProvider({ latencyMs: 5_000 });
    const client = createDecisionClient({ providers: { slow }, clock, attemptTimeoutMs: 1_000, retry: { maxRetries: 0 } });
    const pending = client.decide({ input: 'x', questions: { a: q.boolean('?') } }).then(
      () => expect.unreachable('expected a timeout'),
      (e: DecisionError) => e,
    );
    await clock.advance(999);
    expect(slow.calls).toHaveLength(1);
    await clock.advance(1);
    const error = await pending;
    expect(error.attempts.map((a) => a.error?.code)).toEqual(['timeout']);
  });

  it('a timer for Infinity never fires', async () => {
    const clock = new ManualClock(false);
    let fired = false;
    clock.setTimer(() => (fired = true), Infinity);
    await clock.advance(Number.MAX_SAFE_INTEGER);
    expect(fired).toBe(false);
    expect(clock.pendingTimers).toBe(0);
  });

  it('a multi question left out of respond selects every option', async () => {
    const client = createDecisionClient({ providers: { m: createMockProvider() } });
    const { answers } = await client.decide({ input: 'x', questions: { t: q.multi('Topics?', ['a', 'b']) } });
    expect(answers.t.selected).toEqual(['a', 'b']);
  });
});

describe('onSuccess carries what metrics need', () => {
  it('usage of the answer returned, and whether the call escalated or hedged', async () => {
    const events: unknown[] = [];
    const unsure = createMockProvider({
      respond: () => ({ answers: { a: answer.boolean(0.55) }, raw: {}, usage: { inputTokens: 10, outputTokens: 1 } }),
    });
    const sure = createMockProvider({
      respond: () => ({ answers: { a: answer.boolean(0.99) }, raw: {}, usage: { inputTokens: 12, totalTokens: 13 } }),
    });
    const client = createDecisionClient({
      providers: { unsure, sure },
      route: ['unsure', 'sure'],
      escalate: { minConfidence: 0.9 },
      hooks: { onSuccess: (e) => events.push({ target: e.target.label, usage: e.usage, escalated: e.escalated, hedged: e.hedged }) },
    });
    await client.decide({ input: 'x', questions: { a: q.boolean('?') } });
    expect(events).toEqual([{ target: 'sure/mock-model', usage: { inputTokens: 12, totalTokens: 13 }, escalated: true, hedged: false }]);
  });
});

describe('createMockProvider option checks', () => {
  it.each([
    [{ failures: 'timeout' }, /createMockProvider\(\): failures must be a list, e\.g\. \['timeout'\], got "timeout"/],
    [{ failures: ['timeot'] }, /createMockProvider\(\): failures: "timeot" is not an error code or DecisionError \(did you mean "timeout"\?\)/],
    [{ latencyMs: '20' }, /latencyMs must be a non-negative number of milliseconds, got "20"/],
    [{ latencyMs: -5 }, /latencyMs must be a non-negative number/],
    [{ respond: { spam: 0.9 } }, /respond must be a function .* use respondWith\(questions, \{ … \}\)/],
    [{ limits: { maxQuestions: '3' } }, /createMockProvider\(\): limits\.maxQuestions must be a non-negative integer/],
    [{ defaultModel: 5 }, /createMockProvider\(\): defaultModel must be a string, got 5/],
  ])('%j is a configuration error', (options, message) => {
    expect(() => createMockProvider(options as never)).toThrow(message);
  });

  it('mock.fail() checks codes too, and accepts DecisionErrors', () => {
    const mock = createMockProvider();
    expect(() => mock.fail('rate_limit' as never)).toThrow(/mock\.fail\(\): "rate_limit" is not an error code or DecisionError \(did you mean "rate_limited"\?\)/);
    expect(() => mock.fail('overloaded', new DecisionError({ code: 'server', message: 'x' }))).not.toThrow();
  });
});

describe('respondWith value checks', () => {
  const questions = {
    d: q.boolean('?'),
    t: q.choice('?', ['a', 'b']),
    u: q.score('?', ['lo', 'hi']),
    m: q.multi('?', ['x', 'y']),
  };
  // Each would otherwise fail later, inside the client, as a provider's invalid_response.
  it.each([
    [{ d: 1.5 }, 'respondWith: "d" must be P(true) within [0, 1], got 1.5'],
    [{ d: '0.9' }, 'respondWith: "d" must be P(true) within [0, 1], got "0.9"'],
    [{ t: 'a' }, 'respondWith: "t" takes probabilities per option, e.g. { "a": 0.9 }; got "a"'],
    [{ t: { a: 'x' } }, 'respondWith: "t.a" must be a probability within [0, 1], got "x"'],
    [{ u: 'hi' }, 'respondWith: "u" takes one probability per level, e.g. [0.1, 0.8]; got "hi"'],
    [{ u: [0.5, 2] }, 'respondWith: "u[1]" must be a probability within [0, 1], got 2'],
    [{ m: ['x'] }, 'respondWith: "m" takes probabilities per option, e.g. { "x": 0.9 }; got an array'],
    [{ m: { x: 2 } }, 'respondWith: "m.x" must be a probability within [0, 1], got 2'],
  ])('%j throws at once', (answers, message) => {
    expect(() => respondWith(questions, answers as never)).toThrow(message);
  });

  it('an option given as undefined is left out', () => {
    const out = respondWith(questions, { t: { a: 0.9, b: undefined }, m: { x: undefined, y: 0.7 } })({
      questions: [['t'], ['m[0]'], ['m[1]']],
    } as never);
    expect(out['t']).toEqual({ type: 'choice', probabilities: { a: 0.9 } });
    expect(out['m[0]']).toEqual({ type: 'boolean', probability: 0 });
    expect(out['m[1]']).toEqual({ type: 'boolean', probability: 0.7 });
  });
});
