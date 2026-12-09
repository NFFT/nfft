/**
 * The contracts of `decisionkit/testing` that users' own tests rely on: the
 * mock's default answers, latency that honours aborts, verbatim responses,
 * and respondWith's handling of partial and raw answers.
 */
import { describe, expect, it } from 'vitest';
import { createDecisionClient, q } from '../src/index.js';
import type { PreparedRequest, ProviderCallContext } from '../src/providers/types.js';
import { prepareRequest } from '../src/questions.js';
import { MOCK_LIMITS, answer, createMockProvider, defaultAnswers, respondWith } from '../src/testing.js';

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
