/**
 * A response that lacks answers is retried on the same target by every
 * built-in adapter, exactly like the mock provider (whose completeness check
 * lives in the client). Tests written against `decisionkit/testing` must
 * predict production behaviour.
 */
import { describe, expect, it } from 'vitest';
import { DecisionError, createDecisionClient, q, type ProviderConfig } from '../../src/index.js';
import { createMockProvider } from '../../src/testing.js';
import { ManualClock } from '../helpers/clock.js';
import { fakeFetch, type Responder } from '../helpers/fetch.js';

const questions = { a: q.boolean('A?') };

async function attemptsFor(provider: ProviderConfig | ReturnType<typeof createMockProvider>, body: Responder) {
  const client = createDecisionClient({
    providers: { p: provider },
    retry: { maxRetries: 2, jitter: 'none' },
    fetch: fakeFetch(body),
    clock: new ManualClock(),
  });
  const error = await client.decide({ input: 'x', questions }).then(
    () => expect.unreachable('expected a failure'),
    (e: unknown) => e as DecisionError,
  );
  expect(error).toBeInstanceOf(DecisionError);
  return error.attempts.map((a) => [a.error?.code, a.error?.retryable]);
}

const retriedThreeTimes = [
  ['invalid_response', true],
  ['invalid_response', true],
  ['invalid_response', true],
];

describe('a response missing answers is retried by every adapter', () => {
  it.each<[string, ProviderConfig, unknown]>([
    ['system one, no answers object', { type: 'jev', apiKey: 'k' }, { model: 'm' }],
    ['system one, empty answers', { type: 'ollama', defaultModel: 'm' }, { model: 'm', answers: {} }],
    ['openai, no answers array', { type: 'openai', apiKey: 'k' }, { model: 'm' }],
    ['openai, too few answers', { type: 'openai', apiKey: 'k' }, { model: 'm', answers: [] }],
    ['gemini, empty answers', { type: 'gemini', apiKey: 'k' }, { answers: {} }],
  ])('%s', async (_name, config, json) => {
    expect(await attemptsFor(config, { json })).toEqual(retriedThreeTimes);
  });

  it('the mock behaves the same', async () => {
    const mock = createMockProvider({ respond: () => ({ answers: {}, raw: {} }) });
    expect(await attemptsFor(mock, { json: {} })).toEqual(retriedThreeTimes);
  });

  it('an answer of the wrong shape is not retried', async () => {
    expect(await attemptsFor({ type: 'jev', apiKey: 'k' }, { json: { model: 'm', answers: { a: 'yes' } } })).toEqual([
      ['invalid_response', false],
    ]);
  });
});
