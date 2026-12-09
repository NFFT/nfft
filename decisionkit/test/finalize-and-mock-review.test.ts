// Found in review: malformed answers from a custom provider were reported as
// `network` errors (a TypeError inside answer normalization) and counted
// against the circuit; a very long choice list overflowed the stack; and the
// mock helpers misread questions named "answers"/"raw", options named like
// Object.prototype members, and literal ids that look like multi sub-ids.
import { describe, expect, it } from 'vitest';
import { AllTargetsFailedError, createDecisionClient, q } from '../src/index.js';
import { finalizeAnswers } from '../src/finalize.js';
import { prepareRequest } from '../src/questions.js';
import type { ProviderAnswer } from '../src/providers/types.js';
import { answer, createMockProvider, respondWith } from '../src/testing.js';

const ctx = () => ({ provider: 'p', model: 'm', allowRefusals: false, warnings: [] as string[] });
const failure = async (respond: () => Record<string, unknown>, questions: Parameters<typeof prepareRequest>[1]) => {
  const mock = createMockProvider({ respond: respond as () => Record<string, ProviderAnswer> });
  const client = createDecisionClient({ providers: { mock }, retry: { maxRetries: 0 } });
  const error = (await client.decide({ input: 'x', questions: questions as never }).catch((e: unknown) => e)) as AllTargetsFailedError;
  return { error: error.attempts[0]!.error!, status: client.status() };
};

describe('malformed answers are invalid_response, never network', () => {
  it('a choice answer without probabilities', async () => {
    const { error, status } = await failure(() => ({ c: { type: 'choice', choice: 'a' } }), { c: q.choice('?', ['a', 'b']) });
    expect(error.code).toBe('invalid_response');
    expect(error.message).toBe('mock: question "c": choice answer has no probabilities object');
    // invalid_response counts against the circuit (as before), but as what it is.
    expect(status.targets[0]!.circuit.consecutiveFailures).toBe(1);
  });

  it('a score answer without a probabilities array', async () => {
    const { error } = await failure(() => ({ s: { type: 'score', probabilities: { 0: 1 } } }), { s: q.score('?', ['lo', 'hi']) });
    expect([error.code, error.message]).toEqual(['invalid_response', 'mock: question "s": score answer has no probabilities array']);
  });

  it('any other shape the checks did not foresee', () => {
    const { plan } = prepareRequest('x', { b: q.boolean('?') });
    const hostile = { get b(): ProviderAnswer { throw new TypeError('boom'); } };
    expect(() => finalizeAnswers(plan, hostile, ctx())).toThrow(expect.objectContaining({ code: 'invalid_response', message: 'p: malformed answers (boom)' }));
  });
});

it('a typed array of score probabilities (a softmax output) is accepted', () => {
  const { plan } = prepareRequest('x', { s: q.score('?', ['lo', 'hi']) });
  const raw = { s: { type: 'score', probabilities: new Float32Array([0.25, 0.75]) as unknown as number[] } } as const;
  const { answers } = finalizeAnswers(plan, raw, ctx());
  expect(answers['s']).toMatchObject({ type: 'score', level: 1, probabilities: [0.25, 0.75] });
});

it('a very long choice list (limits raised) does not overflow the stack', () => {
  const options = Array.from({ length: 200_000 }, (_, i) => `o${i}`);
  const { plan } = prepareRequest('x', { c: q.choice('?', options) });
  const { answers } = finalizeAnswers(plan, { c: { type: 'choice', probabilities: { o1: 0.9, o0: 0.1 } } }, ctx());
  expect(answers['c']).toMatchObject({ type: 'choice', choice: 'o1' });
});

describe('mock helpers', () => {
  it('questions named "answers" and "raw" are answers, not a full ProviderResponse', async () => {
    const questions = { answers: q.boolean('A?'), raw: q.boolean('B?') };
    const mock = createMockProvider({ respond: respondWith(questions, { answers: 0.9, raw: 0.1 }) });
    const { answers } = await createDecisionClient({ providers: { mock } }).decide({ input: 'x', questions });
    expect([answers.answers.probability, answers.raw.probability]).toEqual([0.9, 0.1]);
  });

  it('a full ProviderResponse is still passed through verbatim', async () => {
    const mock = createMockProvider({ respond: () => ({ answers: { a: answer.boolean(0.7) }, raw: { custom: true } }) as never });
    const result = await createDecisionClient({ providers: { mock } }).decide({ input: 'x', questions: { a: q.boolean('?') } });
    expect([result.answers.a.probability, result.raw]).toEqual([0.7, [{ custom: true }]]);
  });

  it('a malformed full response (a single answer as `answers`) is still passed through', async () => {
    const mock = createMockProvider({ respond: () => ({ answers: answer.boolean(0.9), raw: { oops: true } }) as never });
    const client = createDecisionClient({ providers: { mock }, retry: { maxRetries: 0 } });
    const error = await client.decide({ input: 'x', questions: { spam: q.boolean('Spam?') } }).catch((e: unknown) => e);
    expect(error).toBeInstanceOf(AllTargetsFailedError);
  });

  it('respondWith: a multi option named like an Object.prototype member defaults to 0', async () => {
    const questions = { tags: q.multi('Tags?', ['toString', 'billing']) };
    // `as never`: TS sees Object's inherited toString in the literal.
    const mock = createMockProvider({ respond: respondWith(questions, { tags: { billing: 0.9 } as never }) });
    const { answers } = await createDecisionClient({ providers: { mock } }).decide({ input: 'x', questions });
    expect(answers.tags).toEqual({ type: 'multi', selected: ['billing'], probabilities: { toString: 0, billing: 0.9 } });
  });

  it('a literal id that looks like a multi sub-id is not flagged once it is answered', async () => {
    const mock = createMockProvider({ respond: () => ({ a: answer.boolean(0.9), 'a[1]': answer.boolean(0.2) }) });
    const { answers } = await createDecisionClient({ providers: { mock } }).decide({ input: 'x', questions: { 'a[1]': q.boolean('?') } });
    expect(answers['a[1]'].probability).toBe(0.2);
  });

  it('a multi answered under its own id is still flagged', async () => {
    const questions = { tags: q.multi('Tags?', ['x', 'y']) };
    const mock = createMockProvider({ respond: () => ({ tags: answer.boolean(0.9) }) });
    const client = createDecisionClient({ providers: { mock } });
    const uncaught: unknown[] = [];
    const onError = (e: unknown) => uncaught.push(e);
    process.on('uncaughtException', onError);
    try {
      const error = (await client.decide({ input: 'x', questions }).catch((e: unknown) => e)) as AllTargetsFailedError;
      expect(error.attempts[0]!.error!.message).toMatch(/"tags" is a multi question/);
      await new Promise((r) => setTimeout(r, 0));
    } finally {
      process.off('uncaughtException', onError);
    }
  });
});
