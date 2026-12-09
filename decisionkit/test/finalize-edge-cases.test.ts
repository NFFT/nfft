/**
 * Answer normalization edge cases: range boundaries, error messages that name
 * the offending answer, optional fields and argmax tie-breaking.
 */
import { describe, expect, it } from 'vitest';
import { DecisionError, q, type QuestionSet } from '../src/index.js';
import { finalizeAnswers } from '../src/finalize.js';
import type { ProviderAnswer } from '../src/providers/types.js';
import { prepareRequest } from '../src/questions.js';
import { answer } from '../src/testing.js';

function run(questions: QuestionSet, raw: Record<string, ProviderAnswer>, allowRefusals = false) {
  const { plan } = prepareRequest('input', questions);
  const warnings: string[] = [];
  const out = finalizeAnswers(plan, raw, { provider: 'p', model: 'm', allowRefusals, warnings });
  return { ...out, warnings };
}

function failure(fn: () => unknown): DecisionError {
  try {
    fn();
  } catch (error) {
    if (error instanceof DecisionError) return error;
    throw error;
  }
  throw new Error('expected a DecisionError');
}

describe('probability validation', () => {
  it('rejects negative probabilities beyond rounding drift and clamps the drift to 0', () => {
    expect(failure(() => run({ a: q.boolean('?') }, { a: answer.boolean(-0.1) })).message).toBe(
      'p: a: expected a probability in [0, 1], got -0.1',
    );
    expect(run({ a: q.boolean('?') }, { a: answer.boolean(-1e-9) }).answers.a).toMatchObject({ probability: 0, value: false, confidence: 1 });
  });

  it('names the offending option or level in the error', () => {
    const choice = { team: q.choice('?', ['billing', 'tech']) };
    expect(failure(() => run(choice, { team: answer.choice({ billing: 0.2, tech: 1.5 }) })).message).toBe(
      'p: team.tech: expected a probability in [0, 1], got 1.5',
    );
    const score = { urgency: q.score('?', ['low', 'mid', 'high']) };
    expect(failure(() => run(score, { urgency: answer.score([0.5, -2, 0.5]) })).message).toBe(
      'p: urgency[1]: expected a probability in [0, 1], got -2',
    );
    const multi = { topics: q.multi('?', ['pricing', 'bug']) };
    expect(failure(() => run(multi, { 'topics[0]': answer.boolean(0.3), 'topics[1]': answer.boolean(2) })).message).toBe(
      'p: topics.bug: expected a probability in [0, 1], got 2',
    );
  });
});

describe('providerConfidence', () => {
  it('is omitted when the provider reports none or a non-finite value', () => {
    expect(run({ a: q.boolean('?') }, { a: answer.boolean(0.7) }).answers.a).toStrictEqual({
      type: 'boolean',
      probability: 0.7,
      value: true,
      confidence: 0.7,
    });
    const nan: ProviderAnswer = { type: 'boolean', probability: 0.7, providerConfidence: Number.NaN };
    expect(run({ a: q.boolean('?') }, { a: nan }).answers.a).not.toHaveProperty('providerConfidence');
  });

  it('is kept for choice and score answers', () => {
    const choice: ProviderAnswer = { type: 'choice', probabilities: { x: 0.9, y: 0.1 }, providerConfidence: 0.3 };
    expect(run({ c: q.choice('?', ['x', 'y']) }, { c: choice }).answers.c).toMatchObject({ providerConfidence: 0.3 });
    const score: ProviderAnswer = { type: 'score', probabilities: [0.9, 0.1], providerConfidence: 0.4 };
    expect(run({ s: q.score('?', ['lo', 'hi']) }, { s: score }).answers.s).toMatchObject({ providerConfidence: 0.4 });
  });
});

describe('choice', () => {
  const question = { c: q.choice('?', ['a', 'b', 'c']) };

  it('takes the argmax even when the provider names a different winner', () => {
    const raw: ProviderAnswer = { type: 'choice', probabilities: { a: 0.3, b: 0.7 }, choice: 'a' };
    expect(run(question, { c: raw }).answers.c).toMatchObject({ choice: 'b', confidence: 0.7 });
  });

  it('ignores a tie-break hint that is not one of the options', () => {
    const raw: ProviderAnswer = { type: 'choice', probabilities: { a: 0.5, b: 0.5 }, choice: 'zzz' };
    expect(run(question, { c: raw }).answers.c).toMatchObject({ choice: 'a' });
  });

  it('warns only about unknown options, listing all of them', () => {
    expect(run(question, { c: answer.choice({ a: 1 }) }).warnings).toEqual([]);
    expect(run(question, { c: answer.choice({ a: 0.8, x: 0.1, y: 0.1 }) }).warnings).toEqual(['question "c": ignored unknown options "x", "y"']);
  });

  it('rejects an answer whose most likely option was not asked, instead of promoting a runner-up', () => {
    const error = failure(() => run(question, { c: { type: 'choice', choice: 'x', probabilities: { a: 0.1, b: 0.1, x: 0.8 } } }));
    expect(error).toMatchObject({ code: 'invalid_response', retryable: false });
    expect(error.message).toMatch(/most likely answer "x" is not one of the options/);
    // A tie with a requested option is not outranking it.
    expect(run(question, { c: answer.choice({ a: 0.5, x: 0.5 }) }).answers.c).toMatchObject({ choice: 'a' });
  });
});

describe('score', () => {
  const question = { s: q.score('?', ['low', 'mid', 'high']) };
  const scored = (probabilities: number[], score: number): ProviderAnswer => ({ type: 'score', probabilities, score });

  it('normalizes the expected score by the total when the distribution does not sum to 1', () => {
    const s = run(question, { s: answer.score([0.2, 0.2, 0]) }).answers.s as { score: number; level: number };
    expect(s.score).toBeCloseTo(0.5);
    expect(s.level).toBe(0);
  });

  it('accepts provider scores at both ends of the scale', () => {
    expect(run(question, { s: scored([1, 0, 0], 0) }).answers.s).toMatchObject({ score: 0, level: 0 });
    expect(run(question, { s: scored([0, 0, 1], 2) }).answers.s).toMatchObject({ score: 2, level: 2 });
  });

  it('clamps rounding drift on a provider score but rejects real out-of-range scores', () => {
    expect(run(question, { s: scored([0, 0, 1], 2 + 1e-9) }).answers.s).toMatchObject({ score: 2 });
    expect(run(question, { s: scored([1, 0, 0], -1e-9) }).answers.s).toMatchObject({ score: 0 });
    expect(failure(() => run(question, { s: scored([1, 0, 0], -0.5) })).message).toBe('p: question "s": score -0.5 outside 0..2');
  });

  it('computes the expected score when the provider reports a non-finite one', () => {
    const s = run(question, { s: scored([0, 0.5, 0.5], Number.NaN) }).answers.s as { score: number };
    expect(s.score).toBeCloseTo(1.5);
  });
});

describe('refusals', () => {
  it('names the question, and the reason only when there is one', () => {
    expect(failure(() => run({ a: q.boolean('?') }, { a: answer.refusal() })).message).toBe('p refused to answer question "a"');
    expect(failure(() => run({ a: q.boolean('?') }, { a: answer.refusal('policy') })).message).toBe('p refused to answer question "a": policy');
  });

  it('a multi option refused without a reason yields a refusal without a reason', () => {
    const raw = { 'm[0]': answer.boolean(0.9), 'm[1]': answer.refusal() };
    const { answers, refusals } = run({ m: q.multi('?', ['x', 'y']) }, raw, true);
    expect(answers.m).toStrictEqual({ type: 'refusal' });
    expect(refusals).toEqual(['m']);
    expect(failure(() => run({ m: q.multi('?', ['x', 'y']) }, raw)).message).toBe('p refused to answer question "m"');
  });
});

describe('an answer of the wrong type for its question', () => {
  // Built-in adapters decode by question type; a custom provider or a raw
  // mock response can still send a mismatched answer.
  it.each([
    ['a choice answer to a boolean question', { a: q.boolean('?') }, { a: answer.choice({ yes: 1 }) }],
    ['a choice answer to a score question', { a: q.score('?', ['lo', 'hi']) }, { a: answer.choice({ lo: 1 }) }],
    ['a score answer to a choice question', { a: q.choice('?', ['x', 'y']) }, { a: answer.score([1, 0]) }],
    ['a boolean answer to a choice question', { a: q.choice('?', ['x', 'y']) }, { a: answer.boolean(0.9) }],
  ] as const)('rejects %s as a non-retryable invalid_response', (_name, questions, raw) => {
    const error = failure(() => run(questions, raw as Record<string, ProviderAnswer>));
    expect(error).toMatchObject({ code: 'invalid_response', retryable: false });
    expect(error.message).toContain('question "a"');
  });
});
