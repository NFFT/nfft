/**
 * Answer normalization: the provider-neutral rules every adapter's raw output
 * goes through. Pinned directly so a provider quirk cannot hide a regression.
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

describe('boolean', () => {
  it.each([
    [0.5, true, 0.5],
    [0.2, false, 0.8],
    [1, true, 1],
  ])('p=%d → value %s with confidence %d', (p, value, confidence) => {
    expect(run({ a: q.boolean('?') }, { a: answer.boolean(p) }).answers.a).toEqual({ type: 'boolean', probability: p, value, confidence });
  });

  it('clamps rounding drift but rejects real out-of-range probabilities', () => {
    expect(run({ a: q.boolean('?') }, { a: answer.boolean(1 + 1e-9) }).answers.a).toMatchObject({ probability: 1 });
    expect(failure(() => run({ a: q.boolean('?') }, { a: answer.boolean(1.01) }))).toMatchObject({ code: 'invalid_response', retryable: false });
    expect(failure(() => run({ a: q.boolean('?') }, { a: answer.boolean(Number.NaN) })).code).toBe('invalid_response');
  });

  it('keeps the provider-reported confidence separately', () => {
    const raw: ProviderAnswer = { type: 'boolean', probability: 0.7, providerConfidence: 0.42 };
    expect(run({ a: q.boolean('?') }, { a: raw }).answers.a).toMatchObject({ confidence: 0.7, providerConfidence: 0.42 });
  });
});

describe('choice', () => {
  const question = { c: q.choice('?', ['a', 'b', 'c']) };

  it('fills unreported options with 0 and takes the argmax', () => {
    const { answers } = run(question, { c: answer.choice({ b: 0.6, c: 0.3 }) });
    expect(answers.c).toEqual({ type: 'choice', choice: 'b', confidence: 0.6, probabilities: { a: 0, b: 0.6, c: 0.3 } });
  });

  it('breaks ties in favour of the provider-reported choice, else the first option', () => {
    expect(run(question, { c: { type: 'choice', probabilities: { a: 0.4, c: 0.4 }, choice: 'c' } }).answers.c).toMatchObject({ choice: 'c' });
    expect(run(question, { c: answer.choice({ a: 0.4, c: 0.4 }) }).answers.c).toMatchObject({ choice: 'a' });
  });

  it('ignores options that were not asked, with a warning', () => {
    const { answers, warnings } = run(question, { c: answer.choice({ a: 0.9, zzz: 0.1 }) });
    expect(answers.c).toMatchObject({ choice: 'a', probabilities: { a: 0.9, b: 0, c: 0 } });
    expect(warnings).toEqual(['question "c": ignored unknown options "zzz"']);
  });

  it('accepts a bare winner as a point mass (with a warning) but not an unknown winner', () => {
    const point = run(question, { c: { type: 'choice', probabilities: {}, choice: 'b' } });
    expect(point.answers.c).toMatchObject({ choice: 'b', confidence: 1, probabilities: { a: 0, b: 1, c: 0 } });
    expect(point.warnings[0]).toContain('point mass');
    expect(failure(() => run(question, { c: { type: 'choice', probabilities: {}, choice: 'nope' } })).message).toContain('no probabilities');
  });

  it('rejects an all-zero distribution', () => {
    expect(failure(() => run(question, { c: answer.choice({ a: 0, b: 0 }) })).message).toContain('empty');
  });
});

describe('score', () => {
  const question = { s: q.score('?', ['low', 'mid', 'high']) };

  it('computes the expected 0-based score; level and confidence come from the argmax', () => {
    const { answers } = run(question, { s: answer.score([0.1, 0.3, 0.6]) });
    expect(answers.s).toMatchObject({ type: 'score', level: 2, label: 'high', confidence: 0.6, probabilities: [0.1, 0.3, 0.6] });
    expect((answers.s as { score: number }).score).toBeCloseTo(1.5);
  });

  it('keeps a provider score in range and rejects one outside it', () => {
    expect(run(question, { s: { type: 'score', probabilities: [0, 1, 0], score: 1.2 } }).answers.s).toMatchObject({ score: 1.2, level: 1 });
    expect(failure(() => run(question, { s: { type: 'score', probabilities: [0, 1, 0], score: 3 } })).message).toContain('outside 0..2');
  });

  it('pads missing trailing levels with 0 but rejects extra levels and empty distributions', () => {
    expect(run(question, { s: answer.score([0.2, 0.8]) }).answers.s).toMatchObject({ probabilities: [0.2, 0.8, 0], level: 1 });
    expect(failure(() => run(question, { s: answer.score([0.2, 0.2, 0.2, 0.4]) })).message).toContain('4 level probabilities for 3 levels');
    expect(failure(() => run(question, { s: answer.score([0, 0, 0]) })).message).toContain('empty');
  });
});

describe('multi', () => {
  const question = { m: q.multi('?', ['x', 'y', 'z'], { threshold: 0.4 }) };
  const sub = (p: number[]) => Object.fromEntries(p.map((v, i) => [`m[${i}]`, answer.boolean(v)]));

  it('selects options at or above the threshold, most likely first', () => {
    expect(run(question, sub([0.4, 0.9, 0.1])).answers.m).toEqual({
      type: 'multi',
      selected: ['y', 'x'],
      probabilities: { x: 0.4, y: 0.9, z: 0.1 },
    });
  });

  it('turns a refusal of any option into a refusal of the whole question', () => {
    const raw = { ...sub([0.4, 0.9, 0.1]), 'm[1]': answer.refusal('nope') };
    expect(run(question, raw, true)).toMatchObject({ answers: { m: { type: 'refusal', reason: 'nope' } }, refusals: ['m'] });
    expect(failure(() => run(question, raw)).code).toBe('content_blocked');
  });

  it('rejects a missing or mistyped option answer', () => {
    const { 'm[2]': _omitted, ...missing } = sub([0.4, 0.9, 0.1]);
    expect(failure(() => run(question, missing)).message).toContain('option "z"');
    expect(failure(() => run(question, { ...sub([0.4, 0.9, 0.1]), 'm[0]': answer.score([1, 0]) })).message).toContain('expected a boolean');
  });
});

describe('refusals and shape mismatches', () => {
  it('a refusal fails the request as content_blocked unless refusals are allowed', () => {
    const error = failure(() => run({ a: q.boolean('?') }, { a: answer.refusal('policy') }));
    expect(error).toMatchObject({ code: 'content_blocked', provider: 'p', model: 'm' });
    expect(error.message).toContain('policy');
    expect(run({ a: q.boolean('?') }, { a: answer.refusal() }, true).answers.a).toEqual({ type: 'refusal' });
  });

  it('rejects an answer of the wrong type, or a missing answer', () => {
    expect(failure(() => run({ a: q.boolean('?') }, { a: answer.choice({ x: 1 }) })).message).toContain('expected a boolean answer, got choice');
    expect(failure(() => run({ a: q.boolean('?'), b: q.boolean('?') }, { a: answer.boolean(1) })).message).toContain('missing answer for question "b"');
  });
});
