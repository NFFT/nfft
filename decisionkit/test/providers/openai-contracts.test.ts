/**
 * OpenAI Decisions contracts not pinned elsewhere: the limits each `compat`
 * advertises to the router, index-vs-name answer matching when the answer
 * count is off, and score entries for rubrics that repeat a label
 * (docs/protocols/openai.md).
 */
import { describe, expect, it } from 'vitest';
import { DecisionError } from '../../src/core/errors.js';
import { createOpenAIProvider } from '../../src/providers/openai.js';
import type { PreparedRequest, ProviderCallContext } from '../../src/providers/types.js';
import { fakeFetch } from '../helpers/fetch.js';
import type { Responder } from '../helpers/fetch.js';

const MODEL = 'gpt-6-luna';
const ctx = (fetch: ProviderCallContext['fetch']): ProviderCallContext => ({
  model: MODEL,
  signal: new AbortController().signal,
  fetch,
  attempt: 1,
  now: () => 0,
});

async function rejection(promise: Promise<unknown>): Promise<DecisionError> {
  const error = await promise.then(
    () => undefined,
    (e: unknown) => e,
  );
  expect(error).toBeInstanceOf(DecisionError);
  return error as DecisionError;
}

const decide = (responder: Responder, request: PreparedRequest) =>
  createOpenAIProvider('oa', { apiKey: 'sk' }).decide(request, ctx(fakeFetch(responder)));

describe('openai contracts: advertised limits', () => {
  it('hosted OpenAI: 400 questions, choice 2–255, score 2–10, text/json/image with image URLs', () => {
    expect(createOpenAIProvider('oa').limits(MODEL)).toStrictEqual({
      maxQuestions: 400,
      minChoiceOptions: 2,
      maxChoiceOptions: 255,
      minScoreLevels: 2,
      maxScoreLevels: 10,
      modalities: ['text', 'json', 'image'],
      mediaUrls: true,
    });
  });

  it("compat 'vllm': 64 text/json questions and no media URLs (the router must skip image URLs)", () => {
    expect(createOpenAIProvider('v', { compat: 'vllm', baseUrl: 'http://localhost:8000/v1' }).limits(MODEL)).toStrictEqual({
      maxQuestions: 64,
      minChoiceOptions: 2,
      maxChoiceOptions: 255,
      minScoreLevels: 2,
      maxScoreLevels: 10,
      modalities: ['text', 'json'],
      mediaUrls: false,
    });
  });
});

describe('openai contracts: answer matching', () => {
  const twoQuestions: PreparedRequest = {
    input: [{ type: 'text', text: 'x' }],
    questions: [
      ['a', { type: 'boolean', instructions: 'a' }],
      ['b', { type: 'boolean', instructions: 'b' }],
    ],
  };

  it('more unnamed answers than questions are not paired by position: the order cannot be trusted', async () => {
    const unnamed = (probability: number) => ({ type: 'predicate', name: null, probability });
    const error = await rejection(decide({ json: { answers: [unnamed(0.1), unnamed(0.2), unnamed(0.3)] } }, twoQuestions));
    expect(error).toMatchObject({ code: 'invalid_response', retryable: false });
    expect(error.message).toBe('oa: no answer for question "a" (3 answers could not be paired with the questions)');
  });
});

describe('openai contracts: score decoding', () => {
  it('a value consistent with its label wins when the rubric repeats that label', async () => {
    const repeated: PreparedRequest = {
      input: [{ type: 'text', text: 'x' }],
      questions: [
        [
          'sev',
          {
            type: 'score',
            instructions: 'Severity?',
            levels: [
              { label: 'minor', description: 'cosmetic' },
              { label: 'minor', description: 'workaround exists' },
              { label: 'major' },
            ],
          },
        ],
      ],
    };
    const res = await decide(
      {
        json: {
          answers: [
            {
              type: 'score',
              name: 'sev',
              probabilities: [
                { value: 1, label: 'minor', probability: 0.7 },
                { value: 0, label: 'minor', probability: 0.1 },
                { value: 2, label: 'major', probability: 0.2 },
              ],
            },
          ],
        },
      },
      repeated,
    );
    expect(res.answers['sev']).toStrictEqual({ type: 'score', probabilities: [0.1, 0.7, 0.2] });
  });
});
