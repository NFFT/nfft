/**
 * OpenAI Decisions wire contract: exact headers, input encoding edge cases,
 * answer matching/decoding and error advice (docs/protocols/openai.md).
 */
import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import { DecisionError } from '../../src/core/errors.js';
import { createOpenAIProvider } from '../../src/providers/openai.js';
import type { OpenAIProviderOptions } from '../../src/providers/openai.js';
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

const predicateRequest: PreparedRequest = {
  input: [{ type: 'text', text: 'x' }],
  questions: [['damaged', { type: 'boolean', instructions: 'Damaged?' }]],
};
const okPredicate = { model: MODEL, answers: [{ type: 'predicate', name: 'damaged', probability: 0.9 }] };

async function rejection(promise: Promise<unknown>): Promise<DecisionError> {
  const error = await promise.then(
    () => undefined,
    (e: unknown) => e,
  );
  expect(error).toBeInstanceOf(DecisionError);
  return error as DecisionError;
}

let savedKey: string | undefined;
beforeEach(() => {
  savedKey = process.env['OPENAI_API_KEY'];
  delete process.env['OPENAI_API_KEY'];
});
afterEach(() => {
  if (savedKey === undefined) delete process.env['OPENAI_API_KEY'];
  else process.env['OPENAI_API_KEY'] = savedKey;
});

const provider = (options: OpenAIProviderOptions = {}) => createOpenAIProvider('oa', { apiKey: 'sk', ...options });
const decide = (responder: Responder, request: PreparedRequest = predicateRequest, options?: OpenAIProviderOptions) =>
  provider(options).decide(request, ctx(fakeFetch(responder)));

describe('openai wire: headers', () => {
  it.each([
    ['organization only', { organization: 'org_1' }, { 'openai-organization': 'org_1' }],
    ['project only', { project: 'proj_1' }, { 'openai-project': 'proj_1' }],
    ['neither', {}, {}],
  ] as const)('sends exactly the configured OpenAI-Organization / OpenAI-Project headers (%s)', async (_n, options, extra) => {
    const fetch = fakeFetch({ json: okPredicate });
    await provider(options).decide(predicateRequest, ctx(fetch));
    expect(fetch.calls[0]!.headers).toStrictEqual({
      accept: 'application/json',
      'content-type': 'application/json',
      authorization: 'Bearer sk',
      ...extra,
    });
  });

  it('a missing key error names the provider instance and model', async () => {
    const error = await rejection(createOpenAIProvider('primary').decide(predicateRequest, ctx(fakeFetch({ json: okPredicate }))));
    expect(error).toMatchObject({ code: 'authentication', provider: 'primary', model: MODEL });
  });
});

describe('openai wire: input encoding', () => {
  const sent = async (input: PreparedRequest['input']) => {
    const fetch = fakeFetch({ json: okPredicate });
    const res = await provider().decide({ ...predicateRequest, input }, ctx(fetch));
    return { content: fetch.calls[0]!.body.input[0].content as unknown[], warnings: res.warnings };
  };
  const TEXT_WARNING = ['input_json only accepts an object or an array of objects; sent JSON input as text.'];

  it('sends plain and prototype-less objects as input_json', async () => {
    const bare = Object.assign(Object.create(null) as Record<string, unknown>, { k: 'v' });
    expect(await sent([{ type: 'json', data: bare }])).toEqual({
      content: [{ type: 'input_json', data: { k: 'v' } }],
      warnings: undefined,
    });
  });

  it.each([
    ['null', null, 'null'],
    ['a string', 'plain', '"plain"'],
    ['a class instance', new (class Order { id = 7 })(), '{"id":7}'],
    ['a Date', new Date(0), '"1970-01-01T00:00:00.000Z"'],
    ['an array mixing objects and scalars', [{ a: 1 }, 2], '[{"a":1},2]'],
  ])('sends %s as input_text with a warning', async (_name, data, text) => {
    expect(await sent([{ type: 'json', data }])).toEqual({ content: [{ type: 'input_text', text }], warnings: TEXT_WARNING });
  });

  it('names the unsupported part type', async () => {
    const fetch = fakeFetch({ json: okPredicate });
    const error = await rejection(provider().decide({ ...predicateRequest, input: [{ type: 'video', url: 'https://x/v.mp4' }] }, ctx(fetch)));
    expect(error).toMatchObject({ code: 'unsupported', provider: 'oa', model: MODEL, message: 'oa: video input is not supported.' });
  });

  it('passes http and https image URLs through and rejects other schemes', async () => {
    expect((await sent([{ type: 'image', url: 'http://cdn.example/a.png' }])).content).toEqual([
      { type: 'input_image', image_url: 'http://cdn.example/a.png' },
    ]);
    for (const url of ['blob:https://app.example/1234', 'ftp://host/a.png']) {
      const fetch = fakeFetch({ json: okPredicate });
      const error = await rejection(provider().decide({ ...predicateRequest, input: [{ type: 'image', url }] }, ctx(fetch)));
      expect(error.code).toBe('unsupported');
      expect(fetch.calls).toHaveLength(0);
    }
  });
});

describe('openai wire: answer matching', () => {
  const twoQuestions: PreparedRequest = {
    input: [{ type: 'text', text: 'x' }],
    questions: [
      ['a', { type: 'boolean', instructions: 'a' }],
      ['b', { type: 'boolean', instructions: 'b' }],
    ],
  };
  const p = (name: string | null, probability: number) => ({ type: 'predicate', name, probability });

  it('a name that conflicts with the question order switches to matching by name', async () => {
    const error = await rejection(decide({ json: { answers: [p('a', 0.1), p('zzz', 0.2)] } }, twoQuestions));
    expect(error.code).toBe('invalid_response');
    expect(error).toMatchObject({ code: 'invalid_response', retryable: false });
    expect(error.message).toBe('oa: no answer for question "b" (2 answers could not be paired with the questions)');

    const swapped = await decide({ json: { answers: [p('b', 0.2), p('a', 0.1)] } }, twoQuestions);
    expect(swapped.answers).toEqual({ a: { type: 'boolean', probability: 0.1 }, b: { type: 'boolean', probability: 0.2 } });
  });

  it('when matching by name, the first answer for a name wins and unnamed or malformed entries are skipped', async () => {
    const res = await decide({ json: { answers: [null, p(null, 0.5), p('b', 0.2), p('a', 0.1), p('a', 0.9)] } }, twoQuestions);
    expect(res.answers).toEqual({ a: { type: 'boolean', probability: 0.1 }, b: { type: 'boolean', probability: 0.2 } });
  });

  it('a null answer in question order is an invalid_response for that question', async () => {
    const error = await rejection(decide({ json: { answers: [p('a', 0.1), null] } }, twoQuestions));
    expect(error).toMatchObject({ code: 'invalid_response', retryable: false });
    expect(error.message).toBe('oa: question "b": answer is not an object');
  });

  it('a mismatched answer type is rejected even when it carries a usable probability', async () => {
    const error = await rejection(decide({ json: { answers: [{ type: 'choice', name: 'damaged', probability: 0.5 }] } }));
    expect(error.code).toBe('invalid_response');
    expect(error.message).toBe('oa: question "damaged": expected a predicate answer, got "choice"');
  });
});

describe('openai wire: decoding', () => {
  const choice: PreparedRequest = {
    input: [{ type: 'text', text: 'x' }],
    questions: [['dept', { type: 'choice', instructions: 'Team?', options: [{ value: 'billing' }, { value: 'shipping' }] }]],
  };
  const score: PreparedRequest = {
    input: [{ type: 'text', text: 'x' }],
    questions: [['u', { type: 'score', instructions: 'Urgency?', levels: [{ label: 'low' }, { label: 'mid' }, { label: 'high' }] }]],
  };
  const answer = (a: Record<string, unknown>) => ({ json: { model: MODEL, answers: [a] } });

  it('decodes a minimal response without inventing optional fields', async () => {
    const res = await decide({ json: { model: '', answers: [{ type: 'predicate', name: 'damaged', probability: 0.9 }] } });
    expect(res).toStrictEqual({
      answers: { damaged: { type: 'boolean', probability: 0.9 } },
      raw: { model: '', answers: [{ type: 'predicate', name: 'damaged', probability: 0.9 }] },
    });
    const noModel = await decide({ json: { model: 42, answers: okPredicate.answers, usage: null } });
    expect(noModel).not.toHaveProperty('model');
    expect(noModel).not.toHaveProperty('usage');
  });

  it('choice: omits choice/confidence when the server does not report them', async () => {
    const res = await decide(
      answer({ type: 'choice', name: 'dept', choice: null, probabilities: [{ value: 'billing', probability: 0.3 }, { value: 'shipping', probability: 0.7 }] }),
      choice,
    );
    expect(res.answers['dept']).toStrictEqual({
      type: 'choice',
      probabilities: Object.assign(Object.create(null), { billing: 0.3, shipping: 0.7 }),
    });
  });

  it.each([
    ['no probabilities array', { type: 'choice', name: 'dept', choice: 'billing' }, 'answer has no `probabilities` array'],
    ['a null entry', { type: 'choice', name: 'dept', probabilities: [null] }, 'probability entry is not an object'],
    [
      'an entry without a probability',
      { type: 'choice', name: 'dept', probabilities: [{ value: 'billing' }] },
      'probability entry has no finite `probability`',
    ],
    [
      'a boolean value in a string choice',
      { type: 'choice', name: 'dept', probabilities: [{ value: true, probability: 1 }] },
      'unexpected choice value true',
    ],
  ])('choice: rejects %s', async (_name, raw, message) => {
    const error = await rejection(decide(answer(raw), choice));
    expect(error).toMatchObject({ code: 'invalid_response', retryable: false });
    expect(error.message).toBe(`oa: question "dept": ${message}`);
  });

  it('score: places entries by 0-based value, fills unlisted levels with 0, and omits absent score/confidence', async () => {
    const res = await decide(
      answer({ type: 'score', name: 'u', probabilities: [{ value: 0, probability: 0.25 }, { value: 2, probability: 0.75 }] }),
      score,
    );
    expect(res.answers['u']).toStrictEqual({ type: 'score', probabilities: [0.25, 0, 0.75] });
  });

  it('score: a value whose label is unknown still places by value', async () => {
    const res = await decide(
      answer({ type: 'score', name: 'u', score: 1, probabilities: [{ value: 1, label: 'medium-ish', probability: 1 }] }),
      score,
    );
    expect(res.answers['u']).toStrictEqual({ type: 'score', probabilities: [0, 1, 0], score: 1 });
  });

  it.each([
    ['a value equal to the level count', [{ value: 3, probability: 1 }]],
    ['a negative value', [{ value: -1, probability: 1 }]],
    ['a fractional value', [{ value: 1.5, probability: 1 }]],
    ['a numeric string value', [{ value: '1', probability: 1 }]],
    ['an unknown label without a value', [{ label: 'urgent', probability: 1 }]],
  ])('score: rejects an entry matching no level (%s)', async (_name, probabilities) => {
    const error = await rejection(decide(answer({ type: 'score', name: 'u', probabilities }), score));
    expect(error.code).toBe('invalid_response');
    expect(error.message).toMatch(/^oa: question "u": score entry matches no level/);
  });

  it('score: rejects two entries for the same level (by value and by label)', async () => {
    const error = await rejection(
      decide(answer({ type: 'score', name: 'u', probabilities: [{ value: 1, probability: 0.5 }, { label: 'mid', probability: 0.5 }] }), score),
    );
    expect(error.code).toBe('invalid_response');
    expect(error.message).toBe('oa: question "u": duplicate probability for level 1');
  });

  it.each([
    ['a non-boolean value', [{ value: 'yes', probability: 0.9 }], 'unexpected boolean choice value "yes"'],
    ['two entries for true', [{ value: true, probability: 0.2 }, { value: true, probability: 0.8 }], 'duplicate probability for true'],
    ['two entries for false', [{ value: false, probability: 0.2 }, { value: false, probability: 0.8 }], 'duplicate probability for false'],
    ['no entries', [], 'boolean choice answer has no probability for true or false'],
  ])('rubric boolean: rejects %s', async (_name, probabilities, message) => {
    const rubric: PreparedRequest = {
      input: [{ type: 'text', text: 'x' }],
      questions: [['r', { type: 'boolean', instructions: 'r', falseDescription: 'no refund asked' }]],
    };
    const error = await rejection(decide(answer({ type: 'choice', name: 'r', probabilities }), rubric));
    expect(error).toMatchObject({ code: 'invalid_response', message: `oa: question "r": ${message}` });
  });

  it('predicate: names the missing probability', async () => {
    const error = await rejection(decide(answer({ type: 'predicate', name: 'damaged', probability: null })));
    expect(error.message).toBe('oa: question "damaged": predicate answer has no finite `probability`');
  });

  it('names the missing `answers` array', async () => {
    const error = await rejection(decide({ json: { model: MODEL, answers: {} } }));
    expect(error.message).toBe('oa: response has no `answers` array');
  });
});

describe('openai wire: errors', () => {
  it('treats an unfollowed 3xx as an error, not as an answer', async () => {
    const error = await rejection(decide({ status: 300, json: okPredicate }));
    expect(error).toMatchObject({ status: 300, code: 'invalid_request' });
  });

  it('x-should-retry: true makes a 400 retryable and keeps every error detail', async () => {
    const body = { error: { message: 'temporarily invalid', type: 'invalid_request_error', code: 'try_again' } };
    const error = await rejection(
      decide({
        status: 400,
        headers: { 'x-should-retry': ' TRUE ', 'retry-after-ms': '750', 'x-request-id': 'req_7' },
        json: body,
      }),
    );
    expect(error).toMatchObject({
      code: 'invalid_request',
      retryable: true,
      status: 400,
      provider: 'oa',
      model: MODEL,
      retryAfterMs: 750,
      requestId: 'req_7',
      providerCode: 'invalid_request_error:try_again',
      message: 'oa responded 400: temporarily invalid',
    });
    expect(error.body).toEqual(body);
  });

  it('ignores x-should-retry values other than true/false', async () => {
    const error = await rejection(decide({ status: 500, headers: { 'x-should-retry': 'maybe' }, json: { error: { message: 'x' } } }));
    expect(error).toMatchObject({ code: 'server', retryable: true });
    const notRetried = await rejection(decide({ status: 400, headers: { 'x-should-retry': 'nope' }, json: { error: { message: 'x' } } }));
    expect(notRetried.retryable).toBe(false);
  });
});
