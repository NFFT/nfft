/**
 * Gemini Decisions wire contract: prompt_feedback blocks, answer decoding,
 * usage and google.rpc.Status error refinement (docs/protocols/gemini.md).
 */
import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import { DecisionError } from '../../src/core/errors.js';
import { createGeminiProvider } from '../../src/providers/gemini.js';
import type { PreparedRequest, ProviderCallContext } from '../../src/providers/types.js';
import { fakeFetch } from '../helpers/fetch.js';
import type { Responder } from '../helpers/fetch.js';

const MODEL = 'gemini-decision-1';
const ctx = (fetch: ProviderCallContext['fetch']): ProviderCallContext => ({
  model: MODEL,
  signal: new AbortController().signal,
  fetch,
  attempt: 1,
  now: () => 0,
});

const boolRequest: PreparedRequest = {
  input: [{ type: 'text', text: 'The mug arrived cracked.' }],
  questions: [['damaged', { type: 'boolean', instructions: 'Damaged?' }]],
};
const okBool = { answers: { damaged: { type: 'noul', noul: 0.9, confidence: 0.9 } } };

async function failure(promise: Promise<unknown>): Promise<DecisionError> {
  const error = await promise.then(
    () => undefined,
    (e: unknown) => e,
  );
  expect(error).toBeInstanceOf(DecisionError);
  return error as DecisionError;
}

const ENV = ['GEMINI_API_KEY', 'GOOGLE_API_KEY'] as const;
let savedEnv: Record<string, string | undefined>;
beforeEach(() => {
  savedEnv = Object.fromEntries(ENV.map((k) => [k, process.env[k]]));
  for (const k of ENV) delete process.env[k];
});
afterEach(() => {
  for (const k of ENV) {
    if (savedEnv[k] === undefined) delete process.env[k];
    else process.env[k] = savedEnv[k];
  }
});

const decide = (responder: Responder, request: PreparedRequest = boolRequest) =>
  createGeminiProvider('gemini', { apiKey: 'k' }).decide(request, ctx(fakeFetch(responder)));

describe('gemini wire: request errors name the provider and model', () => {
  it('missing API key / access token', async () => {
    const error = await failure(createGeminiProvider('g1').decide(boolRequest, ctx(fakeFetch({ json: okBool }))));
    expect(error).toMatchObject({ code: 'authentication', provider: 'g1', model: MODEL });
    const vertex = await failure(
      createGeminiProvider('vx', { vertex: { project: 'p', accessToken: '' } }).decide(boolRequest, ctx(fakeFetch({ json: okBool }))),
    );
    expect(vertex).toMatchObject({ code: 'authentication', provider: 'vx', model: MODEL });
    // Vertex ignores apiKey: the message points at the option that is read.
    expect(vertex.message).toContain('`vertex.accessToken`');
    expect(error.message).toContain('`apiKey`');
  });

  it.each([
    ['unserialisable JSON', { type: 'json', data: { n: 1n } }],
    ['inline media of unknown type', { type: 'audio', data: 'AAAA' }],
    ['a media part with neither data nor url', { type: 'video' }],
  ] as const)('%s is a non-retryable invalid_request before fetching', async (_name, part) => {
    const fetch = fakeFetch({ json: okBool });
    const error = await failure(
      createGeminiProvider('g1', { apiKey: 'k' }).decide({ ...boolRequest, input: [{ type: 'text', text: 'x' }, part] }, ctx(fetch)),
    );
    expect(error).toMatchObject({ code: 'invalid_request', retryable: false, provider: 'g1', model: MODEL });
    expect(error.message).toMatch(/^g1: /);
    expect(fetch.calls).toHaveLength(0);
  });

  it('names the part type when a media part has neither data nor url', async () => {
    const error = await failure(decide({ json: okBool }, { ...boolRequest, input: [{ type: 'video' }] }));
    expect(error.message).toBe('gemini: video part needs either data or url');
  });
});

describe('gemini wire: prompt_feedback', () => {
  it('a block carries the block reason as providerCode, the raw body and the request id', async () => {
    const body = { prompt_feedback: { block_reason: 'safety' } };
    const error = await failure(decide({ json: body, headers: { 'x-request-id': 'req-b' } }));
    expect(error).toMatchObject({
      code: 'content_blocked',
      retryable: false,
      provider: 'gemini',
      model: MODEL,
      providerCode: 'safety',
      requestId: 'req-b',
      message: 'gemini: input blocked (safety)',
    });
    expect(error.body).toEqual(body);

    const withMessage = await failure(
      decide({ json: { prompt_feedback: { block_reason: 'blocklist', block_reason_message: 'Term on list.' } } }),
    );
    expect(withMessage.message).toBe('gemini: input blocked (blocklist): Term on list.');
    expect(withMessage.requestId).toBeUndefined();
  });

  it.each([
    ['null', null],
    ['without block_reason', { safety_ratings: [] }],
    ['with an empty block_reason', { block_reason: '' }],
    ['with a non-string block_reason', { block_reason: 3 }],
  ])('prompt_feedback %s is not a block', async (_name, feedback) => {
    const res = await decide({ json: { ...okBool, prompt_feedback: feedback } });
    expect(res.answers['damaged']).toEqual({ type: 'boolean', probability: 0.9, providerConfidence: 0.9 });
  });
});

describe('gemini wire: decoding', () => {
  const choice: PreparedRequest = {
    input: boolRequest.input,
    questions: [['route', { type: 'choice', instructions: 'Queue?', options: [{ value: 'refund' }, { value: 'replace' }] }]],
  };
  const levels = (n: number) => Array.from({ length: n }, (_, i) => ({ label: `L${i}` }));
  const score = (n = 3): PreparedRequest => ({
    input: boolRequest.input,
    questions: [['urgency', { type: 'score', instructions: 'Urgency?', levels: levels(n) }]],
  });

  it('returns only what the server reported (no confidence, choice, score, usage or request id)', async () => {
    const res = await decide({
      json: {
        answers: {
          damaged: { type: 'noul', noul: 0.3 },
        },
      },
    });
    expect(res).toStrictEqual({ answers: { damaged: { type: 'boolean', probability: 0.3 } }, raw: { answers: { damaged: { type: 'noul', noul: 0.3 } } } });

    const c = await decide({ json: { answers: { route: { type: 'choice', choice: 7, probabilities: { refund: 0.6, replace: 0.4 } } } } }, choice);
    expect(c.answers['route']).toStrictEqual({
      type: 'choice',
      probabilities: Object.assign(Object.create(null), { refund: 0.6, replace: 0.4 }),
    });

    const s = await decide({ json: { answers: { urgency: { type: 'score', probabilities: { '1': 1 } } } } }, score());
    expect(s.answers['urgency']).toStrictEqual({ type: 'score', probabilities: [0, 1, 0] });
  });

  it('accepts score probabilities as an array and keys beyond 9', async () => {
    const arr = await decide({ json: { answers: { urgency: { type: 'score', score: 1.6, probabilities: [0.1, 0.2, 0.7] } } } }, score());
    expect(arr.answers['urgency']).toStrictEqual({ type: 'score', probabilities: [0.1, 0.2, 0.7], score: 1.6 });
    const wide = await decide({ json: { answers: { urgency: { type: 'score', probabilities: { '10': 0.5, '0': 0.5 } } } } }, score(11));
    expect((wide.answers['urgency'] as { probabilities: number[] }).probabilities).toEqual([0.5, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.5]);
  });

  it.each([
    ['boolean', boolRequest, { damaged: { type: 'choice', noul: 0.5 } }, 'answer for "damaged" has type "choice", expected "noul"'],
    ['boolean', boolRequest, { damaged: { type: 'noul', noul: 'high' } }, 'answer for "damaged" has no finite "noul" probability'],
    ['choice', choice, { route: { type: 'choice', choice: 'refund' } }, 'answer for "route" has no probabilities'],
    [
      'choice',
      choice,
      { route: { type: 'choice', probabilities: { refund: 0.5, replace: null } } },
      'answer for "route" has a non-finite probability for "replace"',
    ],
    ['score', score(), { urgency: { type: 'score', score: 1 } }, 'answer for "urgency" has no probabilities'],
    ['score', score(), { urgency: { type: 'score', probabilities: { '0': null } } }, 'answer for "urgency" has a non-finite probability for level 0'],
    ['score', score(), { urgency: { type: 'score', probabilities: { '-1': 0.5 } } }, 'answer for "urgency" has an unknown score level "-1"'],
    ['score', score(), { urgency: { type: 'score', probabilities: { '1.0': 0.5 } } }, 'answer for "urgency" has an unknown score level "1.0"'],
    ['score', score(), { urgency: { type: 'score', probabilities: { 'level 1': 0.5 } } }, 'answer for "urgency" has an unknown score level "level 1"'],
  ])('rejects a malformed %s answer with a message naming the question', async (_type, request, answers, message) => {
    const error = await failure(decide({ json: { answers }, headers: { 'x-request-id': 'req-m' } }, request));
    expect(error).toMatchObject({ code: 'invalid_response', retryable: false, requestId: 'req-m', message: `gemini: ${message}` });
    expect(error.body).toEqual({ answers });
  });

  it('reports usage with only the fields present, and none for an empty usage object', async () => {
    const partial = await decide({ json: { ...okBool, usage: { total_tokens: 12, total_input_tokens: null } } });
    expect(partial.usage).toStrictEqual({ totalTokens: 12 });
    const inOut = await decide({ json: { ...okBool, usage: { total_input_tokens: 10, total_output_tokens: 0 } } });
    expect(inOut.usage).toStrictEqual({ inputTokens: 10, outputTokens: 0 });
    const empty = await decide({ json: { ...okBool, usage: {} } });
    expect(empty).not.toHaveProperty('usage');
  });

  it('reads the request id from request-id too', async () => {
    const res = await decide({ json: okBool, headers: { 'request-id': 'rid-2' } });
    expect(res.requestId).toBe('rid-2');
  });
});

describe('gemini wire: errors', () => {
  const googleError = (code: number, status: string, message: string, details?: unknown[]) => ({
    error: { code, message, status, ...(details && { details }) },
  });
  const errorInfo = (reason: unknown) => ({ '@type': 'type.googleapis.com/google.rpc.ErrorInfo', reason, domain: 'googleapis.com' });

  it('treats an unfollowed 3xx as an error, not as an answer', async () => {
    const error = await failure(decide({ status: 300, json: okBool }));
    expect(error).toMatchObject({ status: 300, code: 'invalid_request' });
  });

  it('an unrefined error still names provider and model', async () => {
    const error = await failure(decide({ status: 503, json: googleError(503, 'UNAVAILABLE', 'overloaded') }));
    expect(error).toMatchObject({ code: 'overloaded', provider: 'gemini', model: MODEL, providerCode: 'UNAVAILABLE' });
  });

  it('a refined error keeps status, provider code, retry delay, request id and body', async () => {
    const body = googleError(400, 'FAILED_PRECONDITION', 'User location is not supported for the API use.');
    const error = await failure(decide({ status: 400, json: body, headers: { 'x-request-id': 'req-fp', 'retry-after': '3' } }));
    expect(error).toMatchObject({
      code: 'permission',
      retryable: false,
      status: 400,
      provider: 'gemini',
      model: MODEL,
      providerCode: 'FAILED_PRECONDITION',
      retryAfterMs: 3000,
      requestId: 'req-fp',
      message: 'gemini responded 400: User location is not supported for the API use.',
    });
    expect(error.body).toEqual(body);
  });

  it('a gateway 400 whose error code names a block reason is content_blocked', async () => {
    const error = await failure(decide({ status: 400, json: { error: { message: 'Request rejected', code: 'prohibited_content' } } }));
    expect(error).toMatchObject({ code: 'content_blocked', providerCode: 'prohibited_content', retryable: false });
  });

  it.each([
    ['a plain-text body', { status: 400, text: 'Bad Request' }],
    ['an empty JSON object', { status: 400, json: {} }],
    ['an error without details', { status: 400, json: googleError(400, 'INVALID_ARGUMENT', 'Bad field') }],
    [
      'malformed and non-ErrorInfo details',
      {
        status: 400,
        json: googleError(400, 'INVALID_ARGUMENT', 'Bad field', [
          null,
          { '@type': 7, reason: 'API_KEY_INVALID' },
          { '@type': 'type.googleapis.com/google.rpc.Help', reason: 'API_KEY_INVALID' },
          errorInfo(42),
        ]),
      },
    ],
  ] as const)('keeps a 400 with %s as invalid_request', async (_name, responder) => {
    const error = await failure(decide(responder));
    expect(error).toMatchObject({ code: 'invalid_request', status: 400, retryable: false });
  });

  it('applies each refinement only to its own status', async () => {
    const authOn403 = await failure(
      decide({ status: 403, json: googleError(403, 'PERMISSION_DENIED', 'Key blocked', [errorInfo('API_KEY_INVALID')]) }),
    );
    expect(authOn403.code).toBe('permission');
    const preconditionOn500 = await failure(decide({ status: 500, json: googleError(500, 'FAILED_PRECONDITION', 'x') }));
    expect(preconditionOn500).toMatchObject({ code: 'server', retryable: true });
    const safetyOn500 = await failure(decide({ status: 500, json: googleError(500, 'INTERNAL', 'safety filter crashed') }));
    expect(safetyOn500).toMatchObject({ code: 'server', retryable: true });
    const retryOn503 = await failure(decide({ status: 503, headers: { 'retry-after': '4' }, json: googleError(503, 'UNAVAILABLE', 'busy') }));
    expect(retryOn503).toMatchObject({ code: 'overloaded', retryAfterMs: 4000 });
  });

  it('a 429 with any server retry advice is rate_limited, otherwise an explicit insufficient_quota is quota_exceeded', async () => {
    const body = { error: { code: 429, message: 'insufficient_quota', status: 'RESOURCE_EXHAUSTED' } };
    const advised = await failure(decide({ status: 429, headers: { 'retry-after': '7' }, json: body }));
    expect(advised).toMatchObject({ code: 'rate_limited', retryable: true, retryAfterMs: 7000, status: 429, providerCode: 'RESOURCE_EXHAUSTED' });
    const unadvised = await failure(decide({ status: 429, json: body }));
    expect(unadvised).toMatchObject({ code: 'quota_exceeded', retryable: false });
  });
});
