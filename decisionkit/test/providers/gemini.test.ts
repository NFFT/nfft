import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { DecisionError } from '../../src/core/errors.js';
import { createGeminiProvider } from '../../src/providers/gemini.js';
import type { PreparedRequest, ProviderCallContext } from '../../src/providers/types.js';
import { fakeFetch } from '../helpers/fetch.js';
import type { Responder } from '../helpers/fetch.js';

const ctx = (fetch: ProviderCallContext['fetch'], model = 'gemini-decision-1'): ProviderCallContext => ({
  model,
  signal: new AbortController().signal,
  fetch,
  attempt: 1,
  now: () => 0,
});

const simple: PreparedRequest = {
  input: [{ type: 'text', text: 'The mug arrived cracked.' }],
  questions: [['is_damaged', { type: 'boolean', instructions: 'Did the item arrive damaged?' }]],
};

const okSimple: Responder = { json: { answers: { is_damaged: { type: 'noul', noul: 0.9, confidence: 0.9 } } } };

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

describe('gemini provider: request', () => {
  it('builds the exact snake_case body, URL and headers for a mixed request', async () => {
    const fetch = fakeFetch({
      json: {
        answers: {
          is_damaged: { type: 'noul', noul: 0.97, confidence: 0.97 },
          route: { type: 'choice', choice: 'refund', confidence: 0.9, probabilities: { refund: 0.9, replace: 0.1 } },
          plain: { type: 'noul', noul: 0.2, confidence: 0.8 },
          urgency: { type: 'score', score: 1.3, confidence: 0.45, probabilities: { '2': 0.45, '0': 0.15, '1': 0.4 } },
        },
      },
    });
    const provider = createGeminiProvider('gemini', { apiKey: 'k-123', headers: { 'x-goog-user-project': 'proj' } });
    const request: PreparedRequest = {
      input: [
        { type: 'text', text: 'Ticket: cracked screen.' },
        { type: 'json', data: { order: 123 } },
        { type: 'image', data: new Uint8Array([1, 2, 3]), mimeType: 'image/png' },
        { type: 'video', url: 'https://example.com/v.mp4', mimeType: 'video/mp4' },
        { type: 'document', url: 'https://example.com/d.pdf' },
      ],
      questions: [
        [
          'is.damaged?',
          { type: 'boolean', instructions: 'Damaged?', trueDescription: 'Visible damage.', falseDescription: 'Intact.' },
        ],
        [
          'route',
          { type: 'choice', instructions: 'Which queue?', options: [{ value: 'refund', description: 'Money back.' }, { value: 'replace' }] },
        ],
        ['plain', { type: 'boolean', instructions: 'Angry?', trueDescription: 'Uses caps.' }],
        [
          'urgency',
          { type: 'score', instructions: 'Urgency?', levels: [{ label: 'low' }, { label: 'mid', description: 'soon' }, { label: 'high' }] },
        ],
      ],
    };

    const res = await provider.decide(request, ctx(fetch));

    expect(fetch.calls).toHaveLength(1);
    const call = fetch.calls[0]!;
    expect(call.method).toBe('POST');
    expect(call.url).toBe('https://generativelanguage.googleapis.com/v1beta/decisions');
    expect(call.url).not.toContain('k-123');
    expect(call.headers['x-goog-api-key']).toBe('k-123');
    expect(call.headers['x-goog-user-project']).toBe('proj');
    expect(call.headers['authorization']).toBeUndefined();
    expect(call.body).toEqual({
      model: 'gemini-decision-1',
      input: [
        { type: 'text', text: 'Ticket: cracked screen.' },
        { type: 'text', text: '{"order":123}' },
        { type: 'image', data: 'AQID', mime_type: 'image/png' },
        { type: 'video', uri: 'https://example.com/v.mp4', mime_type: 'video/mp4' },
        { type: 'document', uri: 'https://example.com/d.pdf' },
      ],
      questions: {
        is_damaged: {
          type: 'noul',
          instructions: 'Damaged?',
          criteria: { true_description: 'Visible damage.', false_description: 'Intact.' },
        },
        route: { type: 'choice', instructions: 'Which queue?', criteria: { refund: 'Money back.', replace: '' } },
        plain: { type: 'noul', instructions: 'Angry?', criteria: { true_description: 'Uses caps.' } },
        urgency: { type: 'score', instructions: 'Urgency?', criteria: ['low', 'mid: soon', 'high'] },
      },
    });

    expect(res.answers).toEqual({
      'is.damaged?': { type: 'boolean', probability: 0.97, providerConfidence: 0.97 },
      route: { type: 'choice', choice: 'refund', probabilities: { refund: 0.9, replace: 0.1 }, providerConfidence: 0.9 },
      plain: { type: 'boolean', probability: 0.2, providerConfidence: 0.8 },
      urgency: { type: 'score', probabilities: [0.15, 0.4, 0.45], score: 1.3, providerConfidence: 0.45 },
    });
    expect(res.model).toBeUndefined();
  });

  it('sends a lone text part as a plain string, omits empty criteria and keeps the model as given', async () => {
    const fetch = fakeFetch(okSimple);
    const provider = createGeminiProvider('g', { apiKey: 'k', baseUrl: 'https://proxy.local/', apiVersion: 'v1alpha' });
    await provider.decide(simple, ctx(fetch, 'models/gemini-decision-1'));
    expect(fetch.calls[0]!.url).toBe('https://proxy.local/v1alpha/decisions');
    expect(fetch.calls[0]!.body).toEqual({
      model: 'models/gemini-decision-1',
      input: 'The mug arrived cracked.',
      questions: { is_damaged: { type: 'noul', instructions: 'Did the item arrive damaged?' } },
    });
  });

  it('rejects inline media without a MIME type before fetching', async () => {
    const fetch = fakeFetch(okSimple);
    const provider = createGeminiProvider('gemini', { apiKey: 'k' });
    const request: PreparedRequest = { ...simple, input: [{ type: 'image', data: 'AAAA' }] };
    const error = await failure(provider.decide(request, ctx(fetch)));
    expect(error.code).toBe('invalid_request');
    expect(error.retryable).toBe(false);
    expect(fetch.calls).toHaveLength(0);
  });

  it('takes the MIME type of inline data from a data URL', async () => {
    const fetch = fakeFetch(okSimple);
    const provider = createGeminiProvider('gemini', { apiKey: 'k' });
    const request: PreparedRequest = { ...simple, input: [{ type: 'audio', url: 'data:audio/wav;base64,UklG' }] };
    await provider.decide(request, ctx(fetch));
    expect(fetch.calls[0]!.body.input).toEqual([{ type: 'audio', data: 'UklG', mime_type: 'audio/wav' }]);
  });
});

describe('gemini provider: credentials', () => {
  it('falls back to GOOGLE_API_KEY, then GEMINI_API_KEY, resolved at call time', async () => {
    const fetch = fakeFetch(okSimple);
    const provider = createGeminiProvider('gemini');

    process.env['GEMINI_API_KEY'] = 'gemini-key';
    await provider.decide(simple, ctx(fetch));
    expect(fetch.calls[0]!.headers['x-goog-api-key']).toBe('gemini-key');

    process.env['GOOGLE_API_KEY'] = 'google-key';
    await provider.decide(simple, ctx(fetch));
    expect(fetch.calls[1]!.headers['x-goog-api-key']).toBe('google-key');
  });

  it('prefers an explicit (function) key over the environment', async () => {
    process.env['GEMINI_API_KEY'] = 'env-key';
    const fetch = fakeFetch(okSimple);
    await createGeminiProvider('gemini', { apiKey: async () => 'fn-key' }).decide(simple, ctx(fetch));
    expect(fetch.calls[0]!.headers['x-goog-api-key']).toBe('fn-key');
  });

  it('throws authentication without fetching when no key is configured', async () => {
    const fetch = fakeFetch(okSimple);
    const error = await failure(createGeminiProvider('gemini').decide(simple, ctx(fetch)));
    expect(error.code).toBe('authentication');
    expect(error.message).toContain('GOOGLE_API_KEY / GEMINI_API_KEY');
    expect(fetch.calls).toHaveLength(0);
  });
});

describe('gemini provider: Vertex AI (experimental)', () => {
  it('uses the global host and a bearer token', async () => {
    process.env['GEMINI_API_KEY'] = 'should-not-be-sent';
    const fetch = fakeFetch(okSimple);
    const provider = createGeminiProvider('vx', { vertex: { project: 'my-proj', accessToken: 'tok' } });
    await provider.decide(simple, ctx(fetch));
    const call = fetch.calls[0]!;
    expect(call.url).toBe('https://aiplatform.googleapis.com/v1beta1/projects/my-proj/locations/global/decisions');
    expect(call.headers['authorization']).toBe('Bearer tok');
    expect(call.headers['x-goog-api-key']).toBeUndefined();
  });

  it('uses the regional host for a regional location', async () => {
    const fetch = fakeFetch(okSimple);
    const provider = createGeminiProvider('vx', {
      vertex: { project: 'p', location: 'europe-west4', accessToken: () => 'tok2' },
    });
    await provider.decide(simple, ctx(fetch));
    expect(fetch.calls[0]!.url).toBe(
      'https://europe-west4-aiplatform.googleapis.com/v1beta1/projects/p/locations/europe-west4/decisions',
    );
    expect(fetch.calls[0]!.headers['authorization']).toBe('Bearer tok2');
  });

  it('fails without fetching when the access token is missing', async () => {
    const fetch = fakeFetch(okSimple);
    const provider = createGeminiProvider('vx', { vertex: { project: 'p', accessToken: () => undefined } });
    expect((await failure(provider.decide(simple, ctx(fetch)))).code).toBe('authentication');
    expect(fetch.calls).toHaveLength(0);
  });
});

describe('gemini provider: response', () => {
  const run = (responder: Responder, request: PreparedRequest = simple) =>
    createGeminiProvider('gemini', { apiKey: 'k' }).decide(request, ctx(fakeFetch(responder)));

  it('reads usage and the request id', async () => {
    const res = await run({
      json: {
        answers: { is_damaged: { type: 'noul', noul: 0.5, confidence: 0.5 } },
        usage: { total_input_tokens: 1450, total_output_tokens: 0, total_tokens: 1450 },
      },
      headers: { 'x-request-id': 'req-9' },
    });
    expect(res.usage).toEqual({ inputTokens: 1450, outputTokens: 0, totalTokens: 1450 });
    expect(res.requestId).toBe('req-9');
  });

  it('maps prompt_feedback.block_reason to a non-retryable content_blocked error', async () => {
    const error = await failure(
      run({ json: { prompt_feedback: { block_reason: 'prohibited_content', block_reason_message: 'Nope.' } } }),
    );
    expect(error.code).toBe('content_blocked');
    expect(error.retryable).toBe(false);
    expect(error.message).toContain('prohibited_content');
    expect(error.message).toContain('Nope.');
  });

  it('rejects a missing answer', async () => {
    const error = await failure(run({ json: { answers: {} } }));
    expect(error.code).toBe('invalid_response');
    expect(error.message).toContain('is_damaged');
  });

  it('rejects an unknown or mismatched answer type', async () => {
    const error = await failure(run({ json: { answers: { is_damaged: { type: 'box', box: [0, 0, 1, 1] } } } }));
    expect(error.code).toBe('invalid_response');
  });

  it('rejects non-finite probabilities', async () => {
    expect((await failure(run({ json: { answers: { is_damaged: { type: 'noul', noul: null } } } }))).code).toBe(
      'invalid_response',
    );
    const score: PreparedRequest = {
      input: simple.input,
      questions: [['s', { type: 'score', instructions: 'x', levels: [{ label: 'a' }, { label: 'b' }] }]],
    };
    const bad = { json: { answers: { s: { type: 'score', score: 0.5, probabilities: { '0': 'x', '1': 0.5 } } } } };
    expect((await failure(run(bad, score))).code).toBe('invalid_response');
    const outOfRange = { json: { answers: { s: { type: 'score', probabilities: { '0': 0.5, '2': 0.5 } } } } };
    expect((await failure(run(outOfRange, score))).code).toBe('invalid_response');
  });
});

describe('gemini provider: errors', () => {
  const run = (responder: Responder) =>
    failure(createGeminiProvider('gemini', { apiKey: 'k' }).decide(simple, ctx(fakeFetch(responder))));

  const googleError = (code: number, status: string, message: string, details: unknown[] = []) => ({
    error: { code, message, status, details },
  });

  it('maps 400 API_KEY_INVALID to authentication', async () => {
    const error = await run({
      status: 400,
      json: googleError(400, 'INVALID_ARGUMENT', 'API key not valid. Please pass a valid API key.', [
        { '@type': 'type.googleapis.com/google.rpc.ErrorInfo', reason: 'API_KEY_INVALID', domain: 'googleapis.com' },
      ]),
    });
    expect(error.code).toBe('authentication');
    expect(error.status).toBe(400);
    expect(error.retryable).toBe(false);
    expect(error.message).toContain('API key not valid');
  });

  it('keeps other 400s as invalid_request', async () => {
    const error = await run({ status: 400, json: googleError(400, 'INVALID_ARGUMENT', 'Too many options.') });
    expect(error.code).toBe('invalid_request');
    expect(error.providerCode).toBe('INVALID_ARGUMENT');
  });

  it('maps 400 FAILED_PRECONDITION (unsupported location) to permission', async () => {
    const error = await run({
      status: 400,
      json: googleError(400, 'FAILED_PRECONDITION', 'User location is not supported for the API use.'),
    });
    expect(error.code).toBe('permission');
  });

  it('maps 403 PERMISSION_DENIED to permission', async () => {
    const error = await run({
      status: 403,
      json: googleError(403, 'PERMISSION_DENIED', 'Permission denied on the service.', [
        { '@type': 'type.googleapis.com/google.rpc.ErrorInfo', reason: 'ACCESS_DENIED' },
      ]),
    });
    expect(error.code).toBe('permission');
  });

  it('maps 429 with RetryInfo to rate_limited despite the "billing" wording', async () => {
    const error = await run({
      status: 429,
      json: googleError(
        429,
        'RESOURCE_EXHAUSTED',
        'You exceeded your current quota, please check your plan and billing details.',
        [
          { '@type': 'type.googleapis.com/google.rpc.QuotaFailure', violations: [] },
          { '@type': 'type.googleapis.com/google.rpc.RetryInfo', retryDelay: '27s' },
        ],
      ),
    });
    expect(error.code).toBe('rate_limited');
    expect(error.retryable).toBe(true);
    expect(error.retryAfterMs).toBe(27000);
  });

  it('maps 503 to overloaded', async () => {
    const error = await run({ status: 503, json: googleError(503, 'UNAVAILABLE', 'The model is overloaded.') });
    expect(error.code).toBe('overloaded');
    expect(error.retryable).toBe(true);
  });

  it('maps a 404 with an empty body to not_found', async () => {
    const error = await run({ status: 404, text: '' });
    expect(error.code).toBe('not_found');
    expect(error.status).toBe(404);
  });

  it('parses an array-wrapped error envelope', async () => {
    const error = await run({
      status: 400,
      json: [
        googleError(400, 'INVALID_ARGUMENT', 'API key expired.', [
          { '@type': 'type.googleapis.com/google.rpc.ErrorInfo', reason: 'API_KEY_INVALID' },
        ]),
      ],
    });
    expect(error.code).toBe('authentication');
    expect(error.message).toContain('API key expired.');
    expect(error.providerCode).toBe('INVALID_ARGUMENT');
  });
});

describe('gemini provider: review regressions', () => {
  it('prefers GOOGLE_API_KEY over GEMINI_API_KEY (as @google/genai does)', async () => {
    process.env['GEMINI_API_KEY'] = 'gemini-key';
    process.env['GOOGLE_API_KEY'] = 'google-key';
    const fetch = fakeFetch(okSimple);
    await createGeminiProvider('gemini').decide(simple, ctx(fetch));
    expect(fetch.calls[0]!.headers['x-goog-api-key']).toBe('google-key');
  });

  it('a caller x-goog-api-key header (any case) wins and skips key resolution', async () => {
    process.env['GOOGLE_API_KEY'] = 'env-key';
    const keyFn = vi.fn(() => 'fn-key');
    const fetch = fakeFetch(okSimple);
    await createGeminiProvider('gemini', { apiKey: keyFn, headers: { 'X-Goog-Api-Key': 'caller-key' } }).decide(
      simple,
      ctx(fetch),
    );
    expect(fetch.calls[0]!.headers['x-goog-api-key']).toBe('caller-key');
    expect(keyFn).not.toHaveBeenCalled();
  });

  it('a caller Authorization header replaces the API key and needs no configured key', async () => {
    const fetch = fakeFetch(okSimple);
    await createGeminiProvider('gemini', { headers: { Authorization: 'Bearer oauth' } }).decide(simple, ctx(fetch));
    expect(fetch.calls[0]!.headers['authorization']).toBe('Bearer oauth');
    expect(fetch.calls[0]!.headers['x-goog-api-key']).toBeUndefined();
  });

  it('Vertex: a caller Authorization header is not overridden by the access token', async () => {
    const tokenFn = vi.fn(() => 'tok');
    const fetch = fakeFetch(okSimple);
    await createGeminiProvider('vx', {
      vertex: { project: 'p', accessToken: tokenFn },
      headers: { authorization: 'Bearer mine' },
    }).decide(simple, ctx(fetch));
    expect(fetch.calls[0]!.headers['authorization']).toBe('Bearer mine');
    expect(tokenFn).not.toHaveBeenCalled();
  });

  it.each([
    ['us', 'https://aiplatform.us.rep.googleapis.com/v1beta1/projects/p/locations/us/decisions'],
    ['eu', 'https://aiplatform.eu.rep.googleapis.com/v1beta1/projects/p/locations/eu/decisions'],
    ['global', 'https://aiplatform.googleapis.com/v1beta1/projects/p/locations/global/decisions'],
    ['us-central1', 'https://us-central1-aiplatform.googleapis.com/v1beta1/projects/p/locations/us-central1/decisions'],
  ])('Vertex location %s → %s', async (location, url) => {
    const fetch = fakeFetch(okSimple);
    await createGeminiProvider('vx', { vertex: { project: 'p', location, accessToken: 't' } }).decide(simple, ctx(fetch));
    expect(fetch.calls[0]!.url).toBe(url);
  });

  it.each(['https://proxy.local/v1beta', 'https://proxy.local/v1beta/', 'https://proxy.local/gemini/v1beta//'])(
    'does not append the API version twice (baseUrl %s)',
    async (baseUrl) => {
      const fetch = fakeFetch(okSimple);
      await createGeminiProvider('g', { apiKey: 'k', baseUrl }).decide(simple, ctx(fetch));
      expect(fetch.calls[0]!.url).toBe(`${baseUrl.replace(/\/+$/, '')}/decisions`);
    },
  );

  it('parses data URLs case-insensitively and sniffs PNG bytes without a mimeType', async () => {
    const fetch = fakeFetch(okSimple);
    await createGeminiProvider('g', { apiKey: 'k' }).decide(
      {
        ...simple,
        input: [
          { type: 'image', data: 'data:image/jpeg;BASE64,/9j/4AAQ' },
          { type: 'image', data: new Uint8Array([0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a]) },
        ],
      },
      ctx(fetch),
    );
    expect(fetch.calls[0]!.body.input).toEqual([
      { type: 'image', data: '/9j/4AAQ', mime_type: 'image/jpeg' },
      { type: 'image', data: 'iVBORw0KGgo=', mime_type: 'image/png' },
    ]);
  });

  it('rejects undetectable inline image bytes with the mimeType message', async () => {
    const fetch = fakeFetch(okSimple);
    const error = await failure(
      createGeminiProvider('g', { apiKey: 'k' }).decide({ ...simple, input: [{ type: 'image', data: 'AAAA' }] }, ctx(fetch)),
    );
    expect(error).toMatchObject({ code: 'invalid_request', retryable: false });
    expect(error.message).toContain('mimeType is required for inline media whose type cannot be detected');
  });

  it('a BigInt in a JSON part → non-retryable invalid_request without fetching', async () => {
    const fetch = fakeFetch(okSimple);
    const error = await failure(
      createGeminiProvider('g', { apiKey: 'k' }).decide(
        { ...simple, input: [{ type: 'text', text: 'x' }, { type: 'json', data: { id: 1n } }] },
        ctx(fetch),
      ),
    );
    expect(error).toMatchObject({ code: 'invalid_request', retryable: false });
    expect(fetch.calls).toHaveLength(0);
  });

  const googleError = (message: string, status = 'INVALID_ARGUMENT', details: unknown[] = []) => ({
    status: 400,
    json: { error: { code: 400, message, status, details } },
  });

  it.each([
    ['PROHIBITED_CONTENT in the message', googleError('Request blocked: PROHIBITED_CONTENT')],
    ['block_reason in the message', googleError('Input was blocked, block_reason: SAFETY')],
    ['BlockReason in the message', googleError('BlockReason.BLOCKLIST')],
    [
      'an ErrorInfo reason',
      googleError('Request blocked.', 'INVALID_ARGUMENT', [
        { '@type': 'type.googleapis.com/google.rpc.ErrorInfo', reason: 'SAFETY' },
      ]),
    ],
  ])('maps a 400 naming a safety block (%s) to non-retryable content_blocked', async (_name, responder) => {
    const error = await failure(createGeminiProvider('g', { apiKey: 'k' }).decide(simple, ctx(fakeFetch(responder))));
    expect(error).toMatchObject({ code: 'content_blocked', retryable: false, status: 400 });
  });

  it('does not treat unrelated 400s that merely contain "safety_" as blocks', async () => {
    const error = await failure(
      createGeminiProvider('g', { apiKey: 'k' }).decide(
        simple,
        ctx(fakeFetch(googleError('Unknown name "safety_settings": Cannot find field.'))),
      ),
    );
    expect(error.code).toBe('invalid_request');
  });

  it('schema mismatches are non-retryable; unparseable bodies and missing answers are retryable', async () => {
    const run = (responder: Responder) =>
      failure(createGeminiProvider('g', { apiKey: 'k' }).decide(simple, ctx(fakeFetch(responder))));
    expect(await run({ json: { answers: { is_damaged: { type: 'box' } } } })).toMatchObject({
      code: 'invalid_response',
      retryable: false,
    });
    expect(await run({ json: { answers: {} } })).toMatchObject({ code: 'invalid_response', retryable: true });
    expect(await run({ json: { answers: { is_damaged: 'yes' } } })).toMatchObject({ code: 'invalid_response', retryable: false });
    expect(await run({ text: '{"answers": {"is_dam' })).toMatchObject({ code: 'invalid_response', retryable: true });
  });

  it('question ids and options named like Object.prototype keys are looked up as own properties', async () => {
    const request: PreparedRequest = {
      input: simple.input,
      questions: [
        ['job', { type: 'choice', instructions: 'Job?', options: [{ value: 'constructor' }, { value: 'architect' }] }],
        ['constructor', { type: 'boolean', instructions: 'x' }],
      ],
    };
    const ok = {
      json: {
        answers: {
          job: { type: 'choice', choice: 'architect', probabilities: { architect: 1 } },
          constructor: { type: 'noul', noul: 0.3 },
        },
      },
    };
    const res = await createGeminiProvider('g', { apiKey: 'k' }).decide(request, ctx(fakeFetch(ok)));
    const job = res.answers['job'] as { probabilities: Record<string, number> };
    expect(job.probabilities['constructor']).toBeUndefined();
    expect(res.answers['constructor']).toEqual({ type: 'boolean', probability: 0.3 });

    const missing = await failure(
      createGeminiProvider('g', { apiKey: 'k' }).decide(request, ctx(fakeFetch({ json: { answers: { job: ok.json.answers.job } } }))),
    );
    expect(missing.code).toBe('invalid_response');
    expect(missing.message).toContain('missing answer for question "constructor"');
  });
});
