import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { DecisionError } from '../../src/core/errors.js';
import type { FetchLike } from '../../src/core/http.js';
import { createDecisionClient } from '../../src/client.js';
import { createOpenAIProvider } from '../../src/providers/openai.js';
import type { PreparedRequest, ProviderCallContext } from '../../src/providers/types.js';
import { fakeFetch } from '../helpers/fetch.js';

const MODEL = 'gpt-6-luna';
const ctxFor = (fetch: FetchLike, signal = new AbortController().signal): ProviderCallContext => ({
  model: MODEL,
  signal,
  fetch,
  attempt: 1,
  now: () => 0,
});

const textRequest: PreparedRequest = {
  input: [{ type: 'text', text: 'The package arrived with a broken screen.' }],
  questions: [['damaged', { type: 'boolean', instructions: 'Does the customer report a damaged item?' }]],
};

const okBody = {
  model: 'gpt-6-luna',
  answers: [{ type: 'predicate', name: 'damaged', probability: 0.95 }],
  usage: { input_tokens: 42, input_tokens_details: { cached_tokens: 0 }, output_tokens: 0, total_tokens: 42 },
};

async function rejection(promise: Promise<unknown>): Promise<DecisionError> {
  const error = await promise.then(
    () => undefined,
    (e: unknown) => e,
  );
  expect(error).toBeInstanceOf(DecisionError);
  return error as DecisionError;
}

describe('createOpenAIProvider', () => {
  let savedKey: string | undefined;
  beforeEach(() => {
    savedKey = process.env['OPENAI_API_KEY'];
    delete process.env['OPENAI_API_KEY'];
  });
  afterEach(() => {
    if (savedKey === undefined) delete process.env['OPENAI_API_KEY'];
    else process.env['OPENAI_API_KEY'] = savedKey;
  });

  it('exposes protocol, default model and limits with overrides merged', () => {
    const p = createOpenAIProvider('oa', { limits: { maxChoiceOptions: 26 } });
    expect(p.protocol).toBe('openai');
    expect(p.defaultModel).toBe('gpt-6-luna');
    expect(p.limits(MODEL)).toMatchObject({
      maxQuestions: 400,
      minChoiceOptions: 2,
      maxChoiceOptions: 26,
      minScoreLevels: 2,
      maxScoreLevels: 10,
      modalities: ['text', 'json', 'image'],
      mediaUrls: true,
    });
    expect(createOpenAIProvider('x', { defaultModel: 'local-model' }).defaultModel).toBe('local-model');
  });

  it('encodes a mixed request exactly (input parts, all question types, rubric boolean as typed choice)', async () => {
    const fetch = fakeFetch({ json: okBody });
    const p = createOpenAIProvider('oa', {
      apiKey: 'sk-test',
      safetyIdentifier: 'user_8f3a',
      promptCacheKey: 'triage-v1',
    });
    const request: PreparedRequest = {
      input: [
        { type: 'text', text: 'Ticket #123' },
        { type: 'json', data: { order_id: 'A-77' } },
        { type: 'json', data: [{ a: 1 }, { b: 2 }] },
        { type: 'image', data: 'aGVsbG8=', mimeType: 'image/png' },
        { type: 'image', url: 'https://example.com/photo.jpg' },
      ],
      questions: [
        ['damaged', { type: 'boolean', instructions: 'Damaged?' }],
        ['refund', { type: 'boolean', instructions: 'Refund?', trueDescription: 'Explicitly asks for money back' }],
        ['dept', { type: 'choice', instructions: 'Team?', options: [{ value: 'billing' }, { value: 'shipping', description: 'Parcels' }] }],
        ['urgency', { type: 'score', instructions: 'Urgency?', levels: [{ label: 'low' }, { label: 'high', description: 'Same day' }] }],
      ],
    };
    // Answers are irrelevant here; only the request is checked.
    await p.decide(request, ctxFor(fetch)).catch(() => undefined);

    expect(fetch.calls).toHaveLength(1);
    const call = fetch.calls[0]!;
    expect(call.url).toBe('https://api.openai.com/v1/decisions');
    expect(call.method).toBe('POST');
    expect(call.body).toEqual({
      model: MODEL,
      input: [
        {
          type: 'message',
          role: 'user',
          content: [
            { type: 'input_text', text: 'Ticket #123' },
            { type: 'input_json', data: { order_id: 'A-77' } },
            { type: 'input_json', data: [{ a: 1 }, { b: 2 }] },
            { type: 'input_image', image_url: 'data:image/png;base64,aGVsbG8=' },
            { type: 'input_image', image_url: 'https://example.com/photo.jpg' },
          ],
        },
      ],
      questions: [
        { type: 'predicate', name: 'damaged', instructions: 'Damaged?' },
        {
          type: 'choice',
          name: 'refund',
          instructions: 'Refund?',
          choices: [{ value: true, description: 'Explicitly asks for money back' }, { value: false }],
        },
        { type: 'choice', name: 'dept', instructions: 'Team?', choices: [{ value: 'billing' }, { value: 'shipping', description: 'Parcels' }] },
        { type: 'score', name: 'urgency', instructions: 'Urgency?', levels: [{ label: 'low' }, { label: 'high', description: 'Same day' }] },
      ],
      safety_identifier: 'user_8f3a',
      prompt_cache_key: 'triage-v1',
    });
  });

  it('sends a single text part as a plain string and omits unset optional fields', async () => {
    const fetch = fakeFetch({ json: okBody });
    await createOpenAIProvider('oa', { apiKey: 'k' }).decide(textRequest, ctxFor(fetch));
    expect(fetch.calls[0]!.body).toEqual({
      model: MODEL,
      input: 'The package arrived with a broken screen.',
      questions: [{ type: 'predicate', name: 'damaged', instructions: 'Does the customer report a damaged item?' }],
    });
  });

  it('sends non-object JSON as text with a warning', async () => {
    const fetch = fakeFetch({ json: okBody });
    const res = await createOpenAIProvider('oa', { apiKey: 'k' }).decide(
      { ...textRequest, input: [{ type: 'json', data: [1, 'two'] }] },
      ctxFor(fetch),
    );
    expect(fetch.calls[0]!.body.input[0].content).toEqual([{ type: 'input_text', text: '[1,"two"]' }]);
    expect(res.warnings).toHaveLength(1);
  });

  it('rejects modalities the wire cannot carry without calling fetch', async () => {
    const fetch = fakeFetch({ json: okBody });
    const p = createOpenAIProvider('oa', { apiKey: 'k' });
    const audio = await rejection(
      p.decide({ ...textRequest, input: [{ type: 'audio', data: 'AA==', mimeType: 'audio/wav' }] }, ctxFor(fetch)),
    );
    expect(audio.code).toBe('unsupported');
    const gs = await rejection(p.decide({ ...textRequest, input: [{ type: 'image', url: 'gs://b/x.png' }] }, ctxFor(fetch)));
    expect(gs.code).toBe('unsupported');
    expect(fetch.calls).toHaveLength(0);
  });

  describe('headers and keys', () => {
    it('sends bearer auth, org/project and custom headers (custom headers win)', async () => {
      const fetch = fakeFetch({ json: okBody });
      const p = createOpenAIProvider('oa', {
        apiKey: 'sk-1',
        organization: 'org_1',
        project: 'proj_1',
        headers: { 'X-Trace': 't1', 'OpenAI-Project': 'proj_override' },
        baseUrl: 'https://gateway.example/v1/',
        path: 'openai/decisions',
      });
      await p.decide(textRequest, ctxFor(fetch));
      const { headers, url } = fetch.calls[0]!;
      expect(url).toBe('https://gateway.example/v1/openai/decisions');
      expect(headers).toMatchObject({
        authorization: 'Bearer sk-1',
        'openai-organization': 'org_1',
        'openai-project': 'proj_override',
        'x-trace': 't1',
        'content-type': 'application/json',
      });
    });

    it('reads OPENAI_API_KEY at call time, not construction time', async () => {
      const fetch = fakeFetch({ json: okBody });
      const p = createOpenAIProvider('oa');
      process.env['OPENAI_API_KEY'] = 'sk-env';
      await p.decide(textRequest, ctxFor(fetch));
      expect(fetch.calls[0]!.headers['authorization']).toBe('Bearer sk-env');
    });

    it('accepts a key function', async () => {
      const fetch = fakeFetch({ json: okBody });
      let n = 0;
      const p = createOpenAIProvider('oa', { apiKey: async () => `sk-rot-${++n}` });
      await p.decide(textRequest, ctxFor(fetch));
      await p.decide(textRequest, ctxFor(fetch));
      expect(fetch.calls.map((c) => c.headers['authorization'])).toEqual(['Bearer sk-rot-1', 'Bearer sk-rot-2']);
    });

    it('throws an authentication error without calling fetch when no key is configured', async () => {
      const fetch = fakeFetch({ json: okBody });
      const error = await rejection(createOpenAIProvider('oa').decide(textRequest, ctxFor(fetch)));
      expect(error.code).toBe('authentication');
      expect(error.message).toContain('OPENAI_API_KEY');
      expect(fetch.calls).toHaveLength(0);
    });

    it('sends no Authorization header to keyless servers and never leaks OPENAI_API_KEY to them', async () => {
      process.env['OPENAI_API_KEY'] = 'sk-real';
      const fetch = fakeFetch({ json: okBody });
      const p = createOpenAIProvider('vllm', { baseUrl: 'http://localhost:8000/v1', requireApiKey: false });
      await p.decide(textRequest, ctxFor(fetch));
      expect(fetch.calls[0]!.url).toBe('http://localhost:8000/v1/decisions');
      expect(fetch.calls[0]!.headers).not.toHaveProperty('authorization');
      // An explicit key is still used.
      const withKey = createOpenAIProvider('lms', { requireApiKey: false, apiKey: 'lm-studio' });
      await withKey.decide(textRequest, ctxFor(fetch));
      expect(fetch.calls[1]!.headers['authorization']).toBe('Bearer lm-studio');
    });
  });

  describe('response parsing', () => {
    const request: PreparedRequest = {
      input: [{ type: 'text', text: 'x' }],
      questions: [
        ['damaged', { type: 'boolean', instructions: 'a' }],
        ['refund', { type: 'boolean', instructions: 'b', falseDescription: 'No money mentioned' }],
        ['dept', { type: 'choice', instructions: 'c', options: [{ value: 'billing' }, { value: 'shipping' }, { value: 'true' }] }],
        ['urgency', { type: 'score', instructions: 'd', levels: [{ label: 'low' }, { label: 'medium' }, { label: 'high' }] }],
        ['tone', { type: 'boolean', instructions: 'e' }],
      ],
    };

    it('maps every answer type, usage, model and request id', async () => {
      const fetch = fakeFetch({
        headers: { 'x-request-id': 'req_123' },
        json: {
          model: 'gpt-6-luna-2026-10-22',
          answers: [
            { type: 'predicate', name: 'damaged', probability: 0.95 },
            {
              type: 'choice',
              name: 'refund',
              choice: true,
              confidence: 0.97,
              probabilities: [
                { value: false, probability: 0.03 },
                { value: true, probability: 0.97 },
              ],
            },
            {
              type: 'choice',
              name: 'dept',
              choice: 'shipping',
              confidence: 0.88,
              probabilities: [
                { value: 'billing', probability: 0.07 },
                { value: 'shipping', probability: 0.88 },
                { value: 'true', probability: 0.05 },
              ],
            },
            {
              type: 'score',
              name: 'urgency',
              score: 1.4,
              confidence: 0.6,
              // Out of order: placement must follow `value`, not array position.
              probabilities: [
                { value: 2, label: 'high', probability: 0.4 },
                { value: 0, label: 'low', probability: 0 },
                { value: 1, label: 'medium', probability: 0.6 },
              ],
            },
            { type: 'refusal', name: 'tone' },
          ],
          usage: { input_tokens: 310, output_tokens: 0, total_tokens: 310 },
        },
      });
      const res = await createOpenAIProvider('oa', { apiKey: 'k' }).decide(request, ctxFor(fetch));
      expect(res.answers).toEqual({
        damaged: { type: 'boolean', probability: 0.95 },
        refund: { type: 'boolean', probability: 0.97, providerConfidence: 0.97 },
        dept: {
          type: 'choice',
          probabilities: { billing: 0.07, shipping: 0.88, true: 0.05 },
          choice: 'shipping',
          providerConfidence: 0.88,
        },
        urgency: { type: 'score', probabilities: [0, 0.6, 0.4], score: 1.4, providerConfidence: 0.6 },
        tone: { type: 'refusal' },
      });
      expect(res.model).toBe('gpt-6-luna-2026-10-22');
      expect(res.usage).toEqual({ inputTokens: 310, outputTokens: 0, totalTokens: 310 });
      expect(res.requestId).toBe('req_123');
      expect(res.raw).toMatchObject({ model: 'gpt-6-luna-2026-10-22' });
      expect(res.warnings).toBeUndefined();
    });

    it('derives P(true) from P(false) when only false is listed, and places score entries by label when value is missing or 1-based', async () => {
      const fetch = fakeFetch({
        json: {
          model: MODEL,
          answers: [
            { type: 'predicate', name: null, probability: 0.1 },
            { type: 'choice', name: null, choice: false, confidence: 0.8, probabilities: [{ value: false, probability: 0.8 }] },
            { type: 'choice', name: null, choice: 'billing', confidence: 1, probabilities: [{ value: 'billing', probability: 1 }] },
            {
              type: 'score',
              name: null,
              score: 2,
              confidence: 0.7,
              probabilities: [
                { label: 'low', probability: 0.1 },
                { value: 3, label: 'high', probability: 0.7 },
                { value: 2, label: 'medium', probability: 0.2 },
              ],
            },
            { type: 'predicate', name: null, probability: 0.5 },
          ],
          usage: { input_tokens: 1, output_tokens: 0, total_tokens: 1 },
        },
      });
      const res = await createOpenAIProvider('oa', { apiKey: 'k' }).decide(request, ctxFor(fetch));
      expect(res.answers['refund']).toMatchObject({ type: 'boolean' });
      expect((res.answers['refund'] as { probability: number }).probability).toBeCloseTo(0.2);
      expect(res.answers['urgency']).toMatchObject({ probabilities: [0.1, 0.2, 0.7] });
      // The server's `score: 2` is on its 1-based scale; it must not be taken
      // as index 2. The adapter drops it and the expectation is computed.
      expect((res.answers['urgency'] as { score?: number }).score).toBeUndefined();
    });

    it('a 1-based server confident in its top level yields a valid answer, not an out-of-range score', async () => {
      const fetch = fakeFetch({
        json: {
          model: MODEL,
          answers: [
            {
              type: 'score',
              name: null,
              score: 3,
              confidence: 1,
              probabilities: [
                { value: 1, label: 'low', probability: 0 },
                { value: 2, label: 'medium', probability: 0 },
                { value: 3, label: 'high', probability: 1 },
              ],
            },
          ],
          usage: {},
        },
      });
      const client = createDecisionClient({
        providers: { oa: createOpenAIProvider('oa', { apiKey: 'k' }) },
        fetch,
        route: [{ provider: 'oa', model: MODEL }],
      });
      const d = await client.ask('x', request.questions[3]![1]);
      expect(d).toMatchObject({ type: 'score', score: 2, level: 2, label: 'high' });
    });

    it('a 0-based server keeps its own score', async () => {
      const fetch = fakeFetch({
        json: {
          model: MODEL,
          answers: [
            { type: 'predicate', name: null, probability: 0.9 },
            { type: 'refusal', name: null },
            { type: 'refusal', name: null },
            {
              type: 'score',
              name: null,
              score: 1.25,
              probabilities: [
                { value: 0, label: 'low', probability: 0.25 },
                { value: 1, label: 'medium', probability: 0.25 },
                { value: 2, label: 'high', probability: 0.5 },
              ],
            },
            { type: 'refusal', name: null },
          ],
          usage: {},
        },
      });
      const res = await createOpenAIProvider('oa', { apiKey: 'k' }).decide(request, ctxFor(fetch));
      expect(res.answers['urgency']).toMatchObject({ score: 1.25 });
    });

    it('entries with only a label do not discard the score of a 0-based server', async () => {
      const fetch = fakeFetch({
        json: {
          model: MODEL,
          answers: [
            { type: 'predicate', name: null, probability: 0.9 },
            { type: 'refusal', name: null },
            { type: 'refusal', name: null },
            {
              type: 'score',
              name: null,
              score: 1.5,
              probabilities: [
                { label: 'low', probability: 0.25 },
                { value: 1, label: 'medium', probability: 0 },
                { label: 'high', probability: 0.75 },
              ],
            },
            { type: 'refusal', name: null },
          ],
          usage: {},
        },
      });
      const res = await createOpenAIProvider('oa', { apiKey: 'k' }).decide(request, ctxFor(fetch));
      expect(res.answers['urgency']).toMatchObject({ probabilities: [0.25, 0, 0.75], score: 1.5 });
    });

    it('falls back to matching by name when the answer count differs', async () => {
      const fetch = fakeFetch({
        json: {
          model: MODEL,
          answers: [
            { type: 'refusal', name: 'b' },
            { type: 'predicate', name: 'a', probability: 0.3 },
            { type: 'predicate', name: null, probability: 0.9 },
          ],
          usage: {},
        },
      });
      const res = await createOpenAIProvider('oa', { apiKey: 'k' }).decide(
        {
          input: [{ type: 'text', text: 'x' }],
          questions: [
            ['a', { type: 'boolean', instructions: 'a' }],
            ['b', { type: 'boolean', instructions: 'b' }],
          ],
        },
        ctxFor(fetch),
      );
      expect(res.answers).toEqual({ a: { type: 'boolean', probability: 0.3 }, b: { type: 'refusal' } });
    });

    it.each([
      ['a missing answer', { answers: [{ type: 'predicate', name: 'other', probability: 0.5 }] }],
      ['a non-finite probability', { answers: [{ type: 'predicate', name: 'damaged', probability: 'high' }] }],
      ['an unknown answer type', { answers: [{ type: 'ranking', name: 'damaged' }] }],
      ['a mismatched answer type', { answers: [{ type: 'score', name: 'damaged', score: 1, probabilities: [] }] }],
      ['no answers array', { model: MODEL }],
    ])('rejects %s as invalid_response', async (_label, body) => {
      const fetch = fakeFetch({ json: body, headers: { 'x-request-id': 'req_bad' } });
      const error = await rejection(createOpenAIProvider('oa', { apiKey: 'k' }).decide(textRequest, ctxFor(fetch)));
      expect(error.code).toBe('invalid_response');
      expect(error.requestId).toBe('req_bad');
    });

    it('rejects a non-JSON 2xx body as invalid_response', async () => {
      const fetch = fakeFetch({ text: '<html>proxy</html>' });
      const error = await rejection(createOpenAIProvider('oa', { apiKey: 'k' }).decide(textRequest, ctxFor(fetch)));
      expect(error.code).toBe('invalid_response');
    });

    it('rejects a rubric boolean answer without true/false probabilities instead of inventing one', async () => {
      const fetch = fakeFetch({
        json: { model: MODEL, answers: [{ type: 'choice', name: 'r', choice: true, confidence: 1, probabilities: [] }], usage: {} },
      });
      const error = await rejection(
        createOpenAIProvider('oa', { apiKey: 'k' }).decide(
          { input: [{ type: 'text', text: 'x' }], questions: [['r', { type: 'boolean', instructions: 'r', trueDescription: 'yes' }]] },
          ctxFor(fetch),
        ),
      );
      expect(error.code).toBe('invalid_response');
    });
  });

  describe('errors', () => {
    const decideWith = (fetch: FetchLike) => createOpenAIProvider('oa', { apiKey: 'k' }).decide(textRequest, ctxFor(fetch));

    it('maps 400 invalid_request with the OpenAI error message', async () => {
      const fetch = fakeFetch({
        status: 400,
        headers: { 'x-request-id': 'req_400' },
        json: { error: { message: 'questions: too many', type: 'invalid_request_error', param: 'questions', code: null } },
      });
      const error = await rejection(decideWith(fetch));
      expect(error).toMatchObject({ code: 'invalid_request', status: 400, retryable: false, requestId: 'req_400', provider: 'oa', model: MODEL });
      expect(error.message).toContain('questions: too many');
    });

    it('maps 401 to authentication', async () => {
      const fetch = fakeFetch({ status: 401, json: { error: { message: 'Incorrect API key', type: 'invalid_request_error', code: 'invalid_api_key' } } });
      expect((await rejection(decideWith(fetch))).code).toBe('authentication');
    });

    it('maps 429 to retryable rate_limited with retry-after-ms', async () => {
      const fetch = fakeFetch({
        status: 429,
        headers: { 'retry-after-ms': '1250' },
        json: { error: { message: 'Rate limit reached', type: 'requests', code: 'rate_limit_exceeded' } },
      });
      expect(await rejection(decideWith(fetch))).toMatchObject({ code: 'rate_limited', retryable: true, retryAfterMs: 1250 });
    });

    it('maps 429 insufficient_quota to non-retryable quota_exceeded', async () => {
      const fetch = fakeFetch({
        status: 429,
        json: { error: { message: 'You exceeded your current quota', type: 'insufficient_quota', code: 'insufficient_quota' } },
      });
      expect(await rejection(decideWith(fetch))).toMatchObject({ code: 'quota_exceeded', retryable: false });
    });

    it('maps 500 to retryable server', async () => {
      const fetch = fakeFetch({ status: 500, json: { error: { message: 'boom', type: 'server_error' } } });
      expect(await rejection(decideWith(fetch))).toMatchObject({ code: 'server', retryable: true, status: 500 });
    });

    it('honours x-should-retry: false while keeping the error details', async () => {
      const fetch = fakeFetch({
        status: 503,
        headers: { 'x-should-retry': 'false', 'x-request-id': 'req_503' },
        json: { error: { message: 'overloaded', type: 'server_error' } },
      });
      expect(await rejection(decideWith(fetch))).toMatchObject({
        code: 'overloaded',
        retryable: false,
        status: 503,
        requestId: 'req_503',
        provider: 'oa',
      });
    });

    it('passes the abort signal to fetch and propagates aborts untouched', async () => {
      const controller = new AbortController();
      const fetch = fakeFetch({ json: okBody });
      controller.abort(new DOMException('stop', 'AbortError'));
      const error = await createOpenAIProvider('oa', { apiKey: 'k' })
        .decide(textRequest, ctxFor(fetch, controller.signal))
        .catch((e: unknown) => e);
      expect(fetch.calls[0]!.signal).toBe(controller.signal);
      expect(error).not.toBeInstanceOf(DecisionError);
      expect((error as Error).name).toBe('AbortError');
    });
  });
});

describe('openai provider: review regressions', () => {
  let savedKey: string | undefined;
  beforeEach(() => {
    savedKey = process.env['OPENAI_API_KEY'];
    delete process.env['OPENAI_API_KEY'];
  });
  afterEach(() => {
    if (savedKey === undefined) delete process.env['OPENAI_API_KEY'];
    else process.env['OPENAI_API_KEY'] = savedKey;
  });

  const PNG = new Uint8Array([0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a]);
  const GIF = new Uint8Array([0x47, 0x49, 0x46, 0x38, 0x39, 0x61, 0, 0]);
  const WEBP = new Uint8Array([0x52, 0x49, 0x46, 0x46, 1, 0, 0, 0, 0x57, 0x45, 0x42, 0x50]);
  const imageRequest = (part: PreparedRequest['input'][number]): PreparedRequest => ({
    ...textRequest,
    input: [{ type: 'text', text: 'look' }, part],
  });

  describe('caller headers', () => {
    it('uses a caller Authorization header verbatim: no key lookup, no missing-key error, no duplicate', async () => {
      process.env['OPENAI_API_KEY'] = 'sk-env';
      const keyFn = vi.fn(() => 'sk-fn');
      const fetch = fakeFetch({ json: okBody });
      await createOpenAIProvider('oa', { apiKey: keyFn, headers: { Authorization: 'Bearer gw-token' } }).decide(
        textRequest,
        ctxFor(fetch),
      );
      expect(fetch.calls[0]!.headers['authorization']).toBe('Bearer gw-token');
      expect(keyFn).not.toHaveBeenCalled();

      delete process.env['OPENAI_API_KEY'];
      await createOpenAIProvider('oa', { headers: { authorization: 'Bearer gw-token' } }).decide(textRequest, ctxFor(fetch));
      expect(fetch.calls[1]!.headers['authorization']).toBe('Bearer gw-token');
    });

    it('caller headers in any case replace defaults instead of being comma-joined', async () => {
      const fetch = fakeFetch({ json: okBody });
      await createOpenAIProvider('oa', {
        apiKey: 'k',
        headers: { 'Content-Type': 'application/json; charset=utf-8', Accept: 'application/x-ndjson' },
      }).decide(textRequest, ctxFor(fetch));
      expect(fetch.calls[0]!.headers['content-type']).toBe('application/json; charset=utf-8');
      expect(fetch.calls[0]!.headers['accept']).toBe('application/x-ndjson');
    });
  });

  describe('media', () => {
    it('parses data URLs case-insensitively', async () => {
      const fetch = fakeFetch({ json: okBody });
      await createOpenAIProvider('oa', { apiKey: 'k' }).decide(
        imageRequest({ type: 'image', data: 'DATA:image/png;BASE64,aGVsbG8=' }),
        ctxFor(fetch),
      );
      expect(fetch.calls[0]!.body.input[0].content[1]).toEqual({
        type: 'input_image',
        image_url: 'data:image/png;base64,aGVsbG8=',
      });
    });

    it.each([
      ['PNG', PNG, 'image/png'],
      ['GIF', GIF, 'image/gif'],
      ['WebP', WEBP, 'image/webp'],
      ['JPEG (base64 string)', '/9j/4AAQSkZJRg==', 'image/jpeg'],
    ] as const)('sniffs %s bytes when mimeType is missing', async (_name, data, mime) => {
      const fetch = fakeFetch({ json: okBody });
      await createOpenAIProvider('oa', { apiKey: 'k' }).decide(imageRequest({ type: 'image', data }), ctxFor(fetch));
      expect(fetch.calls[0]!.body.input[0].content[1].image_url).toMatch(new RegExp(`^data:${mime};base64,`));
    });

    it('rejects inline bytes of an undetectable type instead of sending application/octet-stream', async () => {
      const fetch = fakeFetch({ json: okBody });
      const error = await rejection(
        createOpenAIProvider('oa', { apiKey: 'k' }).decide(
          imageRequest({ type: 'image', data: new Uint8Array([1, 2, 3, 4]) }),
          ctxFor(fetch),
        ),
      );
      expect(error).toMatchObject({ code: 'invalid_request', retryable: false });
      expect(error.message).toContain('mimeType is required for inline media whose type cannot be detected');
      expect(fetch.calls).toHaveLength(0);
    });
  });

  describe('JSON serialisation failures', () => {
    const circular: Record<string, unknown> = { a: 1 };
    circular['self'] = circular;
    it.each([
      ['a BigInt in an input_json object', { n: 10n }],
      ['a circular input_json object', circular],
      ['a BigInt in JSON sent as text', [1n]],
    ])('%s → non-retryable invalid_request without fetching', async (_name, data) => {
      const fetch = fakeFetch({ json: okBody });
      const error = await rejection(
        createOpenAIProvider('oa', { apiKey: 'k' }).decide({ ...textRequest, input: [{ type: 'json', data }] }, ctxFor(fetch)),
      );
      expect(error).toMatchObject({ code: 'invalid_request', retryable: false });
      expect(fetch.calls).toHaveLength(0);
    });
  });

  describe("compat: 'vllm'", () => {
    it('limits to text/json and 64 questions', () => {
      const p = createOpenAIProvider('vllm', { compat: 'vllm', baseUrl: 'http://localhost:8000/v1' });
      expect(p.limits(MODEL)).toMatchObject({ maxQuestions: 64, modalities: ['text', 'json'] });
      expect(createOpenAIProvider('oa').limits(MODEL).maxQuestions).toBe(400);
    });

    it('sends JSON as input_text, never OpenAI-only fields, and does not read OPENAI_API_KEY', async () => {
      process.env['OPENAI_API_KEY'] = 'sk-real';
      const fetch = fakeFetch({ json: okBody });
      const p = createOpenAIProvider('vllm', {
        compat: 'vllm',
        baseUrl: 'http://localhost:8000/v1',
        safetyIdentifier: 'user_1',
        promptCacheKey: 'cache',
      });
      await p.decide(
        { ...textRequest, input: [{ type: 'text', text: 'Ticket' }, { type: 'json', data: { order_id: 'A-77' } }] },
        ctxFor(fetch),
      );
      const call = fetch.calls[0]!;
      expect(call.headers).not.toHaveProperty('authorization');
      expect(call.body).toEqual({
        model: MODEL,
        input: [
          {
            type: 'message',
            role: 'user',
            content: [
              { type: 'input_text', text: 'Ticket' },
              { type: 'input_text', text: '{"order_id":"A-77"}' },
            ],
          },
        ],
        questions: [{ type: 'predicate', name: 'damaged', instructions: 'Does the customer report a damaged item?' }],
      });
    });

    it('rejects images without fetching', async () => {
      const fetch = fakeFetch({ json: okBody });
      const error = await rejection(
        createOpenAIProvider('vllm', { compat: 'vllm' }).decide(
          imageRequest({ type: 'image', data: PNG, mimeType: 'image/png' }),
          ctxFor(fetch),
        ),
      );
      expect(error.code).toBe('unsupported');
      expect(fetch.calls).toHaveLength(0);
    });
  });

  describe('decoding', () => {
    const choiceRequest: PreparedRequest = {
      input: [{ type: 'text', text: 'x' }],
      questions: [['job', { type: 'choice', instructions: 'Job?', options: [{ value: 'constructor' }, { value: 'architect' }] }]],
    };
    const rubricRequest: PreparedRequest = {
      input: [{ type: 'text', text: 'x' }],
      questions: [['r', { type: 'boolean', instructions: 'r', trueDescription: 'yes' }]],
    };
    const decode = (request: PreparedRequest, answer: unknown) =>
      createOpenAIProvider('oa', { apiKey: 'k' }).decide(request, ctxFor(fakeFetch({ json: { model: MODEL, answers: [answer] } })));

    it.each([
      [
        'duplicate choice values',
        choiceRequest,
        { type: 'choice', name: 'job', probabilities: [{ value: 'architect', probability: 0.2 }, { value: 'architect', probability: 0.8 }] },
      ],
      [
        'duplicate boolean choice values',
        rubricRequest,
        { type: 'choice', name: 'r', probabilities: [{ value: true, probability: 0.2 }, { value: true, probability: 0.9 }] },
      ],
      [
        'a non-boolean value in a boolean choice',
        rubricRequest,
        { type: 'choice', name: 'r', probabilities: [{ value: 'yes', probability: 0.9 }, { value: false, probability: 0.1 }] },
      ],
      ['an unknown answer type', rubricRequest, { type: 'ranking', name: 'r' }],
    ])('rejects %s as non-retryable invalid_response', async (_name, request, answer) => {
      const error = await rejection(decode(request, answer));
      expect(error).toMatchObject({ code: 'invalid_response', retryable: false });
    });

    it.each([
      ['a non-JSON body', { text: '<html>bad gateway</html>' }],
      ['a truncated JSON body', { text: '{"model":"gpt-6-luna","answers":[{"type":"pred' }],
      ['an empty body', { text: '' }],
    ])('marks %s as retryable invalid_response', async (_name, responder) => {
      const error = await rejection(createOpenAIProvider('oa', { apiKey: 'k' }).decide(textRequest, ctxFor(fakeFetch(responder))));
      expect(error).toMatchObject({ code: 'invalid_response', retryable: true });
    });

    it('an option named like an Object.prototype key that the server omitted reads as absent', async () => {
      const res = await decode(choiceRequest, {
        type: 'choice',
        name: 'job',
        choice: 'architect',
        probabilities: [{ value: 'architect', probability: 1 }],
      });
      const answer = res.answers['job'] as { probabilities: Record<string, number> };
      expect(Object.hasOwn(answer.probabilities, 'constructor')).toBe(false);
      expect(answer.probabilities['constructor']).toBeUndefined();
      expect(answer.probabilities['architect']).toBe(1);
    });

    it('reports no usage when the usage object has no known fields', async () => {
      const res = await createOpenAIProvider('oa', { apiKey: 'k' }).decide(
        textRequest,
        ctxFor(fakeFetch({ json: { ...okBody, usage: { input_tokens_details: {} } } })),
      );
      expect(res.usage).toBeUndefined();
    });
  });
});
