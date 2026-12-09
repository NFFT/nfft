import { afterEach, describe, expect, it, vi } from 'vitest';
import { DecisionError } from '../../src/core/errors.js';
import type { HttpResponse } from '../../src/core/http.js';
import {
  buildHeaders,
  bytesToBase64,
  errorFromResponse,
  finiteNumber,
  inlineMedia,
  invalidRequest,
  invalidResponse,
  isRecord,
  isTransientBody,
  labelWithDescription,
  mergeLimits,
  missingKeyError,
  parseDataUrl,
  parseErrorBody,
  readEnv,
  resolveKey,
  sniffImageMime,
  tokenCount,
  wireIds,
} from '../../src/providers/shared.js';
import type { ProviderLimits } from '../../src/providers/types.js';

const ENV = 'DECISIONKIT_SHARED_TEST_KEY';
const ENV2 = 'DECISIONKIT_SHARED_TEST_KEY_2';
afterEach(() => vi.unstubAllEnvs());

/** Runs `fn` with a global temporarily removed (e.g. a browser/edge runtime without `process` or `Buffer`). */
function without<T>(name: 'process' | 'Buffer', fn: () => T): T {
  const g = globalThis as Record<string, unknown>;
  const saved = g[name];
  g[name] = undefined;
  try {
    return fn();
  } finally {
    g[name] = saved;
  }
}

describe('environment and keys', () => {
  it('readEnv trims values and treats blank values as unset', () => {
    vi.stubEnv(ENV, '  sk-padded \n');
    expect(readEnv(ENV)).toBe('sk-padded');
    vi.stubEnv(ENV, '   ');
    expect(readEnv(ENV)).toBeUndefined();
    expect(readEnv('DECISIONKIT_SURELY_UNSET_VAR')).toBeUndefined();
  });

  it('readEnv works without a Node `process` (browser / edge runtimes)', () => {
    vi.stubEnv(ENV, 'sk');
    expect(without('process', () => readEnv(ENV))).toBeUndefined();
    const g = globalThis as Record<string, unknown>;
    const saved = g['process'];
    g['process'] = {};
    try {
      expect(readEnv(ENV)).toBeUndefined();
    } finally {
      g['process'] = saved;
    }
  });

  it('resolveKey: an explicit string wins, an empty string falls back to the env vars in order', async () => {
    vi.stubEnv(ENV2, 'env-second');
    expect(await resolveKey('explicit', [ENV, ENV2])).toBe('explicit');
    expect(await resolveKey('', [ENV, ENV2])).toBe('env-second');
    expect(await resolveKey(undefined, [ENV, ENV2])).toBe('env-second');
    vi.stubEnv(ENV, 'env-first');
    expect(await resolveKey(undefined, [ENV, ENV2])).toBe('env-first');
    expect(await resolveKey(undefined, [])).toBeUndefined();
  });

  it('resolveKey: a key function is authoritative; an empty or missing result means no key (env not consulted)', async () => {
    vi.stubEnv(ENV, 'env-key');
    expect(await resolveKey(async () => 'fn-key', [ENV])).toBe('fn-key');
    expect(await resolveKey(() => '', [ENV])).toBeUndefined();
    expect(await resolveKey(() => undefined, [ENV])).toBeUndefined();
  });

  it('missingKeyError names the env vars to set, and only mentions env vars when there are some', () => {
    const withEnv = missingKeyError('jev', 'jev-latest', ['TYPESAFE_API_KEY', 'OTHER_KEY']);
    expect(withEnv).toMatchObject({ code: 'authentication', retryable: false, provider: 'jev', model: 'jev-latest' });
    expect(withEnv.message).toBe(
      'No API key configured for provider "jev". Set `apiKey` in its config or the TYPESAFE_API_KEY / OTHER_KEY environment variable.',
    );
    expect(missingKeyError('local', 'm', []).message).toBe('No API key configured for provider "local". Set `apiKey` in its config.');
  });
});

describe('buildHeaders', () => {
  const ctx = { provider: 'p', model: 'm' };

  it('a key function that throws is an authentication error naming the provider, not a network error', async () => {
    const vaultDown = new Error('vault unreachable');
    const failing = buildHeaders(ctx, {}, undefined, {
      header: 'authorization',
      source: async () => {
        throw vaultDown;
      },
      envNames: [],
      required: true,
    });
    await expect(failing).rejects.toMatchObject({
      code: 'authentication',
      retryable: false,
      provider: 'p',
      model: 'm',
      cause: vaultDown,
      message: 'The `apiKey` function of provider "p" threw: vault unreachable',
    });
    // A DecisionError from the function is passed through as is.
    const own = new DecisionError({ code: 'rate_limited', message: 'token service busy', retryable: true });
    await expect(
      buildHeaders(ctx, {}, undefined, { header: 'authorization', source: () => Promise.reject(own), envNames: [], required: true }),
    ).rejects.toBe(own);
  });

  it('a required key function that returns nothing says so, instead of pointing at the environment', async () => {
    const empty = buildHeaders(ctx, {}, undefined, {
      header: 'authorization',
      source: () => undefined,
      envNames: ['TYPESAFE_API_KEY'],
      required: true,
    });
    await expect(empty).rejects.toMatchObject({
      code: 'authentication',
      message: 'The `apiKey` function of provider "p" returned no key (environment variables are not consulted when a key function is set).',
    });
    // Not required: no header, no error.
    expect(
      await buildHeaders(ctx, {}, undefined, { header: 'authorization', source: async () => '', envNames: [], required: false }),
    ).toEqual({});
  });

  it('puts the formatted key under the lower-cased auth header; caller headers are lower-cased and win', async () => {
    const headers = await buildHeaders(ctx, { 'X-Base': 'b', Accept: 'x' }, { 'X-Trace': 't', ACCEPT: 'y' }, {
      header: 'X-Goog-Api-Key',
      source: 'k1',
      envNames: [],
      required: true,
    });
    expect(headers).toStrictEqual({ 'x-base': 'b', accept: 'y', 'x-goog-api-key': 'k1', 'x-trace': 't' });

    const bearer = await buildHeaders(ctx, {}, undefined, {
      header: 'Authorization',
      format: (k) => `Bearer ${k}`,
      source: 'k2',
      envNames: [],
      required: true,
    });
    expect(bearer).toStrictEqual({ authorization: 'Bearer k2' });
  });

  it('omits the auth header when the key is optional and absent, and throws authentication when required', async () => {
    const spec = { header: 'authorization', source: undefined, envNames: [ENV] } as const;
    expect(await buildHeaders(ctx, {}, undefined, { ...spec, required: false })).toStrictEqual({});
    const error = await buildHeaders(ctx, {}, undefined, { ...spec, required: true }).catch((e: unknown) => e);
    expect(error).toBeInstanceOf(DecisionError);
    expect(error).toMatchObject({ code: 'authentication', provider: 'p', model: 'm' });
    expect((error as Error).message).toContain(ENV);
  });

  it('a caller credential header (any listed name, any case) suppresses key resolution entirely', async () => {
    const source = vi.fn(() => 'never');
    const headers = await buildHeaders(ctx, {}, { Authorization: 'Bearer caller' }, {
      header: 'x-goog-api-key',
      callerAuthHeaders: ['x-goog-api-key', 'Authorization'],
      source,
      envNames: [],
      required: true,
    });
    expect(headers).toStrictEqual({ authorization: 'Bearer caller' });
    expect(source).not.toHaveBeenCalled();
  });
});

describe('media helpers', () => {
  it('parseDataUrl lower-cases and trims the MIME type, keeps parameters out of it, and rejects non-base64 URLs', () => {
    expect(parseDataUrl('data: Image/PNG ;base64,iVBO')).toEqual({ mimeType: 'image/png', base64: 'iVBO' });
    expect(parseDataUrl('data:image/jpeg;name=a.jpg;base64,/9j/')).toEqual({ mimeType: 'image/jpeg', base64: '/9j/' });
    expect(parseDataUrl('data:;base64,AAAA')).toEqual({ mimeType: undefined, base64: 'AAAA' });
    expect(parseDataUrl('data:text/plain,hello')).toBeUndefined();
    expect(parseDataUrl('https://example.com/a.png')).toBeUndefined();
  });

  it('sniffImageMime recognises PNG/JPEG/GIF/WebP signatures only', () => {
    expect(sniffImageMime(new Uint8Array([0x89, 0x50, 0x4e, 0x47]))).toBe('image/png');
    expect(sniffImageMime(new Uint8Array([0xff, 0xd8, 0xff, 0xe0]))).toBe('image/jpeg');
    expect(sniffImageMime(new Uint8Array([0x47, 0x49, 0x46, 0x38, 0x37, 0x61]))).toBe('image/gif');
    const riff = (tag: number[]) => new Uint8Array([0x52, 0x49, 0x46, 0x46, 0, 0, 0, 0, ...tag]);
    expect(sniffImageMime(riff([0x57, 0x45, 0x42, 0x50]))).toBe('image/webp');
    // A WAV file is also RIFF, but not an image.
    expect(sniffImageMime(riff([0x57, 0x41, 0x56, 0x45]))).toBeUndefined();
    expect(sniffImageMime(new Uint8Array([0x89, 0x50]))).toBeUndefined();
  });

  it('bytesToBase64 produces the same output without Buffer (btoa path), across chunk boundaries', () => {
    const bytes = Uint8Array.from({ length: 0x8000 * 2 + 5 }, (_, i) => (i * 31) % 256);
    const expected = Buffer.from(bytes).toString('base64');
    expect(bytesToBase64(bytes)).toBe(expected);
    expect(without('Buffer', () => bytesToBase64(bytes))).toBe(expected);
    expect(without('Buffer', () => bytesToBase64(new Uint8Array([104, 105])))).toBe('aGk=');
    expect(without('Buffer', () => bytesToBase64(new Uint8Array()))).toBe('');
  });

  it('inlineMedia: explicit mimeType > data-URL type > sniffed image type', () => {
    const png = new Uint8Array([0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a]);
    expect(inlineMedia({ type: 'image', data: png })).toEqual({ base64: 'iVBORw0KGgo=', mimeType: 'image/png' });
    expect(inlineMedia({ type: 'image', data: png, mimeType: 'image/x-custom' })?.mimeType).toBe('image/x-custom');
    expect(inlineMedia({ type: 'image', data: 'data:image/gif;base64,R0lGODlh', mimeType: 'image/png' })).toEqual({
      base64: 'R0lGODlh',
      mimeType: 'image/png',
    });
    expect(inlineMedia({ type: 'image', url: 'data:image/gif;base64,R0lGODlh' })).toEqual({
      base64: 'R0lGODlh',
      mimeType: 'image/gif',
    });
    // A remote URL is not inline media.
    expect(inlineMedia({ type: 'image', url: 'https://example.com/a.png' })).toBeUndefined();
    expect(inlineMedia({ type: 'image' })).toBeUndefined();
  });

  it('inlineMedia sniffs base64 heads: whitespace, URL-safe alphabet and short unpadded payloads', () => {
    expect(inlineMedia({ type: 'image', data: 'iVBO\nRw0K\nGgo=' })?.mimeType).toBe('image/png');
    expect(inlineMedia({ type: 'image', data: '_9j_4AAQSkZJRg' })?.mimeType).toBe('image/jpeg');
    expect(inlineMedia({ type: 'image', data: 'UklGRg--AABXRUJQ' })?.mimeType).toBe('image/webp');
    expect(inlineMedia({ type: 'image', data: '/9j/4' })?.mimeType).toBe('image/jpeg');
    expect(inlineMedia({ type: 'image', data: 'not base64 at all!' })?.mimeType).toBeUndefined();
    expect(inlineMedia({ type: 'image', url: 'data:;base64,R0lGODlh' })?.mimeType).toBe('image/gif');
  });

  it('inlineMedia never guesses a MIME type for non-image media, even from image-like bytes', () => {
    const png = new Uint8Array([0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a]);
    expect(inlineMedia({ type: 'audio', data: png })).toEqual({ base64: 'iVBORw0KGgo=', mimeType: undefined });
    expect(inlineMedia({ type: 'document', data: 'iVBORw0KGgo=' })).toEqual({ base64: 'iVBORw0KGgo=', mimeType: undefined });
  });

  it('labelWithDescription joins only a non-empty description', () => {
    expect(labelWithDescription('high', 'same day')).toBe('high: same day');
    expect(labelWithDescription('high', '')).toBe('high');
    expect(labelWithDescription('high', undefined)).toBe('high');
  });
});

describe('parseErrorBody', () => {
  it.each([
    ['a plain-text body (trimmed)', '  Bad Gateway \n', { message: 'Bad Gateway' }],
    ['a blank text body', '   ', {}],
    ['a non-object body', 42, {}],
    ['null', null, {}],
    ['an empty array', [], {}],
    ['Ollama {error: string}', { error: 'model "x" not found' }, { message: 'model "x" not found' }],
    [
      'Ollaya {error, code, detail}: error wins over detail',
      { error: 'state is required', code: 'INVALID_REQUEST', detail: [{ loc: ['body', 'state'], msg: 'Field required' }] },
      { message: 'state is required', providerCode: 'INVALID_REQUEST' },
    ],
    ['a non-string top-level code is ignored', { error: 'boom', code: 500 }, { message: 'boom' }],
    [
      'OpenAI {error: {message, type, code}} combines type and code',
      { error: { message: 'Rate limit reached', type: 'requests', code: 'rate_limit_exceeded', param: null } },
      { message: 'Rate limit reached', providerCode: 'requests:rate_limit_exceeded' },
    ],
    [
      'OpenAI with a null code keeps the type',
      { error: { message: 'bad', type: 'invalid_request_error', param: 'questions', code: null } },
      { message: 'bad', providerCode: 'invalid_request_error' },
    ],
    [
      'Google {error: {code: int, status}} uses the status',
      { error: { code: 400, message: 'Bad', status: 'INVALID_ARGUMENT' } },
      { message: 'Bad', providerCode: 'INVALID_ARGUMENT' },
    ],
    [
      'llama.cpp {error: {code: int, type}} uses the type',
      { error: { code: 501, message: 'not a decision model', type: 'not_supported_error' } },
      { message: 'not a decision model', providerCode: 'not_supported_error' },
    ],
    ['a string-only error code', { error: { code: 'model_not_found' } }, { providerCode: 'model_not_found' }],
    ['a numeric-only error code', { error: { code: 404 } }, { providerCode: '404' }],
    ['FastAPI {detail: string}', { detail: 'Not authenticated' }, { message: 'Not authenticated' }],
    [
      'TypeSafe {detail: {error_type, message}}',
      { detail: { error_type: 'api_usage_error', message: 'Unknown model: x' } },
      { message: 'Unknown model: x', providerCode: 'api_usage_error' },
    ],
    [
      'FastAPI validation list (body prefix dropped from loc)',
      {
        detail: [
          { loc: ['body', 'questions', 'q', 'criteria'], msg: 'List should have at least 2 items', type: 'too_short' },
          { loc: ['body'], msg: 'Extra inputs are not permitted' },
          { msg: 'no loc' },
          'raw entry',
        ],
      },
      {
        message: 'questions.q.criteria: List should have at least 2 items; Extra inputs are not permitted; no loc; raw entry',
        providerCode: 'validation_error',
      },
    ],
    [
      'a validation list keeps an existing provider code',
      { error: { code: 'E42' }, detail: [{ loc: ['body', 'x'], msg: 'bad' }] },
      { message: 'x: bad', providerCode: 'E42' },
    ],
    ['a top-level {message}', { message: 'Unauthorized' }, { message: 'Unauthorized' }],
    ['an error message wins over a top-level message', { error: { message: 'inner' }, message: 'outer' }, { message: 'inner' }],
    ['a non-string error message falls back to the top-level message', { error: { message: 7 }, message: 'outer' }, { message: 'outer' }],
    ['a non-string top-level message is ignored', { message: 7 }, {}],
    [
      'an array-wrapped Google envelope',
      [{ error: { code: 429, message: 'slow down', status: 'RESOURCE_EXHAUSTED' } }],
      { message: 'slow down', providerCode: 'RESOURCE_EXHAUSTED' },
    ],
  ])('%s', (_name, body, expected) => {
    expect(parseErrorBody(body)).toStrictEqual(expected);
  });

  it('caps a long text body at 500 characters', () => {
    expect(parseErrorBody(`  ${'x'.repeat(600)}`)).toStrictEqual({ message: 'x'.repeat(500) });
  });

  it('reads google.rpc.RetryInfo delays and ignores other or malformed details', () => {
    const body = (details: unknown[]) => ({ error: { code: 429, message: 'm', status: 'RESOURCE_EXHAUSTED', details } });
    expect(
      parseErrorBody(
        body([
          null,
          'junk',
          { '@type': 42, retryDelay: '9s' },
          { '@type': 'type.googleapis.com/google.rpc.RetryInfo', retryDelay: '1.5s' },
          { '@type': 'type.googleapis.com/google.rpc.QuotaFailure', retryDelay: '8s' },
        ]),
      ).retryAfterMs,
    ).toBe(1500);
    expect(parseErrorBody(body([{ '@type': 'type.googleapis.com/google.rpc.RetryInfo', retryDelay: 'soon' }]))).toStrictEqual({
      message: 'm',
      providerCode: 'RESOURCE_EXHAUSTED',
    });
    expect(parseErrorBody(body([{ '@type': 'type.googleapis.com/google.rpc.ErrorInfo', reason: 'X' }])).retryAfterMs).toBeUndefined();
  });
});

describe('errorFromResponse', () => {
  const res = (status: number, body: unknown, headers: Record<string, string> = {}): HttpResponse => ({
    status,
    headers: new Headers(headers),
    body,
  });
  const ctx = { provider: 'p', model: 'm' };

  it('carries status, parsed message, provider code and raw body', () => {
    const body = { error: { message: 'Too many options', type: 'invalid_request_error' } };
    const error = errorFromResponse(res(400, body), ctx);
    expect(error).toMatchObject({
      code: 'invalid_request',
      status: 400,
      provider: 'p',
      model: 'm',
      providerCode: 'invalid_request_error',
      retryable: false,
      body,
    });
    expect(error.message).toBe('p responded 400: Too many options');
  });

  it('reads the request id from x-request-id or request-id by default, or from the given headers', () => {
    expect(errorFromResponse(res(500, {}, { 'request-id': 'r-1' }), ctx).requestId).toBe('r-1');
    expect(errorFromResponse(res(500, {}, { 'x-request-id': 'r-x', 'request-id': 'r-1' }), ctx).requestId).toBe('r-x');
    expect(
      errorFromResponse(res(500, {}, { 'x-typesafe-request-id': 'req_ts', 'x-request-id': 'r-x' }), {
        ...ctx,
        requestIdHeaders: ['x-typesafe-request-id', 'x-request-id'],
      }).requestId,
    ).toBe('req_ts');
  });

  it('prefers a Retry-After header over a RetryInfo delay in the body', () => {
    const body = { error: { code: 429, status: 'RESOURCE_EXHAUSTED', details: [{ '@type': 'google.rpc.RetryInfo', retryDelay: '30s' }] } };
    expect(errorFromResponse(res(429, body, { 'retry-after': '2' }), ctx).retryAfterMs).toBe(2000);
    expect(errorFromResponse(res(429, body), ctx).retryAfterMs).toBe(30000);
  });

  it('classifies only an explicit insufficient_quota 429 without retry advice as quota_exceeded', () => {
    const quota = { error: { message: 'You exceeded your current quota', type: 'insufficient_quota', code: 'insufficient_quota' } };
    expect(errorFromResponse(res(429, quota), ctx)).toMatchObject({ code: 'quota_exceeded', retryable: false });
    // The marker may be only in the message.
    expect(
      errorFromResponse(res(429, { error: { message: 'insufficient_quota: add credits', type: 'requests' } }), ctx).code,
    ).toBe('quota_exceeded');
    // Same text on another status keeps the status mapping.
    expect(errorFromResponse(res(403, quota), ctx).code).toBe('permission');
    // Server retry advice in the body wins.
    const withRetry = { error: { ...quota.error, details: [{ '@type': 'google.rpc.RetryInfo', retryDelay: '5s' }] } };
    expect(errorFromResponse(res(429, withRetry), ctx)).toMatchObject({ code: 'rate_limited', retryable: true, retryAfterMs: 5000 });
    // So does a Retry-After header (the same for every provider).
    expect(errorFromResponse(res(429, quota, { 'retry-after': '20' }), ctx)).toMatchObject({
      code: 'rate_limited',
      retryable: true,
      retryAfterMs: 20000,
    });
    // Google's ordinary 429 wording mentions billing but is a rate limit.
    expect(
      errorFromResponse(res(429, { error: { code: 429, message: 'check your plan and billing details', status: 'RESOURCE_EXHAUSTED' } }), ctx)
        .code,
    ).toBe('rate_limited');
  });
});

describe('response helpers', () => {
  it('invalidResponse prefixes the provider, keeps body and request id, and is non-retryable unless told otherwise', () => {
    const error = invalidResponse('p', 'm', 'no answers', { body: { a: 1 }, requestId: 'req-1' });
    expect(error).toMatchObject({ code: 'invalid_response', message: 'p: no answers', provider: 'p', model: 'm', requestId: 'req-1', retryable: false });
    expect(error.body).toEqual({ a: 1 });
    expect(invalidResponse('p', 'm', 'x', { retryable: true }).retryable).toBe(true);
    const bare = invalidResponse('p', 'm', 'x');
    expect(bare.body).toBeUndefined();
    expect(bare.requestId).toBeUndefined();
  });

  it('invalidRequest is a non-retryable invalid_request prefixed with the provider', () => {
    expect(invalidRequest('p', 'm', 'bad part')).toMatchObject({
      code: 'invalid_request',
      message: 'p: bad part',
      retryable: false,
      provider: 'p',
      model: 'm',
    });
  });

  it('isTransientBody: only an empty or non-JSON (text) body is transient', () => {
    expect(isTransientBody(undefined)).toBe(true);
    expect(isTransientBody('<html>')).toBe(true);
    expect(isTransientBody(null)).toBe(false);
    expect(isTransientBody({})).toBe(false);
    expect(isTransientBody([])).toBe(false);
  });

  it('isRecord accepts plain objects only', () => {
    expect(isRecord({})).toBe(true);
    expect(isRecord([])).toBe(false);
    expect(isRecord(null)).toBe(false);
    expect(isRecord('x')).toBe(false);
  });

  it('finiteNumber and tokenCount reject non-numbers, NaN and infinities; tokenCount also negatives', () => {
    for (const bad of ['1', null, undefined, Number.NaN, Number.POSITIVE_INFINITY, Number.NEGATIVE_INFINITY]) {
      expect(finiteNumber(bad)).toBeUndefined();
      expect(tokenCount(bad)).toBeUndefined();
    }
    expect(finiteNumber(-0.5)).toBe(-0.5);
    expect(tokenCount(-1)).toBeUndefined();
    expect(tokenCount(0)).toBe(0);
    expect(tokenCount(12)).toBe(12);
  });

  it('mergeLimits overrides field-wise and ignores explicitly undefined fields', () => {
    const base: ProviderLimits = {
      maxQuestions: 10,
      minChoiceOptions: 2,
      maxChoiceOptions: 26,
      minScoreLevels: 2,
      maxScoreLevels: 10,
      modalities: ['text'],
      mediaUrls: false,
    };
    // A copy even without overrides: each provider owns (and may mutate) its limits.
    expect(mergeLimits(base, undefined)).toStrictEqual(base);
    expect(mergeLimits(base, undefined)).not.toBe(base);
    const merged = mergeLimits(base, { maxChoiceOptions: 255, maxQuestions: undefined } as unknown as Partial<ProviderLimits>);
    expect(merged).toStrictEqual({ ...base, maxChoiceOptions: 255 });
    expect(base.maxChoiceOptions).toBe(26);
  });
});

describe('wireIds', () => {
  it('keeps safe ids verbatim and sanitises unsafe ones readably, both ways', () => {
    const ids = ['q0', 'is.billing?', 'is_billing', 'tone/1', 'topics[0]', 'ok_id-1', 'x'.repeat(65), 'y'.repeat(64), '??', '¿qué?'];
    const { toWire, fromWire } = wireIds(ids);
    expect([...toWire]).toEqual([
      ['q0', 'q0'],
      ['is.billing?', 'is_billing_2'], // the safe 'is_billing' later in the list keeps its id
      ['is_billing', 'is_billing'],
      ['tone/1', 'tone_1'],
      ['topics[0]', 'topics_0'],
      ['ok_id-1', 'ok_id-1'],
      ['x'.repeat(65), 'x'.repeat(56)],
      ['y'.repeat(64), 'y'.repeat(64)],
      ['??', 'q1'], // nothing readable left: q<n>, skipping the taken q0
      ['¿qué?', 'qu'],
    ]);
    for (const [id, wire] of toWire) {
      expect(fromWire.get(wire)).toBe(id);
      expect(wire).toMatch(/^[A-Za-z0-9_-]{1,64}$/);
    }
    expect(fromWire.size).toBe(ids.length);
  });

  it('avoids a safe id that appears later in the list', () => {
    const { toWire } = wireIds(['a b', 'a_b', '!', 'q0']);
    expect(toWire.get('a b')).toBe('a_b_2');
    expect(toWire.get('a_b')).toBe('a_b');
    expect(toWire.get('!')).toBe('q1');
    expect(toWire.get('q0')).toBe('q0');
  });

  it('leaves room for a collision suffix within 64 characters', () => {
    const long = 'a'.repeat(70);
    const { toWire } = wireIds([`${long}.`, `${long} `, `${long}?`]);
    expect([...toWire.values()]).toEqual(['a'.repeat(56), `${'a'.repeat(56)}_2`, `${'a'.repeat(56)}_3`]);
  });

  it('property: always a one-to-one mapping onto safe ids that keeps safe ids', () => {
    let seed = 11; // mulberry32
    const rand = (n: number) => {
      seed = (seed + 0x6d2b79f5) | 0;
      let t = Math.imul(seed ^ (seed >>> 15), 1 | seed);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) % n;
    };
    // Few characters, so sanitised ids collide with each other and with safe ones.
    const alphabet = ['a', 'b', '_', '-', '.', ' ', '[', '0', '2', 'q', 'é'];
    for (let run = 0; run < 2000; run++) {
      const ids = new Set<string>();
      const count = 1 + rand(10);
      while (ids.size < count) {
        const len = rand(4) === 0 ? 50 + rand(30) : 1 + rand(6);
        ids.add(Array.from({ length: len }, () => alphabet[rand(alphabet.length)]).join(''));
      }
      const list = [...ids];
      const { toWire, fromWire } = wireIds(list);
      const context = JSON.stringify(list);
      expect(fromWire.size, context).toBe(list.length);
      for (const id of list) {
        const wire = toWire.get(id)!;
        expect(wire, context).toMatch(/^[A-Za-z0-9_-]{1,64}$/);
        expect(fromWire.get(wire), context).toBe(id);
        if (/^[A-Za-z0-9_-]{1,64}$/.test(id)) expect(wire, context).toBe(id);
      }
    }
  });
});
