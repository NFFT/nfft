/**
 * The HTTP layer shared by all adapters: request shaping, transport-failure
 * classification, body parsing, Retry-After / duration parsing and the
 * default error built for non-2xx responses.
 */
import { describe, expect, it } from 'vitest';
import { DecisionError } from '../../src/core/errors.js';
import { createDecisionClient, q } from '../../src/index.js';
import {
  appendPath,
  describeFetchError,
  firstHeader,
  httpError,
  joinUrl,
  lowercaseHeaders,
  parseDurationMs,
  redactUrl,
  retryAfterFromHeaders,
  sendJson,
  serializeJson,
  type FetchLike,
  type HttpResponse,
} from '../../src/core/http.js';
import { makeAbortError } from '../../src/core/runtime.js';
import { fakeFetch } from '../helpers/fetch.js';

const ctx = (fetch: FetchLike, signal = new AbortController().signal) => ({ fetch, signal, provider: 'gemini', model: 'g-1' });

async function rejection(promise: Promise<unknown>): Promise<unknown> {
  try {
    await promise;
  } catch (error) {
    return error;
  }
  throw new Error('expected a rejection');
}

/** A fetch whose response fails while its body is read. */
function bodyFailingFetch(error: unknown, status = 200): FetchLike {
  return async () => ({ status, headers: new Headers(), text: () => Promise.reject(error) }) as unknown as Response;
}

describe('sendJson: request', () => {
  it('posts JSON with lower-cased headers and default accept / content-type', async () => {
    const fetch = fakeFetch({ json: { ok: true } });
    await sendJson(ctx(fetch), { url: 'https://x/v1/decide', method: 'POST', headers: { 'X-Api-Key': 'k' }, body: { a: 1 } });
    expect(fetch.calls[0]).toMatchObject({
      url: 'https://x/v1/decide',
      method: 'POST',
      headers: { accept: 'application/json', 'content-type': 'application/json', 'x-api-key': 'k' },
      body: { a: 1 },
    });
  });

  it('lets the adapter override accept and content-type, whatever their spelling', async () => {
    const fetch = fakeFetch({ json: {} });
    await sendJson(ctx(fetch), {
      url: 'https://x',
      method: 'POST',
      headers: { Accept: 'application/x-ndjson', 'Content-Type': 'application/json; charset=utf-8' },
      body: {},
    });
    expect(fetch.calls[0]!.headers).toEqual({ accept: 'application/x-ndjson', 'content-type': 'application/json; charset=utf-8' });
  });

  it('sends no body and no content-type without a body', async () => {
    let init: RequestInit | undefined;
    const fetch: FetchLike = async (_url, i) => {
      init = i;
      return new Response('{}');
    };
    await sendJson(ctx(fetch), { url: 'https://x/models', method: 'GET', headers: {} });
    expect(init?.body).toBeUndefined();
    expect(init?.headers).toEqual({ accept: 'application/json' });
    expect(init?.method).toBe('GET');
  });

  it('passes the context signal to fetch', async () => {
    const controller = new AbortController();
    const fetch = fakeFetch({ json: {} });
    await sendJson(ctx(fetch, controller.signal), { url: 'https://x', method: 'GET', headers: {} });
    expect(fetch.calls[0]!.signal).toBe(controller.signal);
  });
});

describe('sendJson: response', () => {
  it('returns status, headers and the parsed JSON body without interpreting the status', async () => {
    const res = await sendJson(ctx(fakeFetch({ status: 429, json: { error: 'slow' }, headers: { 'retry-after': '2' } })), {
      url: 'https://x',
      method: 'GET',
      headers: {},
    });
    expect(res.status).toBe(429);
    expect(res.body).toEqual({ error: 'slow' });
    expect(res.headers.get('retry-after')).toBe('2');
  });

  it('returns non-JSON bodies as text and an empty body as undefined', async () => {
    const html = await sendJson(ctx(fakeFetch({ status: 502, text: '<h1>Bad Gateway</h1>' })), { url: 'https://x', method: 'GET', headers: {} });
    expect(html.body).toBe('<h1>Bad Gateway</h1>');
    const empty = await sendJson(ctx(fakeFetch({ status: 204 })), { url: 'https://x', method: 'GET', headers: {} });
    expect(empty.body).toBeUndefined();
  });
});

describe('sendJson: transport failures', () => {
  it('wraps a failed fetch as a retryable network error, without leaking a key in the URL', async () => {
    const cause = new TypeError('fetch failed');
    const error = (await rejection(
      sendJson(ctx(fakeFetch(cause)), { url: 'https://x/v1beta/decide?key=SECRET', method: 'POST', headers: {}, body: {} }),
    )) as DecisionError;
    expect(error).toBeInstanceOf(DecisionError);
    expect(error).toMatchObject({ code: 'network', retryable: true, provider: 'gemini', model: 'g-1' });
    expect(error.message).toBe('Request to https://x/v1beta/decide?key=*** failed: fetch failed');
    expect(error.cause).toBe(cause);
  });

  it('re-throws aborts untouched so the router can tell them from failures', async () => {
    const abort = makeAbortError();
    expect(await rejection(sendJson(ctx(fakeFetch(abort)), { url: 'https://x', method: 'GET', headers: {} }))).toBe(abort);

    // Any error after the signal fired is the abort surfacing, not a network failure.
    const controller = new AbortController();
    controller.abort();
    const odd = new Error('socket destroyed');
    const fetch: FetchLike = () => Promise.reject(odd);
    expect(await rejection(sendJson(ctx(fetch, controller.signal), { url: 'https://x', method: 'GET', headers: {} }))).toBe(odd);
  });

  it('wraps a failure while reading the body as a network error that keeps the status', async () => {
    const cause = new Error('socket hang up');
    const error = (await rejection(sendJson(ctx(bodyFailingFetch(cause, 503)), { url: 'https://x', method: 'GET', headers: {} }))) as DecisionError;
    expect(error).toBeInstanceOf(DecisionError);
    expect(error).toMatchObject({ code: 'network', status: 503, provider: 'gemini', model: 'g-1', retryable: true });
    expect(error.message).toBe('Reading response body failed: socket hang up');
    expect(error.cause).toBe(cause);
  });

  it('re-throws an abort while reading the body untouched', async () => {
    const abort = makeAbortError();
    expect(await rejection(sendJson(ctx(bodyFailingFetch(abort)), { url: 'https://x', method: 'GET', headers: {} }))).toBe(abort);

    const controller = new AbortController();
    controller.abort();
    const odd = new Error('terminated');
    expect(await rejection(sendJson(ctx(bodyFailingFetch(odd), controller.signal), { url: 'https://x', method: 'GET', headers: {} }))).toBe(odd);
  });
});

describe('serializeJson', () => {
  it('serialises values, and undefined as null', () => {
    expect(serializeJson({ a: [1, 'x'] }, { provider: 'p', model: 'm' })).toBe('{"a":[1,"x"]}');
    expect(serializeJson(undefined, { provider: 'p', model: 'm' })).toBe('null');
  });

  it('reports unserialisable input as a non-retryable invalid_request', () => {
    const circular: Record<string, unknown> = {};
    circular.self = circular;
    for (const value of [{ n: 1n }, circular]) {
      let error: unknown;
      try {
        serializeJson(value, { provider: 'jev', model: 'jev-1' });
      } catch (e) {
        error = e;
      }
      expect(error).toBeInstanceOf(DecisionError);
      expect(error).toMatchObject({ code: 'invalid_request', retryable: false, provider: 'jev', model: 'jev-1' });
      expect((error as DecisionError).message).toMatch(/^jev: input cannot be serialised as JSON: /);
    }
  });
});

describe('retryAfterFromHeaders', () => {
  const parse = (headers: Record<string, string>, now?: number) => retryAfterFromHeaders(new Headers(headers), now);

  it('prefers retry-after-ms when it is a valid non-negative number', () => {
    expect(parse({ 'retry-after-ms': '0', 'retry-after': '9' })).toBe(0);
    expect(parse({ 'retry-after-ms': '1500.5' })).toBe(1500.5);
  });

  it('falls back to retry-after when retry-after-ms is empty, negative or garbage', () => {
    expect(parse({ 'retry-after-ms': '', 'retry-after': '2' })).toBe(2000);
    expect(parse({ 'retry-after-ms': '-5', 'retry-after': '2' })).toBe(2000);
    expect(parse({ 'retry-after-ms': 'soon', 'retry-after': '2' })).toBe(2000);
    expect(parse({ 'retry-after-ms': 'Infinity', 'retry-after': '2' })).toBe(2000);
  });

  it('reads retry-after seconds, including 0, and ignores negative or empty values', () => {
    expect(parse({ 'retry-after': '0' })).toBe(0);
    expect(parse({ 'retry-after': '1.5' })).toBe(1500);
    expect(parse({ 'retry-after': '-1' })).toBeUndefined();
    expect(parse({ 'retry-after': '' })).toBeUndefined();
    expect(parse({ 'retry-after-ms': '' })).toBeUndefined();
  });

  it('reads an HTTP-date relative to now, never negative', () => {
    const now = Date.parse('2026-12-08T10:00:00Z');
    expect(parse({ 'retry-after': 'Tue, 08 Dec 2026 10:00:05 GMT' }, now)).toBe(5000);
    expect(parse({ 'retry-after': 'Tue, 08 Dec 2026 09:59:00 GMT' }, now)).toBe(0);
  });

  it('an ISO-8601 date (sent by some gateways) is read like an HTTP-date', () => {
    expect(parse({ 'retry-after': '2026-12-09T10:00:05Z' }, Date.parse('2026-12-09T10:00:00Z'))).toBe(5000);
  });

  it('takes plain decimals only: hex, exponents and Infinity are neither a delay nor a date', () => {
    for (const value of ['0x10', '1e3', 'Infinity', '+5', '5s', '1.']) {
      expect(parse({ 'retry-after': value }), value).toBeUndefined();
      expect(parse({ 'retry-after-ms': value, 'retry-after': '2' }), value).toBe(2000);
    }
    expect(parse({ 'retry-after': ' 3 ' })).toBe(3000);
  });
});

describe('parseDurationMs', () => {
  it.each([
    ['13s', 13_000],
    ['1.5s', 1500],
    ['1.25s', 1250],
    ['250ms', 250],
    ['2m', 120_000],
    ['0.5m', 30_000],
    ['5', 5000],
    [' 3 s ', 3000],
  ])('%j → %d ms', (text, ms) => {
    expect(parseDurationMs(text)).toBe(ms);
  });

  it('treats finite numbers as seconds', () => {
    expect(parseDurationMs(2)).toBe(2000);
    expect(parseDurationMs(0.25)).toBe(250);
  });

  it.each([['bogus'], ['x2s'], ['2s later'], ['2sx'], ['-1s'], ['1.s'], ['2h'], [''], [Number.NaN], [Infinity], [null], [undefined], [{ seconds: 2 }]])(
    'rejects %j',
    (value) => {
      expect(parseDurationMs(value)).toBeUndefined();
    },
  );
});

describe('firstHeader', () => {
  it('returns the first present, non-empty header in the given order', () => {
    const headers = new Headers({ 'request-id': 'b', 'x-empty': '' });
    expect(firstHeader(headers, ['x-request-id', 'x-empty', 'request-id'])).toBe('b');
    expect(firstHeader(new Headers({ 'x-request-id': 'a', 'request-id': 'b' }), ['x-request-id', 'request-id'])).toBe('a');
    expect(firstHeader(headers, ['x-missing'])).toBeUndefined();
  });
});

describe('httpError', () => {
  const response = (status: number, body: unknown, headers: Record<string, string> = {}): HttpResponse => ({
    status,
    headers: new Headers(headers),
    body,
  });
  const where = { provider: 'gemini', model: 'g-1' };

  it('derives the code from the status and carries the response details', () => {
    const body = { error: { message: 'slow down' } };
    const error = httpError(response(429, body, { 'retry-after': '3', 'x-request-id': 'req-9' }), where);
    expect(error).toMatchObject({ code: 'rate_limited', status: 429, provider: 'gemini', model: 'g-1', retryAfterMs: 3000, requestId: 'req-9' });
    expect(error.body).toBe(body);
    expect(error.message).toBe('gemini responded 429: {"error":{"message":"slow down"}}');
  });

  it('finds the request id under request-id too', () => {
    expect(httpError(response(500, undefined, { 'request-id': 'r-2' }), where).requestId).toBe('r-2');
    expect(httpError(response(500, undefined), where).requestId).toBeUndefined();
  });

  it('lets the adapter override code, message, provider code, Retry-After and request id', () => {
    const error = httpError(response(400, { x: 1 }, { 'retry-after': '3', 'x-request-id': 'h' }), where, {
      code: 'content_blocked',
      message: 'blocked: SAFETY',
      providerCode: 'SAFETY',
      retryAfterMs: 50,
      requestId: 'own',
    });
    expect(error).toMatchObject({ code: 'content_blocked', providerCode: 'SAFETY', retryAfterMs: 50, requestId: 'own', status: 400 });
    expect(error.message).toBe('gemini responded 400: blocked: SAFETY');
  });

  it('summarises the body: text verbatim, JSON compactly, empty explicitly, long bodies truncated at 300 chars', () => {
    const message = (body: unknown) => httpError(response(502, body), where).message;
    expect(message('<h1>Bad Gateway</h1>')).toBe('gemini responded 502: <h1>Bad Gateway</h1>');
    expect(message(undefined)).toBe('gemini responded 502: (empty body)');
    expect(message('x'.repeat(300))).toBe(`gemini responded 502: ${'x'.repeat(300)}`);
    expect(message('x'.repeat(301))).toBe(`gemini responded 502: ${'x'.repeat(300)}…`);
    expect(message({ long: 'y'.repeat(400) })).toBe(`gemini responded 502: ${`{"long":"${'y'.repeat(400)}`.slice(0, 300)}…`);
  });
});

describe('URL and header helpers', () => {
  it('redacts every credential query parameter, case-insensitively', () => {
    expect(redactUrl('https://x/a?key=K1&alt=json&API_KEY=K2&apikey=K3&token=K4')).toBe(
      'https://x/a?key=***&alt=json&API_KEY=***&apikey=***&token=***',
    );
    expect(redactUrl('https://x/a?monkey=banana')).toBe('https://x/a?monkey=banana');
  });

  it('redacts user:password and the other common credential parameters, also inside longer text', () => {
    expect(redactUrl('https://svc:hunter2@gw.example/v1?access_token=t&api-key=k&x-goog-api-key=g&sig=s&tokens=5')).toBe(
      'https://***@gw.example/v1?access_token=***&api-key=***&x-goog-api-key=***&sig=***&tokens=5',
    );
    expect(redactUrl('cannot be constructed from a URL that includes credentials: http://u:p@h/x?keyword=a')).toBe(
      'cannot be constructed from a URL that includes credentials: http://***@h/x?keyword=a',
    );
    // An @ after the path is not user info.
    expect(redactUrl('https://h/users/@me?q=a@b')).toBe('https://h/users/@me?q=a@b');
    // User info runs to the last @ of the authority; fragments and *_secret / *-signature count too.
    expect(redactUrl('http://user:p@ssw0rd@host/x')).toBe('http://***@host/x');
    expect(redactUrl('https://h/cb#access_token=t&state=s')).toBe('https://h/cb#access_token=***&state=s');
    expect(redactUrl('https://h/x?client_secret=s&X-Amz-Signature=abc&secretary=ok')).toBe(
      'https://h/x?client_secret=***&X-Amz-Signature=***&secretary=ok',
    );
  });

  it('joins base and path with exactly one slash', () => {
    expect(joinUrl('https://x/v1', 'decide')).toBe('https://x/v1/decide');
    expect(joinUrl('https://x/v1//', '//decide')).toBe('https://x/v1/decide');
    // A base that already ends with (part of) the endpoint path does not repeat it.
    expect(joinUrl('http://h:11434/v1/systemone', '/v1/systemone')).toBe('http://h:11434/v1/systemone');
    expect(joinUrl('http://h:11434/v1/systemone/', '/v1/systemone')).toBe('http://h:11434/v1/systemone');
    expect(joinUrl('http://h:11434/v1', '/v1/systemone')).toBe('http://h:11434/v1/systemone');
    expect(joinUrl('https://api.openai.com/v1/decisions', '/decisions')).toBe('https://api.openai.com/v1/decisions');
    expect(joinUrl('https://openrouter.ai/api', '/v1/systemone')).toBe('https://openrouter.ai/api/v1/systemone');
    // Only whole segments overlap, and the host never counts.
    expect(joinUrl('http://h/v10', '/v1/systemone')).toBe('http://h/v10/v1/systemone');
    expect(joinUrl('http://v1', '/v1/systemone')).toBe('http://v1/v1/systemone');
  });

  it('puts the path before a query or fragment in the base, which is kept', () => {
    expect(joinUrl('https://gw/openai?api-version=2025-01-01', '/decisions')).toBe('https://gw/openai/decisions?api-version=2025-01-01');
    expect(joinUrl('https://gw/v1/?k=1', '/v1/systemone')).toBe('https://gw/v1/systemone?k=1');
    expect(joinUrl('https://gw/v1/decisions?k=1', '/decisions')).toBe('https://gw/v1/decisions?k=1');
    expect(joinUrl('http://h:11434#x', '/v1/systemone')).toBe('http://h:11434/v1/systemone#x');
    // Segments inside the query never count as overlap.
    expect(joinUrl('https://gw/a?next=/v1', '/v1/systemone')).toBe('https://gw/a/v1/systemone?next=/v1');
    expect(appendPath('https://gw/v1?k=1', '/v1/systemone')).toBe('https://gw/v1/v1/systemone?k=1');
  });

  it('lower-cases header names; a later spelling of the same name wins', () => {
    expect(lowercaseHeaders({ 'X-Key': 'a', 'x-key': 'b', Accept: 'c' })).toEqual({ 'x-key': 'b', accept: 'c' });
    expect(lowercaseHeaders(undefined)).toEqual({});
  });
});

describe('network errors name their root cause', () => {
  it('appends the cause chain that fetch hides behind "fetch failed"', () => {
    const refused = Object.assign(new Error('connect ECONNREFUSED 127.0.0.1:59999'), { code: 'ECONNREFUSED' });
    expect(describeFetchError(new TypeError('fetch failed', { cause: refused }))).toBe('fetch failed (connect ECONNREFUSED 127.0.0.1:59999)');
    expect(describeFetchError(new TypeError('fetch failed', { cause: { code: 'ENOTFOUND' } }))).toBe('fetch failed (ENOTFOUND)');
    const nested = new Error('outer', { cause: new Error('middle', { cause: new Error('root') }) });
    expect(describeFetchError(nested)).toBe('outer (middle: root)');
    expect(describeFetchError(new Error('timeout: boom', { cause: new Error('boom') }))).toBe('timeout: boom');
    expect(describeFetchError('plain')).toBe('plain');
  });

  it('a client call against a refused port says so in the error message', async () => {
    const refused = Object.assign(new Error('connect ECONNREFUSED 127.0.0.1:59999'), { code: 'ECONNREFUSED' });
    const client = createDecisionClient({
      providers: { local: { type: 'ollama', defaultModel: 'm' } },
      retry: { maxRetries: 0 },
      fetch: async () => {
        throw new TypeError('fetch failed', { cause: refused });
      },
    });
    const error = await client.decide({ input: 'x', questions: { a: q.boolean('?') } }).catch((e: DecisionError) => e);
    expect(error.attempts[0]!.error!.message).toBe(
      'Request to http://localhost:11434/v1/systemone failed: fetch failed (connect ECONNREFUSED 127.0.0.1:59999)',
    );
  });
});
