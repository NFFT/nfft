// Found in review: how odd responses and local failures are classified. A 501
// was retried as `server`; credentials in a URL reached network error
// messages; a key that is not a valid header value was a retryable `network`
// error that quoted the key; a 200 carrying an error object lost the
// provider's message and was retried.
import { describe, expect, it } from 'vitest';
import { createDecisionClient, q, type AllTargetsFailedError, type DecisionError } from '../../src/index.js';
import { createGeminiProvider } from '../../src/providers/gemini.js';
import { createOpenAIProvider } from '../../src/providers/openai.js';
import { createSystemOneProvider } from '../../src/providers/systemone.js';
import type { DecisionProvider, PreparedRequest, ProviderCallContext } from '../../src/providers/types.js';
import type { FetchLike } from '../../src/core/http.js';
import { fakeFetch } from '../helpers/fetch.js';

const request: PreparedRequest = { input: [{ type: 'text', text: 'hi' }], questions: [['q', { type: 'boolean', instructions: 'x' }]] };
const ctx = (fetch: FetchLike): ProviderCallContext => ({ model: 'm', signal: new AbortController().signal, fetch, attempt: 1, now: () => 0 });
const caught = (p: Promise<unknown>) =>
  p.then(
    () => {
      throw new Error('resolved');
    },
    (e: DecisionError) => e,
  );

const adapters: Array<[string, (options: { apiKey?: string; baseUrl?: string; headers?: Record<string, string> }) => DecisionProvider]> = [
  ['openai', (o) => createOpenAIProvider('p', { apiKey: 'k', ...o })],
  ['gemini', (o) => createGeminiProvider('p', { apiKey: 'k', ...o })],
  ['jev', (o) => createSystemOneProvider('p', { preset: 'jev', apiKey: 'k', ...o })],
];

describe('501 Not Implemented is unsupported, not a retryable server error', () => {
  it("compat 'vllm': a model without a decision read strategy fails once and moves on", async () => {
    const fetch = fakeFetch({ status: 501, json: { error: { message: 'Model has no decision read strategy', type: 'NotImplementedError', code: 501 } } });
    const client = createDecisionClient({
      providers: { local: { type: 'openai', baseUrl: 'http://localhost:8000/v1', compat: 'vllm', defaultModel: 'llama' } },
      route: ['local'],
      retry: { maxRetries: 2, initialDelayMs: 0, maxDelayMs: 0 },
      fetch,
    });
    const error = (await caught(client.decide({ input: 'x', questions: { a: q.boolean('A?') } }))) as AllTargetsFailedError;
    expect(error.lastError?.code).toBe('unsupported');
    expect(error.lastError?.message).toContain('Model has no decision read strategy');
    expect(fetch.calls).toHaveLength(1);
  });

  it.each(adapters)('%s: 501 → unsupported, not retryable', async (_name, make) => {
    const error = await caught(make({}).decide(request, ctx(fakeFetch({ status: 501, json: { error: { message: 'nope' } } }))));
    expect([error.code, error.retryable, error.status]).toEqual(['unsupported', false, 501]);
  });
});

describe('credentials in a baseUrl never reach error messages', () => {
  const dns = () =>
    Object.assign(new TypeError('fetch failed'), { cause: Object.assign(new Error('getaddrinfo ENOTFOUND gw.example'), { code: 'ENOTFOUND' }) });

  it.each(adapters)('%s', async (_name, make) => {
    for (const baseUrl of ['https://svc:hunter2@gw.example/v1', 'https://gw.example/v1?access_token=hunter2', 'https://gw.example/v1?api-key=hunter2']) {
      const error = await caught(make({ baseUrl }).decide(request, ctx(fakeFetch(dns()))));
      expect(error.code).toBe('network');
      expect(error.message).toContain('ENOTFOUND');
      expect(error.message).not.toContain('hunter2');
    }
  });

  it("the runtime's own message quoting the URL is redacted too", async () => {
    // Node: "Request cannot be constructed from a URL that includes credentials: https://svc:hunter2@…"
    const fetch: FetchLike = async (url) => {
      throw new TypeError(`Request cannot be constructed from a URL that includes credentials: ${url}`);
    };
    const error = await caught(createOpenAIProvider('p', { apiKey: 'k', baseUrl: 'https://svc:hunter2@gw.example/v1' }).decide(request, ctx(fetch)));
    expect(error.message).toMatch(/includes credentials: https:\/\/\*\*\*@gw\.example/);
    expect(error.message).not.toContain('hunter2');
  });
});

describe('a header value fetch would reject is a configuration error that does not quote the value', () => {
  it.each(adapters)('%s: a key with a line break', async (_name, make) => {
    const fetch = fakeFetch({ json: {} });
    const error = await caught(make({ apiKey: 'sk-SECRET\nsecond-line' }).decide(request, ctx(fetch)));
    expect(error.code).toBe('configuration');
    expect(error.retryable).toBe(false);
    expect(error.message).toMatch(/the value of header "(authorization|x-goog-api-key)" is not a valid HTTP header value .*check the API key$/);
    expect(error.message).not.toContain('SECRET');
    expect(fetch.calls).toHaveLength(0);
  });

  it('a caller header outside Latin-1 names the header and the headers option', async () => {
    const error = await caught(createOpenAIProvider('p', { apiKey: 'k', headers: { 'x-team': 'café ☕' } }).decide(request, ctx(fakeFetch({ json: {} }))));
    expect(error.code).toBe('configuration');
    expect(error.message).toMatch(/header "x-team" .*check the API key and the headers option/);
  });

  it('through the client it falls back without retrying or opening the circuit', async () => {
    const fetch = fakeFetch({ json: {} });
    const client = createDecisionClient({
      providers: { bad: { type: 'jev', apiKey: 'jk-SECRET\nrest' }, good: { type: 'ollama', defaultModel: 'nimble' } },
      route: ['bad', 'good'],
      fetch: async (url, init) =>
        url.includes('localhost') ? Response.json({ model: 'm', answers: { a: { type: 'noul', noul: 0.9 } } }) : fetch(url, init),
    });
    const result = await client.decide({ input: 'x', questions: { a: q.boolean('A?') } });
    expect(result.provider).toBe('good');
    expect(result.attempts.map((a) => a.error?.code)).toEqual(['configuration', undefined]);
    expect(client.status().targets[0]!.circuit.consecutiveFailures).toBe(0);
  });
});

describe('a 2xx body that carries an error object keeps the provider message', () => {
  it.each(adapters)('%s: error.code that is an HTTP status classifies it like that response', async (_name, make) => {
    const body = { error: { code: 402, message: 'Insufficient credits. Add more using https://openrouter.ai/credits' } };
    const error = await caught(make({}).decide(request, ctx(fakeFetch({ status: 200, json: body }))));
    expect(error.message).toBe('p responded 200 with an error (code 402): Insufficient credits. Add more using https://openrouter.ai/credits');
    expect([error.code, error.retryable, error.status]).toEqual(['quota_exceeded', false, 200]);
    expect(error.body).toEqual(body);
  });

  it.each(adapters)('%s: without a status it is a retryable invalid_response with the message', async (_name, make) => {
    for (const body of [{ error: { message: 'upstream exploded', code: 'upstream_error' } }, { error: 'upstream exploded' }]) {
      const error = await caught(make({}).decide(request, ctx(fakeFetch({ status: 200, json: body }))));
      expect(error.message).toBe('p responded 200 with an error: upstream exploded');
      expect([error.code, error.retryable]).toEqual(['invalid_response', true]);
    }
  });

  it('an OpenRouter 200 with error 401 is an authentication error through the client, and falls back', async () => {
    const client = createDecisionClient({
      providers: { or: { type: 'openrouter', apiKey: 'k' }, local: { type: 'ollama', defaultModel: 'nimble' } },
      route: ['or', 'local'],
      fetch: async (url) =>
        url.includes('localhost')
          ? Response.json({ model: 'm', answers: { a: { type: 'noul', noul: 0.9 } } })
          : Response.json({ error: { code: 401, message: 'No auth credentials found' } }),
    });
    const result = await client.decide({ input: 'x', questions: { a: q.boolean('A?') } });
    expect(result.provider).toBe('local');
    expect(result.attempts[0]!.error).toMatchObject({ code: 'authentication', message: expect.stringContaining('No auth credentials found') });
  });

  it.each(adapters)('%s: "error": null next to a missing answers field is still the plain missing-answers error', async (_name, make) => {
    const error = await caught(make({}).decide(request, ctx(fakeFetch({ status: 200, json: { error: null } }))));
    expect(error.code).toBe('invalid_response');
    expect(error.message).not.toContain('with an error');
  });
});
