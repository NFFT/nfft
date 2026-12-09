/**
 * Shared adapter contracts not pinned elsewhere: every documented `limits`
 * key is accepted in a provider config, `baseUrl` validation, data-URL
 * recognition, and FastAPI error details with null fields.
 */
import { describe, expect, it } from 'vitest';
import { DecisionError } from '../../src/core/errors.js';
import type { HttpResponse } from '../../src/core/http.js';
import { createGeminiProvider } from '../../src/providers/gemini.js';
import { createOpenAIProvider } from '../../src/providers/openai.js';
import { errorFromResponse, inlineMedia, mediaUrl, parseErrorBody } from '../../src/providers/shared.js';
import { createSystemOneProvider } from '../../src/providers/systemone.js';

function thrown(fn: () => unknown): unknown {
  try {
    fn();
  } catch (error) {
    return error;
  }
  return undefined;
}

describe('shared contracts: provider limits overrides', () => {
  it('accepts every ProviderLimits key, including the minimums and imageMimeTypes, and applies them', () => {
    const limits = { minChoiceOptions: 3, minScoreLevels: 3, imageMimeTypes: ['image/png'] };
    expect(createOpenAIProvider('oa', { apiKey: 'k', limits }).limits('m')).toMatchObject(limits);
    expect(createGeminiProvider('g', { apiKey: 'k', limits }).limits('m')).toMatchObject(limits);
    expect(createSystemOneProvider('s1', { preset: 'ollama', limits }).limits('m')).toMatchObject(limits);
  });
});

describe('shared contracts: baseUrl validation', () => {
  it.each([
    ['a URL object instead of a string', new URL('http://localhost:11434')],
    ['an http(s) URL behind another scheme prefix', 'git+https://ollama.com'],
    ['a port out of range (matches the shape but does not parse)', 'http://localhost:114340'],
  ])('rejects %s as a configuration error at construction', (_name, baseUrl) => {
    const error = thrown(() => createSystemOneProvider('local', { baseUrl: baseUrl as unknown as string }));
    expect(error).toBeInstanceOf(DecisionError);
    expect(error).toMatchObject({ code: 'configuration' });
  });
});

describe('shared contracts: media', () => {
  it('a remote image URL that merely contains "data:…;base64," is sent as the URL, not decoded as inline data', () => {
    const url = 'https://cdn.example/render?src=data:image/png;base64,iVBORw0KGgo=';
    expect(inlineMedia({ type: 'image', url })).toBeUndefined();
    expect(mediaUrl({ type: 'image', url }, { provider: 'p', model: 'm' })).toBe(url);
  });
});

describe('shared contracts: FastAPI error details', () => {
  const res = (status: number, body: unknown): HttpResponse => ({ status, headers: new Headers(), body });

  it('null message / error_type in a detail object are absent, not values', () => {
    const body = { detail: { error_type: null, message: null } };
    expect(parseErrorBody(body)).toStrictEqual({});
    const error = errorFromResponse(res(422, body), { provider: 'p', model: 'm' });
    expect(error.providerCode).toBeUndefined();
    expect(error.message).toBe('p responded 422: {"detail":{"error_type":null,"message":null}}');
  });
});
