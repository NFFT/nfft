/**
 * Gemini Decisions contracts not pinned elsewhere: the limits advertised to
 * the router, which `baseUrl` endings count as an API version (so the
 * version is not appended), and the "BlockReason" spelling of a 400 safety
 * block (docs/protocols/gemini.md).
 */
import { describe, expect, it } from 'vitest';
import { DecisionError } from '../../src/core/errors.js';
import { createGeminiProvider } from '../../src/providers/gemini.js';
import type { PreparedRequest, ProviderCallContext } from '../../src/providers/types.js';
import { fakeFetch } from '../helpers/fetch.js';

const MODEL = 'gemini-decision-1';
const ctx = (fetch: ProviderCallContext['fetch']): ProviderCallContext => ({
  model: MODEL,
  signal: new AbortController().signal,
  fetch,
  attempt: 1,
  now: () => 0,
});
const request: PreparedRequest = {
  input: [{ type: 'text', text: 'The mug arrived cracked.' }],
  questions: [['damaged', { type: 'boolean', instructions: 'Damaged?' }]],
};
const ok = { json: { answers: { damaged: { type: 'noul', noul: 0.9 } } } };

describe('gemini contracts: advertised limits', () => {
  it('1000 questions, choice 2–255, score 2–255, every modality, media by URL', () => {
    expect(createGeminiProvider('g', { apiKey: 'k' }).limits(MODEL)).toStrictEqual({
      maxQuestions: 1000,
      minChoiceOptions: 2,
      maxChoiceOptions: 255,
      minScoreLevels: 2,
      maxScoreLevels: 255,
      modalities: ['text', 'json', 'image', 'audio', 'video', 'document'],
      mediaUrls: true,
    });
  });
});

describe('gemini contracts: endpoint', () => {
  it.each([
    ['https://proxy.local/v1alpha', 'https://proxy.local/v1alpha/decisions'],
    ['https://proxy.local/v1alpha2/', 'https://proxy.local/v1alpha2/decisions'],
    ['https://proxy.local/v1', 'https://proxy.local/v1/decisions'],
    ['https://proxy.local/v12', 'https://proxy.local/v12/decisions'],
  ])('a baseUrl ending in another version segment (%s) is used as is, without v1beta', async (baseUrl, url) => {
    const fetch = fakeFetch(ok);
    await createGeminiProvider('g', { apiKey: 'k', baseUrl }).decide(request, ctx(fetch));
    expect(fetch.calls[0]!.url).toBe(url);
  });

  it('a version segment in the middle of the baseUrl path does not count: v1beta is still appended', async () => {
    const fetch = fakeFetch(ok);
    await createGeminiProvider('g', { apiKey: 'k', baseUrl: 'https://gateway.example/v1/google' }).decide(request, ctx(fetch));
    expect(fetch.calls[0]!.url).toBe('https://gateway.example/v1/google/v1beta/decisions');
  });
});

describe('gemini contracts: errors', () => {
  it('a 400 whose message names a camel-case BlockReason is content_blocked, not invalid_request', async () => {
    const fetch = fakeFetch({
      status: 400,
      json: { error: { code: 400, message: 'Prompt rejected: blockReason=OTHER', status: 'INVALID_ARGUMENT' } },
    });
    const error = await createGeminiProvider('g', { apiKey: 'k' })
      .decide(request, ctx(fetch))
      .then(
        () => undefined,
        (e: unknown) => e,
      );
    expect(error).toBeInstanceOf(DecisionError);
    expect(error).toMatchObject({ code: 'content_blocked', retryable: false, status: 400, providerCode: 'INVALID_ARGUMENT' });
  });
});
