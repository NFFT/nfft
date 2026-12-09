/**
 * Where a request goes, given a baseUrl as users copy it: with part of the
 * endpoint already on it, with stray slashes, or with an explicit path.
 */
import { describe, expect, it } from 'vitest';
import { createDecisionClient, createGeminiProvider, createOpenAIProvider, q, type DecisionProvider } from '../../src/index.js';
import { joinUrl } from '../../src/core/http.js';
import { fakeFetch } from '../helpers/fetch.js';

/** The URL the provider posts its first request to. */
async function urlFor(provider: DecisionProvider): Promise<string> {
  const fetch = fakeFetch({ status: 500, json: { error: 'down' } });
  const client = createDecisionClient({ providers: { p: provider }, fetch, retry: { maxRetries: 0 } });
  await client.decide({ input: 'x', questions: { a: q.boolean('A?') } }).catch(() => {});
  return fetch.calls[0]!.url;
}

describe('endpoint URLs', () => {
  it('a Vertex baseUrl copied with its project path keeps the rest of the endpoint intact', async () => {
    const provider = createGeminiProvider('vx', {
      baseUrl: 'https://vertex-proxy.example/v1beta1/projects/p',
      vertex: { project: 'p', accessToken: 'tok' },
    });
    expect(await urlFor(provider)).toBe('https://vertex-proxy.example/v1beta1/projects/p/locations/global/decisions');
  });

  it('an explicit path is joined with exactly one slash, however many the user typed', async () => {
    const provider = createOpenAIProvider('oa', { apiKey: 'k', baseUrl: 'https://gateway.example/v1//', path: '//openai/decisions' });
    expect(await urlFor(provider)).toBe('https://gateway.example/v1/openai/decisions');
  });

  it('the whole host is left out of the overlap check, not just its first letter', () => {
    expect(joinUrl('http://xv1', '/v1/systemone')).toBe('http://xv1/v1/systemone');
    expect(joinUrl('http://xdecisions:8080', '/decisions')).toBe('http://xdecisions:8080/decisions');
  });
});
