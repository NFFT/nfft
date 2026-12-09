/**
 * System One preset contracts not pinned elsewhere: the full limits every
 * preset advertises to the router, each preset's image wire field, key
 * handling of the keyless local presets, and the literal placeholder state
 * for image-only input (docs/protocols/jev.md, docs/protocols/local.md).
 */
import { afterEach, describe, expect, it, vi } from 'vitest';
import { DecisionError } from '../../src/core/errors.js';
import { createSystemOneProvider } from '../../src/providers/systemone.js';
import type { PreparedRequest, ProviderCallContext } from '../../src/providers/types.js';
import { fakeFetch } from '../helpers/fetch.js';

const MODEL = 'm';
const PNG_B64 = 'iVBORw0KGgo=';
const ctx = (fetch: ProviderCallContext['fetch']): ProviderCallContext => ({
  model: MODEL,
  signal: new AbortController().signal,
  fetch,
  attempt: 1,
  now: () => 0,
});
const textRequest: PreparedRequest = {
  input: [{ type: 'text', text: 'hi' }],
  questions: [['spam', { type: 'boolean', instructions: 'Is this spam?' }]],
};
const imageRequest: PreparedRequest = {
  ...textRequest,
  input: [
    { type: 'text', text: 'Photo:' },
    { type: 'image', data: PNG_B64, mimeType: 'image/png' },
  ],
};
const ok = { json: { answers: { spam: { type: 'noul', noul: 0.1 } } } };

afterEach(() => vi.unstubAllEnvs());

describe('system one contracts: limits per preset', () => {
  const sizes = (maxQuestions: number, maxChoiceOptions: number) => ({
    maxQuestions,
    minChoiceOptions: 2,
    maxChoiceOptions,
    minScoreLevels: 2,
    maxScoreLevels: 10,
  });
  const withImages = ['text', 'json', 'image'];
  const textOnly = ['text', 'json'];
  const pngJpeg = ['image/png', 'image/jpeg'];

  it.each([
    ['jev', { ...sizes(32, 255), modalities: withImages, mediaUrls: false, imageMimeTypes: pngJpeg }],
    ['openrouter', { ...sizes(32, 255), modalities: withImages, mediaUrls: false, imageMimeTypes: pngJpeg }],
    ['ollama', { ...sizes(64, 26), modalities: withImages, mediaUrls: false }],
    ['ollaya', { ...sizes(256, 255), modalities: textOnly, mediaUrls: false }],
    ['llamacpp', { ...sizes(64, 255), modalities: withImages, mediaUrls: false }],
    ['lmstudio', { ...sizes(64, 255), modalities: withImages, mediaUrls: false }],
    ['vllm', { ...sizes(64, 26), modalities: withImages, mediaUrls: true }],
    ['sglang', { ...sizes(64, 255), modalities: withImages, mediaUrls: false }],
    ['perplexity', { ...sizes(32, 255), modalities: textOnly, mediaUrls: false }],
  ] as const)('%s advertises exactly its documented limits', (preset, expected) => {
    expect(createSystemOneProvider('s1', { preset, apiKey: 'k' }).limits(MODEL)).toStrictEqual(expected);
  });
});

describe('system one contracts: images on the wire', () => {
  it('openrouter sends images as Jev assets behind the images feature header', async () => {
    const fetch = fakeFetch(ok);
    await createSystemOneProvider('or', { preset: 'openrouter', apiKey: 'k' }).decide(imageRequest, ctx(fetch));
    const call = fetch.calls[0]!;
    expect(call.body).toStrictEqual({
      model: MODEL,
      state: ['Photo:', '<image-1>'],
      questions: { spam: { type: 'noul', instructions: 'Is this spam?' } },
      assets: { '<image-1>': { type: 'image', format: 'png', data_base64: PNG_B64 } },
    });
    expect(call.headers['typesafe-danger-zone-images']).toBe('true');
  });

  it('perplexity rejects image input as unsupported without calling the server', async () => {
    const fetch = fakeFetch(ok);
    const error = await createSystemOneProvider('px', { preset: 'perplexity', apiKey: 'k' })
      .decide(imageRequest, ctx(fetch))
      .then(
        () => undefined,
        (e: unknown) => e,
      );
    expect(error).toBeInstanceOf(DecisionError);
    expect(error).toMatchObject({ code: 'unsupported', provider: 'px' });
    expect(fetch.calls).toHaveLength(0);
  });

  it.each(['llamacpp', 'lmstudio'] as const)(
    '%s takes images as data URLs, so a mediaUrls override lets remote image URLs through',
    async (preset) => {
      const provider = createSystemOneProvider('local', { preset, limits: { mediaUrls: true } });
      expect(provider.limits(MODEL).mediaUrls).toBe(true);
      const fetch = fakeFetch(ok);
      await provider.decide({ ...textRequest, input: [{ type: 'image', url: 'https://cdn.example/a.png' }] }, ctx(fetch));
      expect(fetch.calls[0]!.body.images).toEqual(['https://cdn.example/a.png']);
    },
  );

  it('image-only input is sent with the literal non-empty state "(see attached images)"', async () => {
    const fetch = fakeFetch(ok);
    await createSystemOneProvider('ol', { preset: 'ollama' }).decide(
      { ...textRequest, input: [{ type: 'image', data: PNG_B64, mimeType: 'image/png' }] },
      ctx(fetch),
    );
    expect(fetch.calls[0]!.body.state).toBe('(see attached images)');
  });
});

describe('system one contracts: keys of keyless local presets', () => {
  it('LM Studio needs no key: the request goes out without Authorization', async () => {
    const fetch = fakeFetch(ok);
    await createSystemOneProvider('lms', { preset: 'lmstudio' }).decide(textRequest, ctx(fetch));
    expect(fetch.calls[0]!.url).toBe('http://localhost:1234/v1/systemone');
    expect(fetch.calls[0]!.headers).not.toHaveProperty('authorization');
  });

  it('vLLM reads VLLM_API_KEY when requireApiKey is set', async () => {
    vi.stubEnv('VLLM_API_KEY', 'vllm-secret');
    const fetch = fakeFetch(ok);
    await createSystemOneProvider('v', { preset: 'vllm', requireApiKey: true }).decide(textRequest, ctx(fetch));
    expect(fetch.calls[0]!.headers['authorization']).toBe('Bearer vllm-secret');
  });
});
