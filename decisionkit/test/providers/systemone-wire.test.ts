/**
 * System One wire contract: defaults without a preset, env-key scoping,
 * limits per image mode, state/image encoding, response decoding and 501
 * mapping (docs/protocols/jev.md, docs/protocols/local.md).
 */
import { afterEach, describe, expect, it, vi } from 'vitest';
import { DecisionError } from '../../src/core/errors.js';
import { SYSTEM_ONE_PRESETS, createSystemOneProvider } from '../../src/providers/systemone.js';
import { PROVIDER_TYPES } from '../../src/providers/index.js';
import type { SystemOneProviderOptions, SystemOnePreset } from '../../src/providers/systemone.js';
import type { PreparedRequest, ProviderCallContext } from '../../src/providers/types.js';
import { fakeFetch } from '../helpers/fetch.js';
import type { Responder } from '../helpers/fetch.js';

const PNG = new Uint8Array([0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a]);
const PNG_B64 = 'iVBORw0KGgo=';
const MODEL = 'm';

const ctx = (fetch: ProviderCallContext['fetch']): ProviderCallContext => ({
  model: MODEL,
  signal: new AbortController().signal,
  fetch,
  attempt: 1,
  now: () => 0,
});
const oneBool: PreparedRequest = {
  input: [{ type: 'text', text: 'hi' }],
  questions: [['spam', { type: 'boolean', instructions: 'Is this spam?' }]],
};
const okBool = { json: { answers: { spam: { type: 'noul', noul: 0.1 } } } };

async function rejection(p: Promise<unknown>): Promise<DecisionError> {
  const error = await p.then(
    () => undefined,
    (e: unknown) => e,
  );
  expect(error).toBeInstanceOf(DecisionError);
  return error as DecisionError;
}

afterEach(() => vi.unstubAllEnvs());

type Options = SystemOneProviderOptions & { preset?: SystemOnePreset };
async function send(options: Options, request: PreparedRequest = oneBool, responder: Responder = okBool) {
  const fetch = fakeFetch(responder);
  const res = await createSystemOneProvider('s1', options).decide(request, ctx(fetch));
  return { call: fetch.calls[0]!, res };
}

describe('system one wire: request ids', () => {
  it('a success reads the same request-id headers as an error', async () => {
    const ok = await send({ baseUrl: 'https://decide.internal' }, oneBool, { json: okBool.json, headers: { 'request-id': 'rid-ok' } });
    expect(ok.res.requestId).toBe('rid-ok');
    const fetch = fakeFetch({ status: 503, json: {}, headers: { 'request-id': 'rid-err' } });
    const error = await rejection(createSystemOneProvider('s1', { baseUrl: 'https://decide.internal' }).decide(oneBool, ctx(fetch)));
    expect(error.requestId).toBe('rid-err');
  });
});

describe('system one wire: configuration', () => {
  it('rejects an unknown preset (inherited Object keys included) with the known list', () => {
    for (const preset of ['ollamma', 'toString']) {
      let error: unknown;
      try {
        createSystemOneProvider('local', { preset: preset as SystemOnePreset });
      } catch (e) {
        error = e;
      }
      expect(error).toBeInstanceOf(DecisionError);
      expect(error).toMatchObject({ code: 'configuration', provider: 'local' });
      expect((error as Error).message).toBe(
        `Unknown System One preset "${preset}" for provider "local". Known: jev, openrouter, ollama, ollaya, llamacpp, lmstudio, vllm, sglang, perplexity.`,
      );
    }
  });

  it('a custom server defaults to Jev conventions: /v1/systemone, assets images, no key required, x-request-id', async () => {
    const custom = createSystemOneProvider('s1', { baseUrl: 'https://decide.internal' });
    expect(custom.limits(MODEL)).toStrictEqual({
      maxQuestions: 32,
      minChoiceOptions: 2,
      maxChoiceOptions: 255,
      minScoreLevels: 2,
      maxScoreLevels: 10,
      modalities: ['text', 'json', 'image'],
      mediaUrls: false,
      imageMimeTypes: ['image/png', 'image/jpeg'],
    });
    const { call, res } = await send(
      { baseUrl: 'https://decide.internal' },
      { ...oneBool, input: [{ type: 'image', data: PNG }] },
      { json: okBool.json, headers: { 'x-request-id': 'rid-1' } },
    );
    expect(call.url).toBe('https://decide.internal/v1/systemone');
    expect(call.headers).toStrictEqual({
      accept: 'application/json',
      'content-type': 'application/json',
      'typesafe-danger-zone-images': 'true',
    });
    expect(call.body).toEqual({
      model: MODEL,
      state: '<image-1>',
      questions: { spam: { type: 'noul', instructions: 'Is this spam?' } },
      assets: { '<image-1>': { type: 'image', format: 'png', data_base64: PNG_B64 } },
    });
    expect(res.requestId).toBe('rid-1');
  });

  it('sends exactly the Jev headers: no feature flags for text, the long-context flag on request', async () => {
    const plain = await send({ preset: 'jev', apiKey: 'k' });
    expect(plain.call.headers).toStrictEqual({ accept: 'application/json', 'content-type': 'application/json', authorization: 'Bearer k' });
    const long = await send({ preset: 'jev', apiKey: 'k', longContext: true });
    expect(long.call.headers).toStrictEqual({
      accept: 'application/json',
      'content-type': 'application/json',
      authorization: 'Bearer k',
      'typesafe-danger-zone-long-context': 'true',
    });
  });

  it('explicit envKeys enable the env lookup even for a keyless preset', async () => {
    vi.stubEnv('MY_GATEWAY_KEY', 'gw');
    expect((await send({ baseUrl: 'http://gw.local', envKeys: ['MY_GATEWAY_KEY'] })).call.headers['authorization']).toBe('Bearer gw');
    expect((await send({ preset: 'lmstudio', envKeys: ['MY_GATEWAY_KEY'] })).call.headers['authorization']).toBe('Bearer gw');
  });

  it.each([
    ['plain HTTP to the vendor host', 'http://ollama.com', undefined],
    ['a fully-qualified host name with a trailing dot', 'https://ollama.com./', 'Bearer cloud'],
  ])('Ollama cloud key scoping: %s', async (_name, baseUrl, auth) => {
    vi.stubEnv('OLLAMA_API_KEY', 'cloud');
    const { call } = await send({ preset: 'ollama', baseUrl });
    expect(call.headers['authorization']).toBe(auth);
  });

  it.each(['ollama.com', 'localhost:11434', 'ftp://ollama.com', '', 'http://'])('a base URL that is not an http(s) URL is a configuration error: %j', (baseUrl) => {
    expect(() => createSystemOneProvider('s1', { preset: 'ollama', baseUrl })).toThrow(
      expect.objectContaining({ code: 'configuration', message: expect.stringMatching(/baseUrl must be an http\(s\) URL/) }),
    );
  });

  it('a missing required key names the provider and model', async () => {
    vi.stubEnv('PERPLEXITY_API_KEY', '');
    const error = await rejection(createSystemOneProvider('pplx', { preset: 'perplexity' }).decide(oneBool, ctx(fakeFetch(okBool))));
    expect(error).toMatchObject({ code: 'authentication', provider: 'pplx', model: MODEL });
  });
});

describe('system one wire: limits follow the image mode', () => {
  const limits = (options: Options) => createSystemOneProvider('s1', { baseUrl: 'http://x', ...options }).limits(MODEL);
  const common = { maxQuestions: 32, minChoiceOptions: 2, maxChoiceOptions: 255, minScoreLevels: 2, maxScoreLevels: 10 };

  it.each([
    ['images-base64', { ...common, modalities: ['text', 'json', 'image'], mediaUrls: false }],
    ['images-data-url', { ...common, modalities: ['text', 'json', 'image'], mediaUrls: false }],
    ['none', { ...common, modalities: ['text', 'json'], mediaUrls: false }],
  ] as const)('%s', (imageMode, expected) => {
    expect(limits({ imageMode })).toStrictEqual(expected);
  });

  it('mode none drops an image modality even when limits ask for it; only data-URL mode may take URLs', () => {
    const forced = { modalities: ['text', 'json', 'image', 'audio'], mediaUrls: true } as const;
    expect(limits({ imageMode: 'none', limits: forced })).toMatchObject({ modalities: ['text', 'json', 'audio'], mediaUrls: false });
    expect(limits({ imageMode: 'images-base64', limits: forced }).mediaUrls).toBe(false);
    expect(limits({ imageMode: 'images-data-url', limits: forced }).mediaUrls).toBe(true);
    expect(createSystemOneProvider('v', { preset: 'vllm' }).limits(MODEL).mediaUrls).toBe(true);
    expect(createSystemOneProvider('l', { preset: 'llamacpp' }).limits(MODEL).mediaUrls).toBe(false);
  });
});

describe('system one wire: state and images', () => {
  it('a single JSON null (or undefined) part is sent as the string "null"', async () => {
    for (const data of [null, undefined]) {
      const { call } = await send({ preset: 'ollama' }, { ...oneBool, input: [{ type: 'json', data }] });
      expect(call.body.state).toBe('null');
    }
    const { call } = await send({ preset: 'ollama' }, { ...oneBool, input: [{ type: 'text', text: 'a' }, { type: 'json', data: null }] });
    expect(call.body.state).toEqual(['a', null]);
  });

  it('assets placeholders also avoid collisions with JSON parts and question text', async () => {
    const fromJson = await send(
      { preset: 'jev', apiKey: 'k' },
      { ...oneBool, input: [{ type: 'json', data: { note: 'see <image-1>' } }, { type: 'image', data: PNG }] },
    );
    expect(fromJson.call.body.state).toEqual([{ note: 'see <image-1>' }, '<image_-1>']);
    const fromQuestion = await send(
      { preset: 'jev', apiKey: 'k' },
      { input: [{ type: 'image', data: PNG }], questions: [['spam', { type: 'boolean', instructions: 'Does <image-1> show spam?' }]] },
    );
    expect(fromQuestion.call.body.state).toBe('<image_-1>');
  });

  it('assets format accepts image/jpg and any MIME case', async () => {
    for (const mimeType of ['image/jpg', 'IMAGE/JPEG']) {
      const { call } = await send({ preset: 'jev', apiKey: 'k' }, { ...oneBool, input: [{ type: 'image', data: '/9j/4AAQ', mimeType }] });
      expect(call.body.assets['<image-1>']).toEqual({ type: 'image', format: 'jpeg', data_base64: '/9j/4AAQ' });
    }
    const png = await send({ preset: 'jev', apiKey: 'k' }, { ...oneBool, input: [{ type: 'image', data: PNG_B64, mimeType: 'Image/PNG' }] });
    expect(png.call.body.assets['<image-1>'].format).toBe('png');
  });

  const NOT_INLINE = 'images must be sent inline (bytes, base64 or data URL), not by URL.';
  it.each([
    ['an audio part to Ollama', 'ollama', { type: 'audio', data: 'AAAA', mimeType: 'audio/wav' }, 'audio input is not supported by this System One server.'],
    ['an image URL in base64 mode', 'ollama', { type: 'image', url: 'https://x/y.png' }, NOT_INLINE],
    ['an image without data or url', 'llamacpp', { type: 'image' }, 'image part has neither data nor url.'],
    ['an image URL in assets mode', 'jev', { type: 'image', url: 'https://x/y.png' }, NOT_INLINE],
    ['a GIF in assets mode', 'jev', { type: 'image', data: 'R0lGODlh' }, 'image type image/gif is not supported; use PNG or JPEG.'],
  ] as const)('rejects %s as unsupported before fetching', async (_name, preset, part, message) => {
    const fetch = fakeFetch(okBool);
    const error = await rejection(
      createSystemOneProvider('s1', { preset, apiKey: 'k' }).decide({ ...oneBool, input: [{ type: 'text', text: 'x' }, part] }, ctx(fetch)),
    );
    expect(error).toMatchObject({ code: 'unsupported', provider: 's1', model: MODEL, message: `s1: ${message}` });
    expect(fetch.calls).toHaveLength(0);
  });

  it('an undetectable inline image names the provider and model', async () => {
    const error = await rejection(
      createSystemOneProvider('s1', { preset: 'jev', apiKey: 'k' }).decide({ ...oneBool, input: [{ type: 'image', data: 'AAAA' }] }, ctx(fakeFetch(okBool))),
    );
    expect(error).toMatchObject({ code: 'invalid_request', provider: 's1', model: MODEL });
  });
});

describe('system one wire: response decoding', () => {
  const choice: PreparedRequest = {
    input: oneBool.input,
    questions: [['tone', { type: 'choice', instructions: 'Tone?', options: [{ value: 'calm' }, { value: 'angry' }] }]],
  };
  const score = (levels = 3): PreparedRequest => ({
    input: oneBool.input,
    questions: [['u', { type: 'score', instructions: 'Urgent?', levels: Array.from({ length: levels }, (_, i) => ({ label: `L${i}` })) }]],
  });
  const decode = async (answers: unknown, request: PreparedRequest = oneBool, extra: Record<string, unknown> = {}, headers?: Record<string, string>) =>
    (await send({ preset: 'vllm' }, request, { json: { answers, ...extra }, ...(headers && { headers }) })).res;

  it('returns only what the server reported', async () => {
    const res = await decode({ spam: { type: 'noul', noul: 0.4 } }, oneBool, { model: '', id: '', usage: { input_tokens: null, output_tokens: null } });
    expect(res).toStrictEqual({
      answers: { spam: { type: 'boolean', probability: 0.4 } },
      raw: { answers: { spam: { type: 'noul', noul: 0.4 } }, model: '', id: '', usage: { input_tokens: null, output_tokens: null } },
    });
    const odd = await decode({ spam: { type: 'noul', noul: 0.4 } }, oneBool, { model: 5, id: 123 });
    expect(odd).not.toHaveProperty('model');
    expect(odd).not.toHaveProperty('requestId');

    const c = await decode({ tone: { type: 'choice', choice: 3, probabilities: { calm: 0.5, angry: 0.5 } } }, choice);
    expect(c.answers['tone']).toStrictEqual({ type: 'choice', probabilities: Object.assign(Object.create(null), { calm: 0.5, angry: 0.5 }) });
    const s = await decode({ u: { type: 'score', probabilities: { '2': 1 } } }, score());
    expect(s.answers['u']).toStrictEqual({ type: 'score', probabilities: [0, 0, 1] });
  });

  it('score keys may be the criteria as sent: a label, or "label: description"; numeric keys are indices', async () => {
    const described: PreparedRequest = {
      input: oneBool.input,
      questions: [['u', { type: 'score', instructions: 'Urgent?', levels: [{ label: 'low', description: 'can wait' }, { label: 'high' }] }]],
    };
    const byCriterion = await decode({ u: { type: 'score', probabilities: { 'low: can wait': 0.3, high: 0.7 } } }, described);
    expect(byCriterion.answers['u']).toStrictEqual({ type: 'score', probabilities: [0.3, 0.7] });
    const byLabel = await decode({ u: { type: 'score', probabilities: { low: 0.4, high: 0.6 } } }, described);
    expect(byLabel.answers['u']).toStrictEqual({ type: 'score', probabilities: [0.4, 0.6] });
  });

  it('reports usage per field, with a total only when both counts are known', async () => {
    const usage = async (u: unknown) => (await decode({ spam: { type: 'noul', noul: 0.4 } }, oneBool, { usage: u })).usage;
    expect(await usage({ input_tokens: 5, output_tokens: null })).toStrictEqual({ inputTokens: 5 });
    expect(await usage({ output_tokens: 2 })).toStrictEqual({ outputTokens: 2 });
    expect(await usage({ input_tokens: 5, output_tokens: 2 })).toStrictEqual({ inputTokens: 5, outputTokens: 2, totalTokens: 7 });
  });

  it('noul: falls back to vLLM probabilities.yes only when noul is absent', async () => {
    const res = await decode({ spam: { type: 'noul', probabilities: { yes: 0.7, no: 0.3 }, confidence: 0.7 } });
    expect(res.answers['spam']).toStrictEqual({ type: 'boolean', probability: 0.7, providerConfidence: 0.7 });
    const both = await decode({ spam: { type: 'noul', noul: 0.2, probabilities: { yes: 0.7 } } });
    expect(both.answers['spam']).toStrictEqual({ type: 'boolean', probability: 0.2 });
  });

  it('refusal: takes the first non-empty string of reason / refusal / message', async () => {
    const refusal = async (raw: Record<string, unknown>) => (await decode({ spam: { type: 'refusal', ...raw } })).answers['spam'];
    expect(await refusal({})).toStrictEqual({ type: 'refusal' });
    expect(await refusal({ reason: '', refusal: 'Policy violation', message: 'later' })).toStrictEqual({ type: 'refusal', reason: 'Policy violation' });
    expect(await refusal({ reason: 5, message: 'Upstream declined' })).toStrictEqual({ type: 'refusal', reason: 'Upstream declined' });
    expect(await refusal({ reason: 'first', refusal: 'second' })).toStrictEqual({ type: 'refusal', reason: 'first' });
  });

  it('score: accepts a plain array and keys beyond 9 (with raised limits)', async () => {
    const arr = await decode({ u: { type: 'score', score: 1.2, probabilities: [0.2, 0.4, 0.4] } }, score());
    expect(arr.answers['u']).toStrictEqual({ type: 'score', probabilities: [0.2, 0.4, 0.4], score: 1.2 });
    const wide = await decode({ u: { type: 'score', probabilities: { '10': 1 } } }, score(11));
    expect((wide.answers['u'] as { probabilities: number[] }).probabilities[10]).toBe(1);
  });

  it.each([
    ['a type mismatch even with a usable value', oneBool, { spam: { type: 'choice', noul: 0.4 } }, 'answer for "spam" has type "choice", expected "noul".'],
    ['a noul without any probability', oneBool, { spam: { type: 'noul', probabilities: { no: 0.3 } } }, 'noul answer for "spam" has no probability (expected "noul": a number, or "probabilities": { "yes": p }).'],
    ['a choice without probabilities', choice, { tone: { type: 'choice', choice: 'calm' } }, 'choice answer for "tone" has no probabilities (expected "probabilities": { option: p }).'],
    [
      'a non-finite choice probability',
      choice,
      { tone: { type: 'choice', probabilities: { calm: 1, angry: null } } },
      'choice answer for "tone" has a non-finite probability for "angry".',
    ],
    ['an unknown score level', score(), { u: { type: 'score', probabilities: { '3': 1 } } }, 'score answer for "u" has an unknown level "3".'],
    ['an empty score distribution', score(), { u: { type: 'score', score: 1, probabilities: {} } }, 'score answer for "u" has no probabilities (expected "probabilities": a list, or { level: p } by index or label).'],
    ['a non-finite score probability', score(), { u: { type: 'score', probabilities: { '0': 'x' } } }, 'score answer for "u" has a non-finite probability for level 0.'],
    ['a choice answer that is not an object', choice, { tone: 'calm' }, 'answer for question "tone" is not an object.'],
  ])('rejects %s, naming the question', async (_name, request, answers, message) => {
    const error = await rejection(decode(answers, request, {}, { 'x-request-id': 'rid-bad' }));
    expect(error).toMatchObject({ code: 'invalid_response', retryable: false, requestId: 'rid-bad', message: `s1: ${message}` });
    expect(error.body).toEqual({ answers });
  });

  it('names the missing `answers` object', async () => {
    const error = await rejection(
      createSystemOneProvider('s1', { preset: 'vllm' }).decide(oneBool, ctx(fakeFetch({ json: { model: 'x', answers: [] } }))),
    );
    expect(error).toMatchObject({ code: 'invalid_response', message: 's1: response has no `answers` object.' });
  });
});

describe('system one wire: errors', () => {
  it('treats an unfollowed 3xx as an error, not as an answer', async () => {
    const error = await rejection(createSystemOneProvider('s1', { preset: 'vllm' }).decide(oneBool, ctx(fakeFetch({ status: 300, ...okBool }))));
    expect(error).toMatchObject({ status: 300, code: 'invalid_request' });
  });

  it('501 keeps the provider code and the preset request id header', async () => {
    const body = { error: 'model "laya:xl" cannot answer decisions', code: 'UNSUPPORTED_MODEL' };
    const error = await rejection(
      createSystemOneProvider('s1', { preset: 'ollaya' }).decide(
        oneBool,
        ctx(fakeFetch({ status: 501, json: body, headers: { 'x-typesafe-request-id': 'req_ts', 'x-request-id': 'rid' } })),
      ),
    );
    expect(error).toMatchObject({
      code: 'unsupported',
      retryable: false,
      status: 501,
      provider: 's1',
      model: MODEL,
      providerCode: 'UNSUPPORTED_MODEL',
      requestId: 'req_ts',
      message: 's1 responded 501: model "laya:xl" cannot answer decisions',
    });
    expect(error.body).toEqual(body);
  });
});

describe('shared preset tables cannot be changed by one caller for all', () => {
  it('presets and the provider type list are frozen; a provider still owns mutable limits', () => {
    expect(Object.isFrozen(SYSTEM_ONE_PRESETS)).toBe(true);
    expect(Object.isFrozen(SYSTEM_ONE_PRESETS.ollama)).toBe(true);
    expect(Object.isFrozen(SYSTEM_ONE_PRESETS.ollama.limits)).toBe(true);
    expect(Object.isFrozen(PROVIDER_TYPES)).toBe(true);
    expect(() => {
      (SYSTEM_ONE_PRESETS.ollama as { path: string }).path = '/evil';
    }).toThrow(TypeError);
    const limits = createSystemOneProvider('s1', { preset: 'ollama' }).limits(MODEL);
    expect(Object.isFrozen(limits)).toBe(false);
  });
});
