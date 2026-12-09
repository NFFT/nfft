import { afterEach, describe, expect, it, vi } from 'vitest';
import { DecisionError } from '../../src/core/errors.js';
import type { PreparedRequest, ProviderCallContext } from '../../src/providers/types.js';
import { IMAGE_ONLY_STATE, SYSTEM_ONE_PRESETS, createSystemOneProvider } from '../../src/providers/systemone.js';
import type { SystemOnePreset } from '../../src/providers/systemone.js';
import { fakeFetch } from '../helpers/fetch.js';
import type { Responder } from '../helpers/fetch.js';

const PNG = new Uint8Array([0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a]);
const PNG_B64 = 'iVBORw0KGgo=';

function ctxFor(fetch: ProviderCallContext['fetch'], model = 'jev-latest'): ProviderCallContext {
  return { model, signal: new AbortController().signal, fetch, attempt: 1, now: () => 0 };
}

const oneBool: PreparedRequest = {
  input: [{ type: 'text', text: 'hi' }],
  questions: [['spam', { type: 'boolean', instructions: 'Is this spam?' }]],
};
const okBool: Responder = {
  json: { model: 'jev-1.14.0', answers: { spam: { type: 'noul', noul: 0.1 } }, usage: { input_tokens: 5, output_tokens: 0 } },
};

async function rejection(p: Promise<unknown>): Promise<DecisionError> {
  try {
    await p;
  } catch (error) {
    expect(error).toBeInstanceOf(DecisionError);
    return error as DecisionError;
  }
  throw new Error('expected rejection');
}

afterEach(() => vi.unstubAllEnvs());

describe('System One request body', () => {
  const allTypes: PreparedRequest['questions'] = [
    ['is billing?', { type: 'boolean', instructions: 'Is this about billing?' }],
    [
      'dup',
      { type: 'boolean', instructions: 'Duplicate charge?', trueDescription: 'charged twice', falseDescription: 'not' },
    ],
    [
      'tone/1',
      { type: 'choice', instructions: 'Tone?', options: [{ value: 'calm' }, { value: 'angry', description: 'hostile' }] },
    ],
    [
      'urgency',
      { type: 'score', instructions: 'How urgent?', levels: [{ label: 'low' }, { label: 'high', description: 'today' }] },
    ],
  ];

  it('sends exactly model/state/questions for Jev, remapping unsafe ids', async () => {
    const fetch = fakeFetch(okBool);
    const p = createSystemOneProvider('jev', { preset: 'jev', apiKey: 'k' });
    // The canned answer only covers one question; parsing is covered below.
    await p.decide({ input: [{ type: 'text', text: 'Charged twice' }], questions: allTypes }, ctxFor(fetch)).catch(() => {});
    const req = fetch.calls[0]!;
    expect(req.url).toBe('https://api.typesafe.ai/v1/systemone');
    expect(req.headers['authorization']).toBe('Bearer k');
    expect(req.headers['typesafe-danger-zone-images']).toBeUndefined();
    expect(req.body).toEqual({
      model: 'jev-latest',
      state: 'Charged twice',
      questions: {
        is_billing: { type: 'noul', instructions: 'Is this about billing?' },
        dup: { type: 'noul', instructions: 'Duplicate charge?', criteria: { true: 'charged twice', false: 'not' } },
        tone_1: { type: 'choice', instructions: 'Tone?', criteria: { calm: null, angry: 'hostile' } },
        urgency: { type: 'score', instructions: 'How urgent?', criteria: ['low', 'high: today'] },
      },
    });
    expect(Object.keys(req.body)).toEqual(['model', 'state', 'questions']);
  });

  it('maps answers back to caller ids', async () => {
    const fetch = fakeFetch({
      json: {
        model: 'jev-1.14.0',
        answers: {
          is_billing: { type: 'noul', noul: 0.98 },
          dup: { type: 'noul', noul: 0.4 },
          tone_1: { type: 'choice', choice: 'angry', confidence: 0.9, probabilities: { calm: 0.05, angry: 0.95 } },
          urgency: { type: 'score', score: 0.8, confidence: 0.6, probabilities: { '0': 0.2, '1': 0.8 } },
        },
        usage: { input_tokens: 120, output_tokens: 12 },
      },
    });
    const p = createSystemOneProvider('jev', { preset: 'jev', apiKey: 'k' });
    const out = await p.decide({ input: [{ type: 'text', text: 'x' }], questions: allTypes }, ctxFor(fetch));
    expect(Object.keys(out.answers)).toEqual(['is billing?', 'dup', 'tone/1', 'urgency']);
    expect(out.answers['tone/1']).toEqual({
      type: 'choice',
      choice: 'angry',
      probabilities: { calm: 0.05, angry: 0.95 },
      providerConfidence: 0.9,
    });
  });

  it.each([
    ['single json part → the value itself', [{ type: 'json', data: { subject: 'Invoice' } }], { subject: 'Invoice' }],
    [
      'mixed parts → array',
      [
        { type: 'text', text: 'Ticket:' },
        { type: 'json', data: { id: 7 } },
        { type: 'json', data: [1, 2] },
      ],
      ['Ticket:', { id: 7 }, [1, 2]],
    ],
  ] as const)('state: %s', async (_name, input, state) => {
    const fetch = fakeFetch(okBool);
    const p = createSystemOneProvider('jev', { preset: 'jev', apiKey: 'k' });
    await p.decide({ ...oneBool, input }, ctxFor(fetch));
    expect(fetch.calls[0]!.body.state).toEqual(state);
  });

  it('assets mode: PNG bytes become a placeholder + asset, with the images header', async () => {
    const fetch = fakeFetch(okBool);
    const p = createSystemOneProvider('jev', { preset: 'jev', apiKey: 'k', longContext: true });
    await p.decide(
      {
        input: [
          { type: 'text', text: 'Delivered item:' },
          { type: 'image', data: PNG, mimeType: 'image/png' },
          { type: 'image', data: 'data:image/jpeg;base64,/9j/4AAQ' },
        ],
        questions: oneBool.questions,
      },
      ctxFor(fetch),
    );
    const req = fetch.calls[0]!;
    expect(req.headers['typesafe-danger-zone-images']).toBe('true');
    expect(req.headers['typesafe-danger-zone-long-context']).toBe('true');
    expect(req.body.state).toEqual(['Delivered item:', '<image-1>', '<image-2>']);
    expect(req.body.assets).toEqual({
      '<image-1>': { type: 'image', format: 'png', data_base64: PNG_B64 },
      '<image-2>': { type: 'image', format: 'jpeg', data_base64: '/9j/4AAQ' },
    });
    expect(Object.keys(req.body)).toEqual(['model', 'state', 'questions', 'assets']);
  });

  it('assets mode: placeholders avoid text that already contains them', async () => {
    const fetch = fakeFetch(okBool);
    const p = createSystemOneProvider('jev', { preset: 'jev', apiKey: 'k' });
    await p.decide(
      { ...oneBool, input: [{ type: 'text', text: 'see <image-1>' }, { type: 'image', data: PNG, mimeType: 'image/png' }] },
      ctxFor(fetch),
    );
    expect(fetch.calls[0]!.body.state).toEqual(['see <image-1>', '<image_-1>']);
    expect(Object.keys(fetch.calls[0]!.body.assets)).toEqual(['<image_-1>']);
  });

  it('assets mode rejects URL images and non-PNG/JPEG without calling', async () => {
    const fetch = fakeFetch(okBool);
    const p = createSystemOneProvider('jev', { preset: 'jev', apiKey: 'k' });
    const byUrl = await rejection(
      p.decide({ ...oneBool, input: [{ type: 'image', url: 'https://x/y.png' }] }, ctxFor(fetch)),
    );
    expect(byUrl.code).toBe('unsupported');
    const webp = await rejection(
      p.decide({ ...oneBool, input: [{ type: 'image', data: 'UklGR', mimeType: 'image/webp' }] }, ctxFor(fetch)),
    );
    expect(webp.code).toBe('unsupported');
    expect(fetch.calls).toHaveLength(0);
  });

  it('Ollama: base64 `images` outside state, no auth header without a key', async () => {
    vi.stubEnv('OLLAMA_API_KEY', '');
    const fetch = fakeFetch(okBool);
    const p = createSystemOneProvider('local', { preset: 'ollama' });
    await p.decide(
      {
        ...oneBool,
        input: [
          { type: 'text', text: 'Is the logo visible?' },
          { type: 'image', data: PNG, mimeType: 'image/png' },
        ],
      },
      ctxFor(fetch, 'nimble'),
    );
    const req = fetch.calls[0]!;
    expect(req.url).toBe('http://localhost:11434/v1/systemone');
    expect(req.headers['authorization']).toBeUndefined();
    expect(req.headers['typesafe-danger-zone-images']).toBeUndefined();
    expect(req.body).toEqual({
      model: 'nimble',
      state: 'Is the logo visible?',
      questions: { spam: { type: 'noul', instructions: 'Is this spam?' } },
      images: [PNG_B64],
    });
  });

  it('image-only input in images mode gets a non-empty placeholder state', async () => {
    const fetch = fakeFetch(okBool);
    const p = createSystemOneProvider('local', { preset: 'sglang' });
    await p.decide({ ...oneBool, input: [{ type: 'image', data: PNG_B64, mimeType: 'image/png' }] }, ctxFor(fetch, 'm'));
    expect(fetch.calls[0]!.body.state).toBe(IMAGE_ONLY_STATE);
    expect(fetch.calls[0]!.body.images).toEqual([PNG_B64]);
  });

  it.each(['llamacpp', 'vllm'] as const)('%s: data-URL `images`', async (preset) => {
    const fetch = fakeFetch(okBool);
    const p = createSystemOneProvider('local', { preset });
    await p.decide(
      { ...oneBool, input: [{ type: 'text', text: 't' }, { type: 'image', data: PNG, mimeType: 'image/png' }] },
      ctxFor(fetch, 'm'),
    );
    expect(fetch.calls[0]!.body).toEqual({
      model: 'm',
      state: 't',
      questions: { spam: { type: 'noul', instructions: 'Is this spam?' } },
      images: [`data:image/png;base64,${PNG_B64}`],
    });
  });

  it('vLLM passes remote image URLs through', async () => {
    const fetch = fakeFetch(okBool);
    const p = createSystemOneProvider('local', { preset: 'vllm' });
    expect(p.limits('m').mediaUrls).toBe(true);
    await p.decide({ ...oneBool, input: [{ type: 'image', url: 'https://x/y.png' }] }, ctxFor(fetch, 'm'));
    expect(fetch.calls[0]!.body.images).toEqual(['https://x/y.png']);
  });

  it('rejects images when the mode is none', async () => {
    const fetch = fakeFetch(okBool);
    const p = createSystemOneProvider('ollaya', { preset: 'ollaya' });
    expect(p.limits('m').modalities).toEqual(['text', 'json']);
    const err = await rejection(
      p.decide({ ...oneBool, input: [{ type: 'image', data: PNG, mimeType: 'image/png' }] }, ctxFor(fetch, 'm')),
    );
    expect(err.code).toBe('unsupported');
    expect(fetch.calls).toHaveLength(0);
  });
});

describe('System One presets, URLs and auth', () => {
  it.each([
    ['jev', 'https://api.typesafe.ai/v1/systemone'],
    ['openrouter', 'https://openrouter.ai/api/v1/systemone'],
    ['perplexity', 'https://api.perplexity.ai/v1/decisions'],
    ['ollama', 'http://localhost:11434/v1/systemone'],
    ['ollaya', 'http://127.0.0.1:11435/v1/systemone'],
    ['llamacpp', 'http://127.0.0.1:9931/v1/systemone'],
    ['lmstudio', 'http://localhost:1234/v1/systemone'],
    ['vllm', 'http://localhost:8000/v1/systemone'],
    ['sglang', 'http://127.0.0.1:30000/v1/systemone'],
  ] as const)('%s → %s', async (preset, url) => {
    const fetch = fakeFetch(okBool);
    const p = createSystemOneProvider(preset, { preset, apiKey: 'k' });
    expect(p.protocol).toBe('systemone');
    await p.decide(oneBool, ctxFor(fetch));
    expect(fetch.calls[0]!.url).toBe(url);
  });

  it('exposes per-preset default models', () => {
    expect(createSystemOneProvider('a', { preset: 'jev' }).defaultModel).toBe('jev-latest');
    expect(createSystemOneProvider('b', { preset: 'openrouter' }).defaultModel).toBe('typesafe/jev-1.14');
    expect(createSystemOneProvider('c', { preset: 'perplexity' }).defaultModel).toBe('pplx-decider-latest');
    expect(createSystemOneProvider('d', { preset: 'ollama' }).defaultModel).toBeUndefined();
  });

  it('hosted preset without a key fails before fetching', async () => {
    vi.stubEnv('TYPESAFE_API_KEY', '');
    const fetch = fakeFetch(okBool);
    const err = await rejection(createSystemOneProvider('jev', { preset: 'jev' }).decide(oneBool, ctxFor(fetch)));
    expect(err.code).toBe('authentication');
    expect(err.message).toContain('TYPESAFE_API_KEY');
    expect(fetch.calls).toHaveLength(0);
  });

  it.each([
    ['jev', 'TYPESAFE_API_KEY', {}],
    ['openrouter', 'OPENROUTER_API_KEY', {}],
    ['perplexity', 'PERPLEXITY_API_KEY', {}],
    // Keyless local presets read their env var only for the vendor cloud or when a key is required.
    ['ollama', 'OLLAMA_API_KEY', { baseUrl: 'https://ollama.com' }],
    ['ollaya', 'OLLAYA_API_KEY', { requireApiKey: true }],
    ['llamacpp', 'LLAMA_API_KEY', { requireApiKey: true }],
  ] as const)('%s reads %s', async (preset, env, extra) => {
    vi.stubEnv(env, 'env-key');
    const fetch = fakeFetch(okBool);
    await createSystemOneProvider(preset, { preset, ...extra }).decide(oneBool, ctxFor(fetch));
    expect(fetch.calls[0]!.headers['authorization']).toBe('Bearer env-key');
  });

  it('local preset sends a key when one is given (function source too)', async () => {
    const fetch = fakeFetch(okBool);
    await createSystemOneProvider('l', { preset: 'lmstudio', apiKey: () => 'rotated' }).decide(oneBool, ctxFor(fetch));
    expect(fetch.calls[0]!.headers['authorization']).toBe('Bearer rotated');
  });

  it('explicit options override the preset; limits merge field-wise', async () => {
    const fetch = fakeFetch(okBool);
    const p = createSystemOneProvider('remote-ollama', {
      preset: 'ollama',
      baseUrl: 'https://ollama.com/',
      path: 'v1/systemone',
      defaultModel: 'clef:cloud',
      requireApiKey: true,
      envKeys: ['MY_KEY'],
      headers: { 'x-extra': '1' },
      limits: { maxChoiceOptions: 255 },
    });
    expect(p.defaultModel).toBe('clef:cloud');
    expect(p.limits('m')).toEqual({
      maxQuestions: 64,
      minChoiceOptions: 2,
      maxChoiceOptions: 255,
      minScoreLevels: 2,
      maxScoreLevels: 10,
      modalities: ['text', 'json', 'image'],
      mediaUrls: false,
    });
    expect((await rejection(p.decide(oneBool, ctxFor(fetch)))).message).toContain('MY_KEY');
    vi.stubEnv('MY_KEY', 'mine');
    await p.decide(oneBool, ctxFor(fetch));
    expect(fetch.calls[0]!.url).toBe('https://ollama.com/v1/systemone');
    expect(fetch.calls[0]!.headers['x-extra']).toBe('1');
    expect(fetch.calls[0]!.headers['authorization']).toBe('Bearer mine');
  });

  it('keeps limits consistent with the image mode', () => {
    expect(SYSTEM_ONE_PRESETS.jev.limits.maxQuestions).toBe(32);
    const jev = createSystemOneProvider('j', { preset: 'jev' }).limits('m');
    expect(jev).toMatchObject({ maxChoiceOptions: 255, maxScoreLevels: 10, mediaUrls: false });
    expect(jev.imageMimeTypes).toEqual(['image/png', 'image/jpeg']);
    const noImages = createSystemOneProvider('v', { preset: 'vllm', imageMode: 'none' }).limits('m');
    expect(noImages).toMatchObject({ maxQuestions: 64, maxChoiceOptions: 26, modalities: ['text', 'json'], mediaUrls: false });
  });

  it('requires a baseUrl when there is no preset', () => {
    expect(() => createSystemOneProvider('x', {})).toThrow(expect.objectContaining({ code: 'configuration' }));
    const p = createSystemOneProvider('x', { baseUrl: 'http://box:9931' });
    expect(p.defaultModel).toBeUndefined();
    expect(p.limits('m').maxQuestions).toBe(32);
  });
});

describe('System One response parsing', () => {
  const request: PreparedRequest = {
    input: [{ type: 'text', text: 'x' }],
    questions: [
      ['isBilling', { type: 'boolean', instructions: 'Billing?' }],
      ['sentiment', { type: 'choice', instructions: 'Tone?', options: [{ value: 'calm' }, { value: 'frustrated' }, { value: 'angry' }] }],
      ['urgency', { type: 'score', instructions: 'Urgent?', levels: [{ label: 'can wait' }, { label: 'this week' }, { label: 'today' }] }],
    ],
  };

  it('parses the Jev example (rounded values, legend, request id header)', async () => {
    const fetch = fakeFetch({
      headers: { 'x-typesafe-request-id': 'req_123' },
      json: {
        model: 'jev-1.14.0',
        answers: {
          isBilling: { type: 'noul', noul: 0.98 },
          sentiment: { type: 'choice', choice: 'frustrated', confidence: 0.9, probabilities: { calm: 0.05, frustrated: 0.85, angry: 0.1 } },
          urgency: {
            type: 'score',
            score: 1.7,
            confidence: 0.9,
            legend: { '0': 'can wait', '1': 'this week', '2': 'today' },
            probabilities: { '0': 0.1, '1': 0.1, '2': 0.8 },
          },
        },
        usage: { input_tokens: 120, output_tokens: 12 },
      },
    });
    const out = await createSystemOneProvider('jev', { preset: 'jev', apiKey: 'k' }).decide(request, ctxFor(fetch));
    expect(out).toMatchObject({
      model: 'jev-1.14.0',
      requestId: 'req_123',
      usage: { inputTokens: 120, outputTokens: 12, totalTokens: 132 },
      answers: {
        isBilling: { type: 'boolean', probability: 0.98 },
        sentiment: { type: 'choice', choice: 'frustrated', providerConfidence: 0.9, probabilities: { calm: 0.05, frustrated: 0.85, angry: 0.1 } },
        urgency: { type: 'score', score: 1.7, providerConfidence: 0.9, probabilities: [0.1, 0.1, 0.8] },
      },
    });
    expect(out.answers['isBilling']).toEqual({ type: 'boolean', probability: 0.98 });
    expect(out.warnings).toBeUndefined();
  });

  it('tolerates vLLM extras, noul probabilities/confidence and null usage; body id as request id', async () => {
    const fetch = fakeFetch({
      json: {
        id: 'decision-abc',
        object: 'structured_decision',
        created: 1790000000,
        model: 'Qwen/Qwen3-0.6B',
        answers: {
          isBilling: { type: 'noul', noul: 0.02, probabilities: { yes: 0.02, no: 0.98 }, confidence: 0.95 },
          sentiment: { type: 'choice', choice: 'calm', probabilities: { calm: 0.97, frustrated: 0.01, angry: 0.02 }, confidence: 0.9, x_label_mass: 0.9 },
          urgency: { type: 'score', score: 0.4, probabilities: { '2': 0.1, '0': 0.7, '1': 0.2 }, confidence: 0.65 },
        },
        usage: { input_tokens: null, output_tokens: null },
        diagnostics: { isBilling: { label_mass: 0.98 } },
      },
    });
    const out = await createSystemOneProvider('v', { preset: 'vllm' }).decide(request, ctxFor(fetch, 'm'));
    expect(out.requestId).toBe('decision-abc');
    expect(out.usage).toBeUndefined();
    expect(out.answers['isBilling']).toEqual({ type: 'boolean', probability: 0.02, providerConfidence: 0.95 });
    expect(out.answers['urgency']).toEqual({ type: 'score', score: 0.4, probabilities: [0.7, 0.2, 0.1], providerConfidence: 0.65 });
  });

  it('accepts OpenRouter refusals', async () => {
    const fetch = fakeFetch({
      json: {
        id: 'gen-1',
        model: 'typesafe/jev-1.14',
        answers: {
          isBilling: { type: 'refusal' },
          sentiment: { type: 'choice', choice: 'calm', probabilities: { calm: 1 } },
          urgency: { type: 'score', score: 0, probabilities: { '0': 1 } },
        },
        usage: { input_tokens: 41, output_tokens: 3, cost: 0.0000017 },
      },
    });
    const out = await createSystemOneProvider('or', { preset: 'openrouter', apiKey: 'k' }).decide(request, ctxFor(fetch));
    expect(out.answers['isBilling']).toEqual({ type: 'refusal' });
    expect(out.requestId).toBe('gen-1');
  });

  it.each([
    ['an unknown answer type (box)', { spam: { type: 'box', box: { top: 0, bottom: 1, left: 0, right: 1 }, confidence: null } }],
    ['a mismatched type', { spam: { type: 'choice', choice: 'a', probabilities: { a: 1 } } }],
    ['a noul without a probability', { spam: { type: 'noul' } }],
  ])('rejects %s as invalid_response', async (_name, answers) => {
    const fetch = fakeFetch({ json: { model: 'm', answers } });
    const err = await rejection(createSystemOneProvider('j', { preset: 'jev', apiKey: 'k' }).decide(oneBool, ctxFor(fetch)));
    expect(err.code).toBe('invalid_response');
    expect(err.retryable).toBe(false);
  });

  it('rejects a non-JSON 200 body', async () => {
    const fetch = fakeFetch({ text: 'OK' });
    const err = await rejection(createSystemOneProvider('j', { preset: 'jev', apiKey: 'k' }).decide(oneBool, ctxFor(fetch)));
    expect(err.code).toBe('invalid_response');
  });
});

describe('System One errors', () => {
  const run = async (preset: SystemOnePreset, step: Responder) => {
    const fetch = fakeFetch(step);
    const err = await rejection(createSystemOneProvider('p', { preset, apiKey: 'k' }).decide(oneBool, ctxFor(fetch)));
    expect(fetch.calls).toHaveLength(1);
    return err;
  };

  it('FastAPI 422 detail list → invalid_request with a readable message', async () => {
    const err = await run('jev', {
      status: 422,
      headers: { 'x-typesafe-request-id': 'req_9' },
      json: { detail: [{ loc: ['body', 'questions', 'u', 'score', 'criteria'], msg: 'Field required', type: 'missing' }] },
    });
    expect(err).toMatchObject({ code: 'invalid_request', status: 422, retryable: false, requestId: 'req_9' });
    expect(err.message).toContain('questions.u.score.criteria: Field required');
  });

  it('400 {detail:{error_type,message}} → invalid_request', async () => {
    const err = await run('jev', {
      status: 400,
      json: { detail: { error_type: 'api_usage_error', message: 'Unknown model: no-such-model' } },
    });
    expect(err).toMatchObject({ code: 'invalid_request', providerCode: 'api_usage_error' });
    expect(err.message).toContain('Unknown model: no-such-model');
  });

  it('Ollama {error:"..."} 404 → not_found', async () => {
    const err = await run('ollama', { status: 404, json: { error: "model 'nimble' not found" } });
    expect(err.code).toBe('not_found');
    expect(err.message).toContain("model 'nimble' not found");
  });

  it('429 with Retry-After → rate_limited', async () => {
    const err = await run('openrouter', {
      status: 429,
      headers: { 'retry-after': '7' },
      json: { error: { code: 429, message: 'Rate limit exceeded' } },
    });
    expect(err).toMatchObject({ code: 'rate_limited', retryable: true, retryAfterMs: 7000 });
  });

  it('501 → unsupported, not retryable', async () => {
    const err = await run('llamacpp', {
      status: 501,
      json: { error: { code: 501, message: 'This model is not a decision model', type: 'not_supported_error' } },
    });
    expect(err).toMatchObject({ code: 'unsupported', retryable: false, status: 501 });
    expect(err.message).toContain('not a decision model');
  });

  it('Ollaya 503 QUEUE_FULL → overloaded with retry-after', async () => {
    const err = await run('ollaya', {
      status: 503,
      headers: { 'retry-after': '1', 'x-request-id': 'r-1' },
      json: { error: 'queue is full', code: 'QUEUE_FULL' },
    });
    expect(err).toMatchObject({ code: 'overloaded', retryable: true, retryAfterMs: 1000, providerCode: 'QUEUE_FULL', requestId: 'r-1' });
  });
});

describe('System One review regressions', () => {
  const scoreRequest: PreparedRequest = {
    input: [{ type: 'text', text: 'x' }],
    questions: [['u', { type: 'score', instructions: 'Urgent?', levels: [{ label: 'low' }, { label: 'mid' }, { label: 'high' }] }]],
  };
  const choiceRequest: PreparedRequest = {
    input: [{ type: 'text', text: 'x' }],
    questions: [['job', { type: 'choice', instructions: 'Job?', options: [{ value: 'constructor' }, { value: 'architect' }] }]],
  };

  describe('caller headers', () => {
    it('a caller Authorization header is sent alone: no env key, no duplicate, no missing-key error', async () => {
      vi.stubEnv('TYPESAFE_API_KEY', 'envkey');
      const fetch = fakeFetch(okBool);
      await createSystemOneProvider('jev', { preset: 'jev', headers: { Authorization: 'Bearer custom' } }).decide(
        oneBool,
        ctxFor(fetch),
      );
      expect(fetch.calls[0]!.headers['authorization']).toBe('Bearer custom');

      vi.stubEnv('TYPESAFE_API_KEY', '');
      const keyFn = vi.fn(() => 'fn');
      await createSystemOneProvider('jev', { preset: 'jev', apiKey: keyFn, headers: { authorization: 'Bearer c2' } }).decide(
        oneBool,
        ctxFor(fetch),
      );
      expect(fetch.calls[1]!.headers['authorization']).toBe('Bearer c2');
      expect(keyFn).not.toHaveBeenCalled();
    });

    it('caller header names are lower-cased so they replace ours', async () => {
      const fetch = fakeFetch(okBool);
      await createSystemOneProvider('jev', {
        preset: 'jev',
        apiKey: 'k',
        headers: { 'TypeSafe-Danger-Zone-Long-Context': 'false' },
        longContext: true,
      }).decide(oneBool, ctxFor(fetch));
      expect(fetch.calls[0]!.headers['typesafe-danger-zone-long-context']).toBe('false');
    });
  });

  describe('env keys of local presets', () => {
    it.each([
      ['http://localhost:11434', undefined],
      ['https://ollama.com', 'Bearer cloud'],
      ['https://api.ollama.com/', 'Bearer cloud'],
      ['https://notollama.com', undefined],
      ['https://ollama.com.evil.example', undefined],
    ])('ollama at %s → authorization %s', async (baseUrl, auth) => {
      vi.stubEnv('OLLAMA_API_KEY', 'cloud');
      const fetch = fakeFetch(okBool);
      await createSystemOneProvider('o', { preset: 'ollama', baseUrl }).decide(oneBool, ctxFor(fetch, 'm'));
      expect(fetch.calls[0]!.headers['authorization']).toBe(auth);
    });

    it('reads a local preset env key when requireApiKey is true, and always uses an explicit apiKey', async () => {
      vi.stubEnv('OLLAMA_API_KEY', 'cloud');
      vi.stubEnv('LLAMA_API_KEY', 'llama');
      const fetch = fakeFetch(okBool);
      await createSystemOneProvider('o', { preset: 'ollama', requireApiKey: true }).decide(oneBool, ctxFor(fetch, 'm'));
      await createSystemOneProvider('l', { preset: 'llamacpp' }).decide(oneBool, ctxFor(fetch, 'm'));
      await createSystemOneProvider('l', { preset: 'llamacpp', apiKey: 'explicit' }).decide(oneBool, ctxFor(fetch, 'm'));
      expect(fetch.calls.map((c) => c.headers['authorization'])).toEqual(['Bearer cloud', undefined, 'Bearer explicit']);
    });
  });

  it('llama.cpp defaults to llama-server port 9931', async () => {
    const fetch = fakeFetch(okBool);
    await createSystemOneProvider('l', { preset: 'llamacpp' }).decide(oneBool, ctxFor(fetch, 'm'));
    expect(fetch.calls[0]!.url).toBe('http://127.0.0.1:9931/v1/systemone');
  });

  describe('media', () => {
    it('case-insensitive data URLs and sniffed bytes become data URLs (llama.cpp)', async () => {
      const fetch = fakeFetch(okBool);
      await createSystemOneProvider('l', { preset: 'llamacpp' }).decide(
        { ...oneBool, input: [{ type: 'image', data: 'data:Image/PNG;Base64,iVBORw0KGgo=' }, { type: 'image', data: PNG }] },
        ctxFor(fetch, 'm'),
      );
      expect(fetch.calls[0]!.body.images).toEqual([`data:image/png;base64,${PNG_B64}`, `data:image/png;base64,${PNG_B64}`]);
    });

    it('undetectable bytes without a mimeType → invalid_request (data-URL and assets modes)', async () => {
      const fetch = fakeFetch(okBool);
      const input = [{ type: 'image' as const, data: new Uint8Array([1, 2, 3, 4]) }];
      for (const preset of ['llamacpp', 'jev'] as const) {
        const err = await rejection(createSystemOneProvider('p', { preset, apiKey: 'k' }).decide({ ...oneBool, input }, ctxFor(fetch)));
        expect(err).toMatchObject({ code: 'invalid_request', retryable: false });
        expect(err.message).toContain('mimeType is required for inline media whose type cannot be detected');
      }
      expect(fetch.calls).toHaveLength(0);
    });

    it('sniffed WebP is still unsupported for Jev assets (PNG/JPEG only)', async () => {
      const webp = new Uint8Array([0x52, 0x49, 0x46, 0x46, 1, 0, 0, 0, 0x57, 0x45, 0x42, 0x50]);
      const err = await rejection(
        createSystemOneProvider('j', { preset: 'jev', apiKey: 'k' }).decide(
          { ...oneBool, input: [{ type: 'image', data: webp }] },
          ctxFor(fakeFetch(okBool)),
        ),
      );
      expect(err.code).toBe('unsupported');
    });
  });

  it.each([
    ['a BigInt', { n: 1n }],
    ['a circular reference', (() => { const a: Record<string, unknown> = {}; a['a'] = a; return a; })()],
  ])('JSON input with %s → non-retryable invalid_request without fetching', async (_name, data) => {
    const fetch = fakeFetch(okBool);
    const err = await rejection(
      createSystemOneProvider('j', { preset: 'jev', apiKey: 'k' }).decide({ ...oneBool, input: [{ type: 'json', data }] }, ctxFor(fetch)),
    );
    expect(err).toMatchObject({ code: 'invalid_request', retryable: false });
    expect(fetch.calls).toHaveLength(0);
  });

  describe('decoding', () => {
    const decode = (request: PreparedRequest, answers: unknown) =>
      createSystemOneProvider('or', { preset: 'openrouter', apiKey: 'k' }).decide(request, ctxFor(fakeFetch({ json: { answers } })));

    it.each([
      ['a choice without probabilities', choiceRequest, { job: { type: 'choice', choice: 'architect' } }],
      ['a score without probabilities', scoreRequest, { u: { type: 'score', score: 1.6 } }],
      ['an out-of-range score level', scoreRequest, { u: { type: 'score', probabilities: { '0': 0.5, '3': 0.5 } } }],
      ['a malformed score key', scoreRequest, { u: { type: 'score', probabilities: { '0': 0.5, '1.0': 0.5 } } }],
      ['a negative score key', scoreRequest, { u: { type: 'score', probabilities: { '-1': 0.5, '0': 0.5 } } }],
      ['a score key that is neither an index nor a label', scoreRequest, { u: { type: 'score', probabilities: { urgent: 1 } } }],
      ['a level given by index and by label', scoreRequest, { u: { type: 'score', probabilities: { '0': 0.5, low: 0.5 } } }],
      ['too many array entries', scoreRequest, { u: { type: 'score', probabilities: [0.1, 0.1, 0.1, 0.7] } }],
      ['a non-finite choice probability', choiceRequest, { job: { type: 'choice', probabilities: { architect: 'x' } } }],
      ['an unknown answer type', choiceRequest, { job: { type: 'box' } }],
    ])('rejects %s as non-retryable invalid_response (no fabricated certainty)', async (_name, request, answers) => {
      const err = await rejection(decode(request, answers));
      expect(err).toMatchObject({ code: 'invalid_response', retryable: false });
    });

    it('reads score probabilities keyed by level label, as the request names the levels', async () => {
      const out = await decode(scoreRequest, { u: { type: 'score', probabilities: { low: 0.1, high: 0.6, '1': 0.3 } } });
      expect(out.answers['u']).toMatchObject({ type: 'score', probabilities: [0.1, 0.3, 0.6] });
    });

    it.each([
      ['a non-JSON body', { text: 'Bad Gateway' }],
      ['a truncated body', { text: '{"answers":{"spam":' }],
      ['an empty body', { text: '' }],
    ])('marks %s as retryable invalid_response', async (_name, responder) => {
      const err = await rejection(createSystemOneProvider('j', { preset: 'jev', apiKey: 'k' }).decide(oneBool, ctxFor(fakeFetch(responder))));
      expect(err).toMatchObject({ code: 'invalid_response', retryable: true });
    });

    it('an option named like an Object.prototype key that the server omitted reads as absent', async () => {
      const out = await decode(choiceRequest, { job: { type: 'choice', choice: 'architect', probabilities: { architect: 1 } } });
      const answer = out.answers['job'] as { probabilities: Record<string, number> };
      expect(answer.probabilities['constructor']).toBeUndefined();
      expect(answer.probabilities['architect']).toBe(1);
    });
  });
});
