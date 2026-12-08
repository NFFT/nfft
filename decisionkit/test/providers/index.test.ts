import { afterEach, describe, expect, it, vi } from 'vitest';
import { DecisionError } from '../../src/core/errors.js';
import { PROVIDER_TYPES, createProvider, isDecisionProvider } from '../../src/providers/index.js';
import type { ProviderConfig } from '../../src/providers/index.js';
import { SYSTEM_ONE_PRESETS } from '../../src/providers/systemone.js';
import type { PreparedRequest, ProviderCallContext } from '../../src/providers/types.js';
import { fakeFetch } from '../helpers/fetch.js';

afterEach(() => vi.unstubAllEnvs());

const request: PreparedRequest = {
  input: [{ type: 'text', text: 'hi' }],
  questions: [['spam', { type: 'boolean', instructions: 'Spam?' }]],
};
const ctx = (fetch: ProviderCallContext['fetch'], model = 'm'): ProviderCallContext => ({
  model,
  signal: new AbortController().signal,
  fetch,
  attempt: 1,
  now: () => 0,
});

function configurationError(fn: () => unknown): DecisionError {
  try {
    fn();
  } catch (error) {
    expect(error).toBeInstanceOf(DecisionError);
    expect((error as DecisionError).code).toBe('configuration');
    return error as DecisionError;
  }
  throw new Error('expected a configuration error');
}

describe('createProvider', () => {
  it('lists every protocol and preset type', () => {
    expect(PROVIDER_TYPES).toEqual(['openai', 'gemini', 'systemone', ...Object.keys(SYSTEM_ONE_PRESETS)]);
    expect(PROVIDER_TYPES).toContain('jev');
    expect(PROVIDER_TYPES).toContain('ollama');
  });

  it('builds each protocol adapter under the given name, passing the options through', async () => {
    const openai = createProvider('oa', { type: 'openai', apiKey: 'sk', baseUrl: 'https://gw.example/v1' });
    const gemini = createProvider('gm', { type: 'gemini', apiKey: 'gk' });
    const custom = createProvider('so', { type: 'systemone', baseUrl: 'https://decide.example', defaultModel: 'mine' });
    expect([openai, gemini, custom].map((p) => [p.name, p.protocol, p.defaultModel])).toEqual([
      ['oa', 'openai', 'gpt-6-luna'],
      ['gm', 'gemini', 'gemini-decision-1'],
      ['so', 'systemone', 'mine'],
    ]);

    const fetch = fakeFetch({ json: { model: 'mine', answers: { spam: { type: 'noul', noul: 0.2 } } } });
    await custom.decide(request, ctx(fetch));
    expect(fetch.calls[0]!.url).toBe('https://decide.example/v1/systemone');
    expect(fetch.calls[0]!.body).not.toHaveProperty('type');
  });

  it('builds a System One preset from its type name, with explicit options winning', async () => {
    vi.stubEnv('TYPESAFE_API_KEY', 'ts-env');
    const jev = createProvider('primary', { type: 'jev' });
    expect([jev.name, jev.protocol, jev.defaultModel]).toEqual(['primary', 'systemone', 'jev-latest']);
    expect(jev.limits('jev-latest').maxQuestions).toBe(32);

    const fetch = fakeFetch({ json: { answers: { spam: { type: 'noul', noul: 0.2 } } } });
    await jev.decide(request, ctx(fetch, 'jev-latest'));
    expect(fetch.calls[0]!.url).toBe('https://api.typesafe.ai/v1/systemone');
    expect(fetch.calls[0]!.headers['authorization']).toBe('Bearer ts-env');

    const local = createProvider('local', { type: 'ollama', baseUrl: 'http://gpu-box:11434', defaultModel: 'nimble' });
    await local.decide(request, ctx(fetch, 'nimble'));
    expect(fetch.calls[1]!.url).toBe('http://gpu-box:11434/v1/systemone');
    expect(local.defaultModel).toBe('nimble');
  });

  it('rejects unknown types (including inherited Object keys) with the list of valid ones', () => {
    for (const type of ['anthropic', 'toString', 'constructor', undefined, 7]) {
      const error = configurationError(() => createProvider('x', { type } as unknown as ProviderConfig));
      expect(error.message).toContain(`Provider "x": unknown type ${JSON.stringify(type)}`);
      expect(error.message).toContain(PROVIDER_TYPES.join(', '));
    }
  });

  it('rejects a non-object config as a configuration error naming the provider', () => {
    for (const config of [null, undefined, 'openai', 42]) {
      const error = configurationError(() => createProvider('bad', config as unknown as ProviderConfig));
      expect(error.message).toBe('Provider "bad": config must be an object');
    }
  });
});

describe('isDecisionProvider', () => {
  const limits = () => ({}) as never;
  const decide = async () => ({}) as never;

  it('accepts objects with decide and limits functions', () => {
    expect(isDecisionProvider({ name: 'x', decide, limits })).toBe(true);
    expect(isDecisionProvider(createProvider('oa', { type: 'openai', apiKey: 'k' }))).toBe(true);
  });

  it('rejects declarative configs and other values', () => {
    expect(isDecisionProvider({ type: 'openai' })).toBe(false);
    expect(isDecisionProvider({ decide })).toBe(false);
    expect(isDecisionProvider({ limits })).toBe(false);
    expect(isDecisionProvider({ decide: 'x', limits })).toBe(false);
    expect(isDecisionProvider({ decide, limits: {} })).toBe(false);
    expect(isDecisionProvider(null)).toBe(false);
    expect(isDecisionProvider(undefined)).toBe(false);
    expect(isDecisionProvider('openai')).toBe(false);
  });
});
