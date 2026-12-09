/**
 * "undefined means the default" for every declarative provider option: a
 * config read from optional env vars (`apiKey: process.env.X`) must send
 * exactly the request the same config without those keys sends.
 */
import { describe, expect, it } from 'vitest';
import {
  PROVIDER_TYPES,
  createDecisionClient,
  q,
  type DecisionClient,
  type DecisionClientConfig,
  type DecideOptions,
  type ProviderConfig,
} from '../src/index.js';
import { createMockProvider } from '../src/testing.js';

const OPTIONAL_KEYS: Record<string, readonly string[]> = {
  openai: ['baseUrl', 'apiKey', 'defaultModel', 'headers', 'limits', 'organization', 'project', 'path', 'requireApiKey', 'safetyIdentifier', 'promptCacheKey', 'compat'],
  gemini: ['baseUrl', 'apiKey', 'defaultModel', 'headers', 'limits', 'apiVersion', 'vertex'],
  systemone: ['baseUrl', 'apiKey', 'defaultModel', 'headers', 'limits', 'path', 'imageMode', 'requireApiKey', 'envKeys', 'longContext', 'requestIdHeaders'],
};

interface Captured {
  url: string;
  headers: Record<string, string>;
  body: unknown;
}

async function capture(config: ProviderConfig): Promise<Captured> {
  let seen: Captured | undefined;
  const fetch = async (url: string, init: RequestInit) => {
    seen = { url, headers: Object.fromEntries(new Headers(init.headers)), body: JSON.parse(String(init.body)) };
    return new Response('{}', { status: 400 });
  };
  const client = createDecisionClient({ providers: { p: config }, route: ['p/some-model'], fetch, retry: { maxRetries: 0 } });
  await client.decide({ input: 'x', questions: { a: q.boolean('A?') } }).catch(() => undefined);
  if (!seen) throw new Error(`no request was sent for ${JSON.stringify(config)}`);
  return seen;
}

describe('an option set to undefined behaves as if it were omitted', () => {
  for (const type of PROVIDER_TYPES) {
    it(type, async () => {
      const protocol = type === 'openai' || type === 'gemini' ? type : 'systemone';
      // The bare protocol has no endpoint of its own; every other type has a default.
      const base = (type === 'systemone' ? { type, apiKey: 'k', baseUrl: 'http://127.0.0.1:1' } : { type, apiKey: 'k' }) as ProviderConfig;
      const unset = OPTIONAL_KEYS[protocol]!.filter((k) => !(k in base)).map((k) => [k, undefined]);
      const withUndefined = { ...base, ...Object.fromEntries(unset) };
      expect(await capture(withUndefined as ProviderConfig)).toEqual(await capture(base));
    });
  }
});

describe('types: configs built from optional env values compile under exactOptionalPropertyTypes', () => {
  it('client, provider, policy and call options all accept undefined', async () => {
    const env: Record<string, string | undefined> = {};
    const config = {
      providers: {
        jev: { type: 'jev', apiKey: env['TYPESAFE_API_KEY'], baseUrl: env['JEV_URL'], defaultModel: env['JEV_MODEL'], limits: { maxQuestions: undefined } },
        local: { type: 'ollama', defaultModel: 'nimble', headers: undefined },
        g: { type: 'gemini', apiKey: 'k', vertex: undefined, apiVersion: env['GEMINI_API_VERSION'] },
      },
      route: env['ROUTE'] ?? ['jev', 'local'],
      defaultRoute: undefined,
      retry: { maxRetries: env['RETRIES'] ? Number(env['RETRIES']) : undefined },
      circuitBreaker: { cooldownMs: undefined },
      attemptTimeoutMs: undefined,
      fallbackOn: undefined,
      hedge: env['HEDGE_MS'] ? { afterMs: Number(env['HEDGE_MS']), maxParallel: undefined } : false,
      maxConcurrentChunks: undefined,
      fetch: async () => new Response('{}', { status: 500 }),
    } satisfies DecisionClientConfig;
    const client = createDecisionClient(config);
    const options = { retry: { maxRetries: undefined }, route: [{ provider: 'local', retry: { jitter: undefined } }] } satisfies DecideOptions;
    await expect(client.decide({ input: 'x', questions: { a: q.boolean('A?') } }, options)).rejects.toMatchObject({ code: 'all_targets_failed' });
    expect(client.status().settings.retry.maxRetries).toBe(2);
  });
});

describe('types: allowRefusals: undefined means no refusals, like leaving it out', () => {
  it('infers the client type from allowRefusals, with undefined as false', () => {
    type Eq<A, B> = [A] extends [B] ? ([B] extends [A] ? true : false) : false;
    const providers = { a: createMockProvider() };
    const either = Math.random() > 2;
    const unset = createDecisionClient({ providers, allowRefusals: undefined });
    const on = createDecisionClient({ providers, allowRefusals: true });
    const off = createDecisionClient({ providers, allowRefusals: false });
    const absent = createDecisionClient({ providers });
    const dynamic = createDecisionClient({ providers, allowRefusals: either });
    const checks: [
      Eq<typeof unset, DecisionClient<false>>,
      Eq<typeof on, DecisionClient<true>>,
      Eq<typeof off, DecisionClient<false>>,
      Eq<typeof absent, DecisionClient<false>>,
      Eq<typeof dynamic, DecisionClient<boolean>>,
    ] = [true, true, true, true, true];
    expect(checks).toHaveLength(5);
    expect(unset.status().settings.allowRefusals).toBe(false);
  });
});

describe('baseUrl given with its endpoint path', () => {
  const cases: [string, ProviderConfig, string][] = [
    ['ollama, the README endpoint copied', { type: 'ollama', baseUrl: 'http://gpu:11434/v1/systemone', defaultModel: 'm' }, 'http://gpu:11434/v1/systemone'],
    ['ollama, up to the version', { type: 'ollama', baseUrl: 'http://gpu:11434/v1', defaultModel: 'm' }, 'http://gpu:11434/v1/systemone'],
    ['openai, the README endpoint copied', { type: 'openai', apiKey: 'k', baseUrl: 'https://api.openai.com/v1/decisions' }, 'https://api.openai.com/v1/decisions'],
    [
      'gemini, the README endpoint copied',
      { type: 'gemini', apiKey: 'k', baseUrl: 'https://generativelanguage.googleapis.com/v1beta/decisions' },
      'https://generativelanguage.googleapis.com/v1beta/decisions',
    ],
  ];
  for (const [name, config, expected] of cases) {
    it(`${name} is not repeated`, async () => {
      expect((await capture(config)).url.split('?')[0]).toBe(expected);
    });
  }
});

describe('an explicit path is appended verbatim', () => {
  // Gateways can map a doubled segment on purpose; only the default path is merged.
  const cases: [string, ProviderConfig, string][] = [
    ['systemone behind a /v1 gateway', { type: 'jev', apiKey: 'k', baseUrl: 'https://gw.corp/v1', path: '/v1/systemone', defaultModel: 'm' }, 'https://gw.corp/v1/v1/systemone'],
    ['openai behind a /decisions gateway', { type: 'openai', apiKey: 'k', baseUrl: 'https://gw.corp/decisions', path: '/decisions' }, 'https://gw.corp/decisions/decisions'],
    ['slashes on both sides join once', { type: 'openai', apiKey: 'k', baseUrl: 'https://gw.corp/api/', path: 'decide' }, 'https://gw.corp/api/decide'],
  ];
  for (const [name, config, expected] of cases) {
    it(name, async () => {
      expect((await capture(config)).url.split('?')[0]).toBe(expected);
    });
  }
});

describe('a baseUrl with a query string (e.g. an API version for a gateway)', () => {
  const cases: [string, ProviderConfig, string][] = [
    ['openai', { type: 'openai', apiKey: 'k', baseUrl: 'https://gw.corp/openai?api-version=2025-01-01' }, 'https://gw.corp/openai/decisions?api-version=2025-01-01'],
    ['system one', { type: 'jev', apiKey: 'k', baseUrl: 'https://gw.corp?tenant=7', defaultModel: 'm' }, 'https://gw.corp/v1/systemone?tenant=7'],
    ['gemini', { type: 'gemini', apiKey: 'k', baseUrl: 'https://gw.corp/google?tenant=7' }, 'https://gw.corp/google/v1beta/decisions?tenant=7'],
    ['gemini, base ending in its version', { type: 'gemini', apiKey: 'k', baseUrl: 'https://gw.corp/v1beta?tenant=7' }, 'https://gw.corp/v1beta/decisions?tenant=7'],
  ];
  for (const [name, config, expected] of cases) {
    it(`${name}: the endpoint path goes before the query`, async () => {
      expect((await capture(config)).url).toBe(expected);
    });
  }
});
