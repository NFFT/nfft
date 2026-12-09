import { DecisionError } from '../core/errors.js';
import { checkOptionKeys, keysOf } from '../core/options.js';
import { createGeminiProvider, type GeminiProviderOptions } from './gemini.js';
import { createOpenAIProvider, type OpenAIProviderOptions } from './openai.js';
import {
  createSystemOneProvider,
  SYSTEM_ONE_PRESETS,
  type SystemOnePreset,
  type SystemOneProviderOptions,
} from './systemone.js';
import type { BaseProviderOptions, DecisionProvider, ProviderLimits } from './types.js';

/**
 * Declarative provider configuration. `type` selects the wire protocol, or a
 * System One preset (hosted Jev, OpenRouter, Perplexity, or a local server).
 */
export type ProviderConfig =
  | ({ type: 'openai' } & OpenAIProviderOptions)
  | ({ type: 'gemini' } & GeminiProviderOptions)
  | ({ type: 'systemone' } & SystemOneProviderOptions)
  | ({ type: SystemOnePreset } & SystemOneProviderOptions);

export type ProviderType = ProviderConfig['type'];

export const PROVIDER_TYPES: readonly ProviderType[] = [
  'openai',
  'gemini',
  'systemone',
  ...(Object.keys(SYSTEM_ONE_PRESETS) as SystemOnePreset[]),
];

export function isDecisionProvider(value: unknown): value is DecisionProvider {
  return (
    typeof value === 'object' &&
    value !== null &&
    typeof (value as DecisionProvider).decide === 'function' &&
    typeof (value as DecisionProvider).limits === 'function'
  );
}

/** Builds a provider instance from its declarative config. */
export function createProvider(name: string, config: ProviderConfig): DecisionProvider {
  if (typeof config !== 'object' || config === null) {
    throw new DecisionError({ code: 'configuration', message: `Provider "${name}": config must be an object` });
  }
  const { type, ...options } = config;
  const known = type === 'openai' ? OPENAI_KEYS : type === 'gemini' ? GEMINI_KEYS : SYSTEM_ONE_KEYS;
  if (typeof type === 'string' && PROVIDER_TYPES.includes(type)) {
    checkOptionKeys(`provider "${name}" (${type})`, config, known);
    checkOptionKeys(`provider "${name}": limits`, config.limits, LIMIT_KEYS);
    if (type === 'gemini') checkOptionKeys(`provider "${name}": vertex`, config.vertex, VERTEX_KEYS);
  }
  switch (type) {
    case 'openai':
      return createOpenAIProvider(name, options as OpenAIProviderOptions);
    case 'gemini':
      return createGeminiProvider(name, options as GeminiProviderOptions);
    case 'systemone':
      return createSystemOneProvider(name, options as SystemOneProviderOptions);
    default:
      if (typeof type === 'string' && Object.hasOwn(SYSTEM_ONE_PRESETS, type)) {
        return createSystemOneProvider(name, { ...(options as SystemOneProviderOptions), preset: type as SystemOnePreset });
      }
      throw new DecisionError({
        code: 'configuration',
        message: `Provider "${name}": unknown type ${JSON.stringify(type)} (expected one of ${PROVIDER_TYPES.join(', ')})`,
      });
  }
}

// Option keys accepted at runtime (see checkOptionKeys); keysOf keeps them in step with the types.
const BASE_KEYS = keysOf<BaseProviderOptions & { type: string }>()(['type', 'baseUrl', 'apiKey', 'defaultModel', 'headers', 'limits']);
const OPENAI_KEYS = [
  ...BASE_KEYS,
  ...keysOf<Omit<OpenAIProviderOptions, keyof BaseProviderOptions>>()([
    'organization',
    'project',
    'path',
    'requireApiKey',
    'safetyIdentifier',
    'promptCacheKey',
    'compat',
  ]),
];
const GEMINI_KEYS = [...BASE_KEYS, ...keysOf<Omit<GeminiProviderOptions, keyof BaseProviderOptions>>()(['apiVersion', 'vertex'])];
const VERTEX_KEYS = keysOf<NonNullable<GeminiProviderOptions['vertex']>>()(['project', 'location', 'accessToken']);
const SYSTEM_ONE_KEYS = [
  ...BASE_KEYS,
  ...keysOf<Omit<SystemOneProviderOptions, keyof BaseProviderOptions>>()([
    'path',
    'imageMode',
    'requireApiKey',
    'envKeys',
    'longContext',
    'requestIdHeaders',
  ]),
];
const LIMIT_KEYS = keysOf<ProviderLimits>()([
  'maxQuestions',
  'minChoiceOptions',
  'maxChoiceOptions',
  'minScoreLevels',
  'maxScoreLevels',
  'modalities',
  'mediaUrls',
  'imageMimeTypes',
]);
