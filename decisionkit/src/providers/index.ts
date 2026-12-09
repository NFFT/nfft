import { DecisionError } from '../core/errors.js';
import { createGeminiProvider, type GeminiProviderOptions } from './gemini.js';
import { createOpenAIProvider, type OpenAIProviderOptions } from './openai.js';
import {
  createSystemOneProvider,
  SYSTEM_ONE_PRESETS,
  type SystemOnePreset,
  type SystemOneProviderOptions,
} from './systemone.js';
import type { DecisionProvider } from './types.js';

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

export const PROVIDER_TYPES: readonly ProviderType[] = Object.freeze([
  'openai',
  'gemini',
  'systemone',
  ...(Object.keys(SYSTEM_ONE_PRESETS) as SystemOnePreset[]),
]);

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

