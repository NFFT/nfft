import { DecisionError } from '../core/errors.js';
import { show } from '../core/options.js';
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
  // `limits` is also an option of the built-in types: only a function there
  // (or a decide member) marks an attempted custom provider.
  const maybeCustom = config as { decide?: unknown; limits?: unknown };
  if (type === undefined && ('decide' in config || typeof maybeCustom.limits === 'function')) {
    // An object with a decide or limits member but no type is meant as a custom
    // provider instance; say what it lacks instead of "unknown type undefined".
    const custom = config as { decide?: unknown; limits?: unknown };
    const missing = (['decide', 'limits'] as const)
      .filter((key) => typeof custom[key] !== 'function')
      .map((key) => `${key}() (got ${show(custom[key])})`);
    throw new DecisionError({
      code: 'configuration',
      message: `Provider "${name}" looks like a custom provider but ${missing.join(' and ')} ${missing.length === 1 ? 'is not a function' : 'are not functions'}; a DecisionProvider needs decide(request, context) and limits(model) methods`,
    });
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
        const preset = (options as { preset?: unknown }).preset;
        if (preset !== undefined && preset !== type) {
          // The type already names the preset; the other one would be silently ignored.
          throw new DecisionError({
            code: 'configuration',
            message:
              typeof preset === 'string'
                ? `Provider "${name}": type '${type}' is itself a preset, so preset '${preset}' would be ignored; use { type: '${preset}' } (or { type: 'systemone', preset: '${preset}' })`
                : `Provider "${name}": type '${type}' is itself a preset; leave out preset (got ${show(preset)})`,
          });
        }
        return createSystemOneProvider(name, { ...(options as SystemOneProviderOptions), preset: type as SystemOnePreset });
      }
      throw new DecisionError({
        code: 'configuration',
        message: `Provider "${name}": unknown type ${JSON.stringify(type)} (expected one of ${PROVIDER_TYPES.join(', ')})`,
      });
  }
}

