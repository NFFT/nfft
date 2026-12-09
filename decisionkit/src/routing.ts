import { DecisionError } from './core/errors.js';
import { checkOptionKeys, keysOf, show, type OptionalFields } from './core/options.js';
import type { RetryPolicy } from './core/retry.js';

/**
 * One entry of a route. The string form is `"<provider>"` (use the provider's
 * default model) or `"<provider>/<model>"`; the model may itself contain
 * slashes (`"openrouter/typesafe/jev-1.14"`).
 */
export type TargetSpec = string | TargetConfig;

export interface TargetConfig {
  provider: string;
  /** Model id; `undefined` means the provider's default model. */
  model?: string | undefined;
  /** Per-target retry overrides (merged over the client's policy). */
  retry?: OptionalFields<RetryPolicy> | undefined;
  /** Per-target attempt timeout. */
  attemptTimeoutMs?: number | undefined;
}

/** An ordered list of targets: the first is the primary, the rest are fallbacks. */
export type RouteSpec = readonly TargetSpec[] | string;

export interface ResolvedTarget {
  provider: string;
  model: string | undefined;
  retry?: OptionalFields<RetryPolicy>;
  attemptTimeoutMs?: number;
}

const TARGET_KEYS = keysOf<TargetConfig>()(['provider', 'model', 'retry', 'attemptTimeoutMs']);

export function parseTarget(spec: TargetSpec): ResolvedTarget {
  if (typeof spec === 'string') {
    const text = spec.trim();
    if (!text) throw configError('empty target in route');
    const slash = text.indexOf('/');
    const provider = slash === -1 ? text : text.slice(0, slash).trim();
    const model = slash === -1 ? undefined : text.slice(slash + 1).trim() || undefined;
    if (!provider) throw configError(`target "${spec}" has no provider`);
    return { provider, model };
  }
  if (typeof spec !== 'object' || spec === null || typeof spec.provider !== 'string' || !spec.provider.trim()) {
    throw configError(`invalid target ${printable(spec)}`);
  }
  // `label`, `enabled` and `circuit`: targets as events and status() describe them can be passed back.
  checkOptionKeys(`target "${spec.provider}"`, spec, TARGET_KEYS, { ignore: ['label', 'enabled', 'circuit'] });
  if (spec.model !== undefined && typeof spec.model !== 'string') {
    throw configError(`target "${spec.provider}": model must be a string, got ${show(spec.model)}`);
  }
  const out: ResolvedTarget = { provider: spec.provider.trim(), model: spec.model?.trim() || undefined };
  // Copied (and frozen) like the client's own policies: mutating the object
  // passed in must not change a route after it was validated. Anything but an
  // object is kept as given for the route check to reject.
  if (spec.retry !== undefined) {
    const retry: unknown = spec.retry;
    out.retry = typeof retry === 'object' && retry !== null && !Array.isArray(retry) ? Object.freeze({ ...spec.retry }) : spec.retry;
  }
  if (spec.attemptTimeoutMs !== undefined) out.attemptTimeoutMs = spec.attemptTimeoutMs;
  return out;
}

/**
 * Parses a route: an array of targets, or a comma/whitespace-separated string
 * such as `"gemini, jev/jev-1.14.0, ollama/nimble"` (handy for env vars).
 */
export function parseRoute(route: RouteSpec): ResolvedTarget[] {
  const items: readonly TargetSpec[] =
    typeof route === 'string'
      ? route
          .split(/[\s,]+/)
          .map((s) => s.trim())
          .filter(Boolean)
      : route;
  if (!Array.isArray(items) && typeof route !== 'string') throw configError('route must be an array or a string');
  // Array.from: a hole (['gemini', , 'local']) becomes undefined and is
  // reported like any invalid target, instead of being skipped by map().
  const targets = Array.from(items, (item, i) => {
    if (item === undefined) throw configError(`route entry ${i} is empty (a stray comma, or an unset variable?)`);
    return parseTarget(item);
  });
  if (targets.length === 0) throw configError('route must contain at least one target');
  const seen = new Set<string>();
  for (const t of targets) {
    const key = `${t.provider}/${t.model ?? ''}`;
    if (seen.has(key)) throw configError(`duplicate target "${formatTarget(t)}" in route`);
    seen.add(key);
  }
  return targets;
}

export function formatTarget(target: { provider: string; model: string | undefined }): string {
  return target.model ? `${target.provider}/${target.model}` : target.provider;
}

export function configError(message: string): DecisionError {
  return new DecisionError({ code: 'configuration', message });
}

/** JSON for an error message, or a short description when it cannot be serialised (a cycle). */
function printable(v: unknown): string {
  try {
    return JSON.stringify(v) ?? show(v);
  } catch {
    return show(v);
  }
}
