import { DecisionError } from './core/errors.js';
import type { RetryPolicy } from './core/retry.js';

/**
 * One entry of a route. The string form is `"<provider>"` (use the provider's
 * default model) or `"<provider>/<model>"`; the model may itself contain
 * slashes (`"openrouter/typesafe/jev-1.14"`).
 */
/**
 * A route target: `"provider"`, `"provider/model"` or an object. `P` narrows
 * the provider names (the client config infers it from `providers`, so a
 * misspelled provider in a route array is a compile error).
 */
export type TargetSpec<P extends string = string> = P | `${P}/${string}` | TargetConfig<P>;

export interface TargetConfig<P extends string = string> {
  provider: P;
  model?: string;
  /** Per-target retry overrides (merged over the client's policy). */
  retry?: Partial<RetryPolicy>;
  /** Per-target attempt timeout. */
  attemptTimeoutMs?: number;
}

/**
 * An ordered list of targets: the first is the primary, the rest are
 * fallbacks. The string form (`"gemini, jev/jev-1.14.0"`, handy for env vars)
 * is checked at runtime only.
 */
export type RouteSpec<P extends string = string> = readonly TargetSpec<P>[] | string;

export interface ResolvedTarget {
  provider: string;
  model: string | undefined;
  retry?: Partial<RetryPolicy>;
  attemptTimeoutMs?: number;
}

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
    throw configError(`invalid target ${JSON.stringify(spec)}`);
  }
  const out: ResolvedTarget = { provider: spec.provider.trim(), model: spec.model?.trim() || undefined };
  if (spec.retry) out.retry = spec.retry;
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
  const targets = items.map(parseTarget);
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
