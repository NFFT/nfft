import { DecisionError } from './errors.js';

/**
 * `Partial<T>` whose fields also accept `undefined` (meaning: the default),
 * for policies built from optional env values under `exactOptionalPropertyTypes`.
 */
export type OptionalFields<T> = { [K in keyof T]?: T[K] | undefined };

/**
 * The complete list of `T`'s keys. Checked at compile time both ways: a key
 * missing from the list, or one `T` does not have, is a type error. That
 * way the runtime check below cannot drift from the interfaces.
 */
export function keysOf<T>() {
  return <const K extends readonly (keyof T & string)[]>(
    keys: K & ([Exclude<keyof T & string, K[number]>] extends [never] ? unknown : { readonly missingKeys: Exclude<keyof T & string, K[number]> }),
  ): readonly string[] => keys;
}

export interface OptionKeyCheck {
  /** Keys accepted and ignored (e.g. read-only fields of objects the library hands out). */
  ignore?: readonly string[];
  /** Limits the check to keys this accepts (e.g. only hook-like names on a hooks object). */
  applies?: (key: string, value: unknown) => boolean;
  /** Advice for specific unknown keys, shown instead of a "did you mean" hint. */
  advice?: Readonly<Record<string, string>>;
  /** Also checks functions inherited from class prototypes (hooks defined as methods). */
  inherited?: boolean;
}

/**
 * Rejects option keys the library does not know. TypeScript catches these in
 * object literals, but not in objects built at runtime or in JavaScript,
 * where a typo such as `baseURL` or `timeOutMs` would otherwise be silently
 * ignored. Keys whose value is `undefined` are ignored like every
 * `undefined` option.
 */
export function checkOptionKeys(where: string, value: unknown, known: readonly string[], check: OptionKeyCheck = {}): void {
  if (typeof value !== 'object' || value === null || Array.isArray(value)) return;
  for (const [key, v] of ownAndInheritedEntries(value, check.inherited ?? false)) {
    if (v === undefined || known.includes(key) || check.ignore?.includes(key)) continue;
    if (check.applies && !check.applies(key, v)) continue;
    const advice = check.advice?.[key];
    const hint = advice ? ` (${advice})` : (h => (h ? ` (did you mean "${h}"?)` : ''))(suggest(key, known));
    throw new DecisionError({
      code: 'configuration',
      message: `${where}: unknown option "${key}"${hint}; known options: ${known.join(', ')}`,
    });
  }
}

function ownAndInheritedEntries(value: object, inherited: boolean): [string, unknown][] {
  const entries = Object.entries(value);
  if (!inherited) return entries;
  const seen = new Set(entries.map(([k]) => k));
  for (let proto = Object.getPrototypeOf(value); proto && proto !== Object.prototype; proto = Object.getPrototypeOf(proto)) {
    for (const key of Object.getOwnPropertyNames(proto)) {
      if (key === 'constructor' || seen.has(key)) continue;
      const descriptor = Object.getOwnPropertyDescriptor(proto, key);
      if (typeof descriptor?.value !== 'function') continue; // methods only; never run getters
      seen.add(key);
      entries.push([key, descriptor.value]);
    }
  }
  return entries;
}

/** The known key closest to a misspelled one: the same letters in another case, or a few edits away. */
export function suggest(key: string, known: readonly string[]): string | undefined {
  const lower = key.toLowerCase();
  const sameCase = known.find((k) => k.toLowerCase() === lower);
  if (sameCase) return sameCase;
  let best: string | undefined;
  let bestDistance = Infinity;
  for (const k of known) {
    const other = k.toLowerCase();
    const d = editDistance(lower, other);
    // Up to a third of the longer name and two edits; a third edit when the
    // names share a stem, as truncations and plurals do ("maxRetry" → "maxRetries").
    const limit = Math.min(2, Math.floor(Math.max(key.length, k.length) / 3)) + (commonPrefix(lower, other) >= 4 ? 1 : 0);
    if (d <= limit && d < bestDistance) {
      best = k;
      bestDistance = d;
    }
  }
  return best;
}

function commonPrefix(a: string, b: string): number {
  let i = 0;
  while (i < a.length && a[i] === b[i]) i++;
  return i;
}

function editDistance(a: string, b: string): number {
  let previous = Array.from({ length: b.length + 1 }, (_, j) => j);
  for (let i = 1; i <= a.length; i++) {
    const current = [i];
    for (let j = 1; j <= b.length; j++) {
      current[j] = Math.min(previous[j]! + 1, current[j - 1]! + 1, previous[j - 1]! + (a[i - 1] === b[j - 1] ? 0 : 1));
    }
    previous = current;
  }
  return previous[b.length]!;
}
