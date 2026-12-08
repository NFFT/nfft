/**
 * Route and target parsing: the string and object forms accepted in
 * `route`, `routes`, `setRoute` and friends.
 */
import { describe, expect, it } from 'vitest';
import { DecisionError, formatTarget, parseRoute, parseTarget } from '../src/index.js';

function configError(fn: () => unknown): DecisionError {
  try {
    fn();
  } catch (error) {
    if (error instanceof DecisionError) {
      expect(error.code).toBe('configuration');
      return error;
    }
    throw new Error(`expected a configuration DecisionError, got ${String(error)}`);
  }
  throw new Error('expected a configuration DecisionError, but nothing was thrown');
}

const loose = <T>(value: unknown): T => value as T;

describe('parseTarget: string form', () => {
  it('reads "<provider>" as the provider default model', () => {
    expect(parseTarget('gemini')).toStrictEqual({ provider: 'gemini', model: undefined });
  });

  it('splits at the first slash; the model may contain slashes', () => {
    expect(parseTarget('openrouter/typesafe/jev-1.14')).toStrictEqual({ provider: 'openrouter', model: 'typesafe/jev-1.14' });
  });

  it('trims the whole spec and each side of the slash', () => {
    expect(parseTarget('  gemini  ')).toStrictEqual({ provider: 'gemini', model: undefined });
    expect(parseTarget(' jev / jev-1.14.0 ')).toStrictEqual({ provider: 'jev', model: 'jev-1.14.0' });
  });

  it('treats an empty model after the slash as the default model', () => {
    expect(parseTarget('jev/')).toStrictEqual({ provider: 'jev', model: undefined });
    expect(parseTarget('jev/  ')).toStrictEqual({ provider: 'jev', model: undefined });
  });

  it('rejects an empty target and a target without provider', () => {
    expect(configError(() => parseTarget('')).message).toBe('empty target in route');
    expect(configError(() => parseTarget('   ')).message).toBe('empty target in route');
    expect(configError(() => parseTarget('/jev-1.14.0')).message).toBe('target "/jev-1.14.0" has no provider');
    expect(configError(() => parseTarget(' /m')).message).toBe('target " /m" has no provider');
  });
});

describe('parseTarget: object form', () => {
  it('trims provider and model, and treats a blank model as the default', () => {
    expect(parseTarget({ provider: ' jev ', model: ' jev-1.14.0 ' })).toStrictEqual({ provider: 'jev', model: 'jev-1.14.0' });
    expect(parseTarget({ provider: 'jev', model: '  ' })).toStrictEqual({ provider: 'jev', model: undefined });
    expect(parseTarget({ provider: 'jev' })).toStrictEqual({ provider: 'jev', model: undefined });
  });

  it('keeps per-target retry and timeout settings only when given', () => {
    expect(parseTarget({ provider: 'jev', retry: { maxRetries: 0 }, attemptTimeoutMs: 0 })).toStrictEqual({
      provider: 'jev',
      model: undefined,
      retry: { maxRetries: 0 },
      attemptTimeoutMs: 0,
    });
    const plain = parseTarget({ provider: 'jev', model: 'm' });
    expect(Object.keys(plain).sort()).toEqual(['model', 'provider']);
  });

  it('rejects anything without a non-blank string provider, showing the spec', () => {
    expect(configError(() => parseTarget(loose({ provider: 1 }))).message).toBe('invalid target {"provider":1}');
    expect(configError(() => parseTarget(loose({ provider: '  ' }))).message).toBe('invalid target {"provider":"  "}');
    expect(configError(() => parseTarget(loose({ model: 'm' }))).message).toBe('invalid target {"model":"m"}');
    expect(configError(() => parseTarget(loose(null))).message).toBe('invalid target null');
    expect(configError(() => parseTarget(loose(42))).message).toBe('invalid target 42');
  });
});

describe('parseRoute', () => {
  it('parses a comma/whitespace-separated string, ignoring stray separators', () => {
    expect(parseRoute(' gemini, jev/jev-1.14.0\n local/nimble ,')).toStrictEqual([
      { provider: 'gemini', model: undefined },
      { provider: 'jev', model: 'jev-1.14.0' },
      { provider: 'local', model: 'nimble' },
    ]);
  });

  it('parses an array of strings and objects, in order', () => {
    expect(parseRoute(['gemini', { provider: 'jev', model: 'jev-1.14.0', attemptTimeoutMs: 3000 }])).toStrictEqual([
      { provider: 'gemini', model: undefined },
      { provider: 'jev', model: 'jev-1.14.0', attemptTimeoutMs: 3000 },
    ]);
  });

  it('rejects a route that is neither an array nor a string', () => {
    expect(configError(() => parseRoute(loose(42))).message).toBe('route must be an array or a string');
    expect(configError(() => parseRoute(loose({ provider: 'gemini' }))).message).toBe('route must be an array or a string');
  });

  it('rejects an empty route', () => {
    expect(configError(() => parseRoute([])).message).toBe('route must contain at least one target');
    expect(configError(() => parseRoute(' , ')).message).toBe('route must contain at least one target');
  });

  it('allows several models of one provider but not the same target twice', () => {
    expect(parseRoute(['jev/a', 'jev/b', 'jev'])).toHaveLength(3);
    expect(configError(() => parseRoute(['jev/a', ' jev / a '])).message).toBe('duplicate target "jev/a" in route');
    expect(configError(() => parseRoute('gemini gemini/')).message).toBe('duplicate target "gemini" in route');
  });
});

describe('formatTarget', () => {
  it('prints "<provider>" or "<provider>/<model>"', () => {
    expect(formatTarget({ provider: 'gemini', model: undefined })).toBe('gemini');
    expect(formatTarget({ provider: 'openrouter', model: 'typesafe/jev-1.14' })).toBe('openrouter/typesafe/jev-1.14');
  });
});
