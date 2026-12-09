/**
 * The inherited-method check (hooks defined as class methods) looks at
 * methods only, and only where the instance would actually find them.
 */
import { describe, expect, it } from 'vitest';
import { checkOptionKeys } from '../../src/core/options.js';
import { createDecisionClient } from '../../src/index.js';
import { createMockProvider } from '../../src/testing.js';

describe('checkOptionKeys with inherited: true', () => {
  const known = ['alpha', 'beta'];

  it('ignores non-function values on a prototype', () => {
    const value = Object.create({ gamma: 1, delta: 'x' }) as object;
    expect(() => checkOptionKeys('x', value, known, { inherited: true })).not.toThrow();
  });

  it('skips an inherited method shadowed by an own property of the same name', () => {
    const value = Object.assign(Object.create({ gamma() {} }) as object, { gamma: undefined });
    expect(() => checkOptionKeys('x', value, known, { inherited: true })).not.toThrow();
  });
});

describe('on() with a class instance', () => {
  it('an instance can switch off a misspelt inherited hook by shadowing it', () => {
    class Metrics {
      onSucess(): void {}
    }
    const client = createDecisionClient({ providers: { p: createMockProvider() } });
    expect(() => client.on(new Metrics() as never)).toThrow(/unknown option "onSucess" \(did you mean "onSuccess"\?\)/);
    const disabled = Object.assign(new Metrics(), { onSucess: undefined });
    expect(() => client.on(disabled as never)).not.toThrow();
  });
});
