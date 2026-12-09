/**
 * The unknown-option check and its "did you mean" hints. A wrong hint is
 * worse than none (it sends the user to the wrong option), so the ranking
 * rules are pinned here case by case.
 */
import { describe, expect, it } from 'vitest';
import { checkOptionKeys, editDistance, suggest } from '../../src/core/options.js';

describe('editDistance', () => {
  it.each([
    ['', '', 0],
    ['', 'abc', 3],
    ['abc', '', 3],
    ['abc', 'abc', 0],
    ['abc', 'abd', 1], // substitution
    ['abc', 'abcd', 1], // insertion
    ['abcd', 'abc', 1], // deletion
    ['lable', 'label', 1], // adjacent swap at the end
    ['albel', 'label', 1], // adjacent swap at the start
    ['ab', 'ba', 1],
    ['abc', 'ca', 3], // the restricted (optimal string alignment) distance
    ['kitten', 'sitting', 3],
    ['maxretry', 'maxretries', 3],
    ['aab', 'aba', 1],
  ])('%j → %j is %i', (a, b, distance) => {
    expect(editDistance(a, b)).toBe(distance);
    expect(editDistance(b, a)).toBe(distance);
  });
});

describe('suggest', () => {
  it.each([
    ['BASEURL', ['apiKey', 'baseUrl'], 'baseUrl'], // case only
    ['rout', ['routes', 'route'], 'route'], // one edit beats two
    ['lable', ['label', 'description'], 'label'], // a swap is one edit
    ['tmout', ['timeoutMs', 'timeout'], 'timeout'], // two edits: a third of the longer name
    ['maxRetry', ['maxRetries', 'maxRetryAfterMs'], 'maxRetries'], // a shared stem allows a third edit
    ['callxyz', ['callabc'], 'callabc'], // a stem of exactly four letters counts
    ['desc', ['value', 'description'], 'description'], // abbreviation of one key
    ['ab_c', ['abxc', 'abyc'], 'abxc'], // a tie keeps the first
  ])('%j among %j → %j', (key, known, expected) => {
    expect(suggest(key, known)).toBe(expected);
  });

  it.each([
    ['ab', ['xy']], // two edits on a two-letter name is a different name
    ['ac', ['ab']], // even one edit is too many for two letters
    ['baseDelayMs', ['initialDelayMs', 'maxDelayMs']], // three edits without a shared stem
    ['abcxyz', ['abcpqr']], // a three-letter stem does not allow a third edit
    ['desc', ['description', 'descriptor']], // ambiguous abbreviation
    ['des', ['description']], // too short to be an abbreviation
    ['online', ['onFailure', 'onHedge', 'onSuccess']],
  ])('%j among %j → no hint', (key, known) => {
    expect(suggest(key, known)).toBeUndefined();
  });
});

describe('checkOptionKeys', () => {
  const known = ['alpha', 'beta'];

  it('ignores values that are not plain objects', () => {
    for (const value of ['alphabet', 42, null, undefined, ['x'], () => {}]) {
      expect(() => checkOptionKeys('x', value, known)).not.toThrow();
    }
  });

  it('checks own keys only, unless asked to include inherited methods', () => {
    class Options {
      alpha = 1;
      gamma() {
        return 0;
      }
    }
    expect(() => checkOptionKeys('x', new Options(), known)).not.toThrow();
    expect(() => checkOptionKeys('x', new Options(), known, { inherited: true })).toThrow(/x: unknown option "gamma"/);
  });

  it('walks the whole class chain, skips constructors and never runs getters', () => {
    let getterRan = false;
    class Base {
      betta() {}
      get computed() {
        getterRan = true;
        return 1;
      }
    }
    class Derived extends Base {
      alpha() {}
    }
    expect(() => checkOptionKeys('x', new Derived(), known, { inherited: true })).toThrow(/unknown option "betta" \(did you mean "beta"\?\)/);
    expect(getterRan).toBe(false);
    class Clean extends Base {
      override betta() {}
    }
    expect(() => checkOptionKeys('x', new Clean(), [...known, 'betta'], { inherited: true })).not.toThrow();
  });

  it('applies limits the check; ignore and undefined values pass; advice replaces the hint', () => {
    expect(() => checkOptionKeys('x', { alfa: 1, label: 'x' }, known, { applies: (key) => key !== 'alfa', ignore: ['label'] })).not.toThrow();
    expect(() => checkOptionKeys('x', { alfa: undefined }, known)).not.toThrow();
    expect(() => checkOptionKeys('x', { alfa: 1 }, known, { advice: { alfa: 'see the docs' } })).toThrow(
      'x: unknown option "alfa" (see the docs); known options: alpha, beta',
    );
    expect(() => checkOptionKeys('x', { alpah: 1 }, known)).toThrow('x: unknown option "alpah" (did you mean "alpha"?); known options: alpha, beta');
    expect(() => checkOptionKeys('x', { zzz: 1 }, known)).toThrow('x: unknown option "zzz"; known options: alpha, beta');
  });

  it('throws a configuration error by default, or the code asked for', () => {
    expect(() => checkOptionKeys('x', { zzz: 1 }, known)).toThrow(expect.objectContaining({ code: 'configuration' }));
    expect(() => checkOptionKeys('x', { zzz: 1 }, known, { code: 'invalid_request' })).toThrow(expect.objectContaining({ code: 'invalid_request' }));
  });
});
