/**
 * A route built at runtime (from env values, in JavaScript) may contain
 * entries that are not targets at all; each is a configuration error that
 * shows the entry, never a TypeError from deep inside the parser.
 */
import { describe, expect, it } from 'vitest';
import { DecisionError, createDecisionClient, parseRoute, type DecisionClientConfig } from '../../src/index.js';
import { createMockProvider } from '../../src/testing.js';

function thrown(fn: () => unknown): DecisionError {
  try {
    fn();
  } catch (error) {
    expect(error).toBeInstanceOf(DecisionError);
    return error as DecisionError;
  }
  return expect.unreachable('expected a DecisionError');
}

describe('route entries that are not targets', () => {
  it('an undefined entry (an unset fallback) is a configuration error naming it', () => {
    const error = thrown(() => parseRoute(['gemini', undefined] as never));
    expect(error).toMatchObject({ code: 'configuration', message: 'route entry 1 is empty (a stray comma, or an unset variable?)' });
  });

  it('a hole in the array (a double comma) is reported the same way, not as a TypeError', () => {
    // eslint-disable-next-line no-sparse-arrays
    const error = thrown(() => parseRoute(['gemini', , 'ollama'] as never));
    expect(error).toMatchObject({ code: 'configuration', message: 'route entry 1 is empty (a stray comma, or an unset variable?)' });
  });

  it('the client rejects such a route at construction', () => {
    const config = { providers: { a: createMockProvider() }, route: ['a', undefined] } as unknown as DecisionClientConfig;
    expect(thrown(() => createDecisionClient(config))).toMatchObject({ code: 'configuration' });
  });
});
