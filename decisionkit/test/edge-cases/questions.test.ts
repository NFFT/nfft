/**
 * The "you passed a set of questions" hint is for exactly that mistake: an
 * object whose every value is a typed question. Any other malformed
 * question gets the error that describes what is wrong with it.
 */
import { describe, expect, it } from 'vitest';
import { DecisionError, createDecisionClient, q } from '../../src/index.js';
import { createMockProvider } from '../../src/testing.js';

async function rejected(promise: Promise<unknown>): Promise<DecisionError> {
  const error = await promise.then(
    () => expect.unreachable('expected a rejection'),
    (e: unknown) => e,
  );
  expect(error).toBeInstanceOf(DecisionError);
  return error as DecisionError;
}

describe('a question without a type', () => {
  it.each([
    ['missing its type', { instructions: 'Spam?' }, /questions\.d: unknown question type undefined/],
    ['empty', {}, /questions\.d: instructions must be a non-empty string/],
    ['whose values are objects without a type', { options: ['a', 'b'], meta: {} }, /questions\.d: instructions must be a non-empty string/],
    ['holding a null', { spam: q.boolean('Spam?'), angry: null }, /questions\.d: instructions must be a non-empty string/],
    ['mixing a question with other values', { spam: q.boolean('Spam?'), instructions: 'Angry?' }, /questions\.d: unknown question type undefined/],
  ])('%s is reported as such, not as a set of questions', async (_, question, message) => {
    const a = createMockProvider();
    const client = createDecisionClient({ providers: { a } });
    const error = await rejected(client.decide({ input: 'x', questions: { d: question as never } }));
    expect(error.code).toBe('invalid_request');
    expect(error.message).toMatch(message);
    expect(error.message).not.toMatch(/set of questions/);
    expect(a.calls).toHaveLength(0);
  });
});
