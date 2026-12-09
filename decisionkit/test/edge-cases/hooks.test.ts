/**
 * What a hook returns is not an error: only a throw or a rejected promise
 * reaches `onHookError`.
 */
import { describe, expect, it } from 'vitest';
import { createDecisionClient, q } from '../../src/index.js';
import { createMockProvider } from '../../src/testing.js';

const request = { input: 'Is this spam?', questions: { spam: q.boolean('Spam?') } };

describe('hook return values', () => {
  it('a hook that returns null, a number or a plain object is not reported to onHookError', async () => {
    const reported: unknown[] = [];
    const client = createDecisionClient({
      providers: { p: createMockProvider() },
      hooks: [{ onAttempt: () => null }, { onAttempt: () => 0 }, { onSuccess: () => ({ ok: true }) }] as never,
      onHookError: (error) => {
        reported.push(error);
      },
    });
    await client.decide(request);
    await new Promise((resolve) => setTimeout(resolve, 0));
    expect(reported).toEqual([]);
  });
});
