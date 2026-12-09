/**
 * Contracts of `decisionkit/testing` left unpinned (found by mutation
 * testing): ManualClock's ordering of timers, aborts and auto-advanced
 * sleeps; mock latency that outlives an attempt timeout; questions whose ids
 * look like ProviderResponse fields; respondWith's error messages.
 */
import { describe, expect, it } from 'vitest';
import { createDecisionClient, q } from '../../src/index.js';
import { ManualClock, answer, createMockProvider, respondWith } from '../../src/testing.js';

describe('ManualClock', () => {
  it('timers due at the same time fire in the order they were set', async () => {
    const clock = new ManualClock(false);
    const fired: string[] = [];
    clock.setTimer(() => fired.push('first'), 10);
    clock.setTimer(() => fired.push('second'), 10);
    clock.setTimer(() => fired.push('third'), 10);
    await clock.advance(10);
    expect(fired).toEqual(['first', 'second', 'third']);
  });

  it('an auto-advanced sleep fires the timers it passes and leaves later ones pending', async () => {
    const clock = new ManualClock();
    const fired: string[] = [];
    clock.setTimer(() => fired.push('early'), 10);
    clock.setTimer(() => fired.push('late'), 1_000);
    await clock.sleep(20);
    expect(fired).toEqual(['early']);
    expect(clock.pendingTimers).toBe(1);
    await clock.advance(1_000);
    expect(fired).toEqual(['early', 'late']);
  });

  it('sleep with an already-aborted signal rejects with its reason and does not move time', async () => {
    const clock = new ManualClock();
    const controller = new AbortController();
    const reason = new Error('stop');
    controller.abort(reason);
    await expect(clock.sleep(100, controller.signal)).rejects.toBe(reason);
    expect(clock.now()).toBe(1_000_000);
    expect(clock.sleeps).toEqual([100]);
  });

  it('a manual sleep without a signal resolves once time is advanced', async () => {
    const clock = new ManualClock(false);
    let done = false;
    const sleeping = clock.sleep(100).then(() => (done = true));
    await clock.advance(99);
    expect(done).toBe(false);
    await clock.advance(1);
    await sleeping;
    expect(done).toBe(true);
  });
});

describe('createMockProvider', () => {
  it('latency that outlives the attempt timeout (auto-advancing clock) never reaches respond', async () => {
    let responded = 0;
    const slow = createMockProvider({
      latencyMs: 5_000,
      respond: () => {
        responded++;
        return { a: answer.boolean(0.9) };
      },
    });
    const client = createDecisionClient({ providers: { slow }, clock: new ManualClock(), attemptTimeoutMs: 1_000, retry: { maxRetries: 0 } });
    await expect(client.decide({ input: 'x', questions: { a: q.boolean('?') } })).rejects.toMatchObject({
      lastError: { code: 'timeout' },
    });
    expect(slow.calls).toHaveLength(1);
    expect(responded).toBe(0);
  });

  it('respond may answer a question whose id is "raw" or "answers": only a map with both is taken as a full response', async () => {
    for (const id of ['raw', 'answers']) {
      const mock = createMockProvider({ respond: () => ({ [id]: answer.boolean(0.3) }) });
      const client = createDecisionClient({ providers: { mock }, retry: { maxRetries: 0 } });
      const { answers } = await client.decide({ input: 'x', questions: { [id]: q.boolean('?') } });
      expect(answers[id]).toMatchObject({ probability: 0.3, value: false });
    }
  });
});

describe('respondWith errors name what is known', () => {
  it('lists the question ids for an unknown id, and the options for an unknown option', () => {
    const questions = { spam: q.boolean('Spam?'), topics: q.multi('Topics?', ['refund', 'delivery']) };
    expect(() => respondWith(questions, { spma: 0.1 } as never)).toThrow('respondWith: unknown question id "spma" (questions: spam, topics)');
    expect(() => respondWith(questions, { topics: { refnud: 0.9, delivry: 0.1 } } as never)).toThrow(
      'respondWith: "topics" has no option "refnud", "delivry" (options: refund, delivery)',
    );
  });
});
