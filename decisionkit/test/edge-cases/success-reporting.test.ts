/**
 * What onSuccess reports about the answer returned when other targets ran
 * too (found by mutation testing): the winner's own attempt number, and the
 * same attempt for an unsure answer whether it is returned at once or after
 * a failed second opinion.
 */
import { describe, expect, it } from 'vitest';
import { DecisionError, createDecisionClient, q, type SuccessEvent } from '../../src/index.js';
import { answer, createMockProvider } from '../../src/testing.js';
import { ManualClock } from '../helpers/clock.js';
import { request, scripted } from '../reconfig/helpers.js';

describe('onSuccess attempt', () => {
  it("is the winner's attempt number, not that of a hedge whose retry failed at the same moment", async () => {
    const clock = new ManualClock(false);
    const a = scripted('a');
    const b = scripted('b');
    const successes: SuccessEvent[] = [];
    const client = createDecisionClient({
      providers: { a: a.provider, b: b.provider },
      route: ['a', 'b'],
      clock,
      hedge: { afterMs: 100 },
      retry: { maxRetries: 1, initialDelayMs: 10, jitter: 'none' },
      attemptTimeoutMs: Infinity,
      timeoutMs: Infinity,
      hooks: { onSuccess: (e) => successes.push(e) },
    });
    b.failNext(1);
    const pending = client.decide(request);
    await clock.advance(200); // b hedged at t=100, failed attempt 1, attempt 2 now in flight
    expect(b.pending).toHaveLength(1);
    // Both settle in the same tick: b's failed attempt is recorded while a's answer is being finalized.
    a.pending[0]!.resolve();
    b.pending[0]!.reject(new DecisionError({ code: 'server', message: 'boom', retryable: true }));
    const result = await pending;
    expect(result.provider).toBe('a');
    expect(successes).toHaveLength(1);
    expect(successes[0]).toMatchObject({ target: { label: 'a/mock-model' }, attempt: 1, hedged: true });
  });

  it('an unsure answer kept after the second opinion failed reports the attempt it would report if returned at once', async () => {
    // Two chunks (one question per request); the first chunk's first attempt fails and is retried.
    const questions = { x: q.boolean('X?'), y: q.boolean('Y?') };
    const run = async (escalate: boolean) => {
      const unsure = createMockProvider({ limits: { maxQuestions: 1 }, failures: ['server'], respond: () => ({ x: answer.boolean(0.6), y: answer.boolean(0.6) }) });
      const events: SuccessEvent[] = [];
      const client = createDecisionClient({
        providers: { unsure, other: createMockProvider({ failures: ['invalid_request'] }) },
        route: escalate ? ['unsure', 'other'] : ['unsure'],
        clock: new ManualClock(),
        retry: { maxRetries: 1, jitter: 'none' },
        escalate: escalate && { minConfidence: 0.9 },
        hooks: { onSuccess: (e) => events.push(e) },
      });
      const result = await client.decide({ input: 'x', questions });
      expect(result.provider).toBe('unsure');
      expect(result.escalated).toBe(escalate);
      return events[0]!.attempt;
    };
    const direct = await run(false);
    expect(await run(true)).toBe(direct);
  });
});

describe('onSuccess.durationMs is the target\'s whole time, however the answer is returned', () => {
  const run = async (route: string[]) => {
    const unsure = createMockProvider({ failures: ['server'], latencyMs: 50, respond: () => ({ x: answer.boolean(0.6) }) });
    const other = createMockProvider({ failures: ['invalid_request'] });
    const events: Array<{ attempt: number; durationMs: number; totalDurationMs: number }> = [];
    const client = createDecisionClient({
      providers: { unsure, other },
      route,
      clock: new ManualClock(),
      retry: { maxRetries: 1, jitter: 'none', initialDelayMs: 1000 },
      escalate: { minConfidence: 0.9 },
      hooks: { onSuccess: ({ attempt, durationMs, totalDurationMs }) => events.push({ attempt, durationMs, totalDurationMs }) },
    });
    await client.decide({ input: 'x', questions: { x: q.boolean('?') } });
    return events;
  };

  it('an unsure answer kept after a failed second opinion reports what it would have at once', async () => {
    const direct = await run(['unsure']);
    expect(direct).toEqual([{ attempt: 2, durationMs: 1100, totalDurationMs: 1100 }]);
    expect(await run(['unsure', 'other'])).toEqual(direct);
  });
});
