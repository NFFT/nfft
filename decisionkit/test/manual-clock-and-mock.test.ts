// Found in review of decisionkit/testing: the default (auto-advancing)
// ManualClock completed each sleep at once, so overlapping sleeps added up and
// a timeout could not cut one short; a multi answered under its own id or a
// misspelled id in a raw respond() passed silently; NaN or negative durations
// corrupted now(); fake timers stalled advance().
import { afterEach, describe, expect, it, vi } from 'vitest';
import { createDecisionClient, q } from '../src/index.js';
import { ManualClock, answer, createMockProvider, flushMicrotasks, respondWith } from '../src/testing.js';

const spam = { spam: q.boolean('Spam?') };

describe('auto-advancing ManualClock behaves like real time', () => {
  it('a timeout cuts a sleep short: the backup answers when it would in real time', async () => {
    const clock = new ManualClock();
    const primary = createMockProvider({ latencyMs: 1000 });
    const backup = createMockProvider({ latencyMs: 400, respond: () => ({ spam: answer.boolean(0.1) }) });
    const client = createDecisionClient({
      providers: { primary, backup },
      route: ['primary', 'backup'],
      clock,
      attemptTimeoutMs: 500,
      timeoutMs: 1200,
      retry: { maxRetries: 0 },
    });
    const start = clock.now();
    const r = await client.decide({ input: 'x', questions: spam });
    expect(r.provider).toBe('backup');
    expect(r.attempts.map((a) => [a.target, a.durationMs, a.error?.code])).toEqual([
      ['primary/mock-model', 500, 'timeout'],
      ['backup/mock-model', 400, undefined],
    ]);
    expect(clock.now() - start).toBe(900);
    expect(r.durationMs).toBe(900);
  });

  it('parallel calls sleep at the same time instead of one after another', async () => {
    const clock = new ManualClock();
    const m = createMockProvider({ latencyMs: 100 });
    const client = createDecisionClient({ providers: { m }, clock, attemptTimeoutMs: 150, retry: { maxRetries: 0 } });
    const start = clock.now();
    const results = await Promise.allSettled([1, 2, 3].map(() => client.decide({ input: 'x', questions: spam })));
    expect(results.map((r) => r.status)).toEqual(['fulfilled', 'fulfilled', 'fulfilled']);
    expect(clock.now() - start).toBe(100);
  });

  it('parallel chunks overlap too', async () => {
    const clock = new ManualClock();
    const m = createMockProvider({ latencyMs: 100, limits: { maxQuestions: 1 } });
    const client = createDecisionClient({ providers: { m }, clock, attemptTimeoutMs: 250, retry: { maxRetries: 0 } });
    const r = await client.decide({ input: 'x', questions: { a: q.boolean('A?'), b: q.boolean('B?'), c: q.boolean('C?') } });
    expect(m.calls).toHaveLength(3);
    expect(r.durationMs).toBe(100);
  });

  it('a hedge starts while the primary is still sleeping, and the faster backup wins', async () => {
    const clock = new ManualClock();
    const primary = createMockProvider({ latencyMs: 1000 });
    const backup = createMockProvider({ latencyMs: 100, respond: () => ({ spam: answer.boolean(0.2) }) });
    const client = createDecisionClient({ providers: { primary, backup }, route: ['primary', 'backup'], clock, hedge: { afterMs: 200 } });
    const r = await client.decide({ input: 'x', questions: spam });
    expect([r.provider, r.hedged, r.durationMs]).toEqual(['backup', true, 300]);
    expect(clock.pendingTimers).toBe(0);
  });

  it('backoff still costs no real time and is recorded', async () => {
    const clock = new ManualClock();
    const m = createMockProvider({ failures: ['server', 'server'] });
    const client = createDecisionClient({ providers: { m }, clock, retry: { jitter: 'none', initialDelayMs: 100 } });
    const started = Date.now();
    const r = await client.decide({ input: 'x', questions: spam });
    expect(r.attempts.map((a) => a.attempt)).toEqual([1, 2, 3]);
    expect(clock.sleeps).toEqual([100, 200]);
    expect(Date.now() - started).toBeLessThan(1000);
  });

  it('timers alone never move time; a sleep wakes at its own time, not at a later timer', async () => {
    const clock = new ManualClock();
    const fired: number[] = [];
    clock.setTimer(() => fired.push(clock.now()), 50);
    clock.setTimer(() => fired.push(clock.now()), 500);
    await flushMicrotasks();
    expect(fired).toEqual([]);
    const start = clock.now();
    await clock.sleep(200);
    expect(clock.now() - start).toBe(200);
    expect(fired).toEqual([start + 50]);
    // Even once everything has settled, the leftover timer does not move time.
    await flushMicrotasks(5);
    expect(clock.now() - start).toBe(200);
    expect(fired).toEqual([start + 50]);
    expect(clock.pendingTimers).toBe(1);
  });

  it.each([
    ['auto-advancing', true],
    ['manual', false],
  ])('%s: timers due at the same instant fire in the order they were scheduled', async (_name, auto) => {
    const clock = new ManualClock(auto);
    const order: string[] = [];
    for (const name of ['first', 'second', 'third']) clock.setTimer(() => order.push(name), 100);
    if (auto) await clock.sleep(100);
    else await clock.advance(100);
    expect(order).toEqual(['first', 'second', 'third']);
  });

  it('an aborted sleep stops the clock where the abort happened', async () => {
    const clock = new ManualClock();
    const controller = new AbortController();
    const start = clock.now();
    clock.setTimer(() => controller.abort(), 30);
    await expect(clock.sleep(1000, controller.signal)).rejects.toBeDefined();
    await flushMicrotasks();
    expect(clock.now() - start).toBe(30);
    expect(clock.pendingTimers).toBe(0);
  });
});

describe('ManualClock durations', () => {
  it('rejects NaN and non-numbers, and treats a negative duration as 0', async () => {
    const clock = new ManualClock(false);
    const start = clock.now();
    expect(() => clock.sleep(Number.NaN)).toThrow(RangeError);
    expect(() => clock.setTimer(() => {}, Number.NaN)).toThrow(/expected a number of milliseconds, got NaN/);
    await expect(clock.advance(Number.NaN)).rejects.toThrow(RangeError);
    await clock.advance(-5);
    expect(clock.now()).toBe(start);
    const auto = new ManualClock();
    await auto.sleep(-5);
    expect(auto.now()).toBe(start);
  });

  describe('with the test runner faking timers', () => {
    afterEach(() => void vi.useRealTimers());
    it('advance() and flushMicrotasks() still resolve', async () => {
      vi.useFakeTimers();
      const clock = new ManualClock(false);
      let fired = false;
      clock.setTimer(() => (fired = true), 10);
      await clock.advance(10);
      await flushMicrotasks();
      expect(fired).toBe(true);
    }, 2000);
  });
});

describe('raw respond() mistakes that would pass silently', () => {
  const uncaught: unknown[] = [];
  const onUncaught = (error: unknown) => void uncaught.push(error);

  async function decideCatchingUncaught(run: () => Promise<unknown>) {
    uncaught.length = 0;
    // Take over from the runner for this test: the mock reports the mistake as uncaught on purpose.
    const listeners = process.listeners('uncaughtException');
    process.removeAllListeners('uncaughtException');
    process.on('uncaughtException', onUncaught);
    try {
      const outcome = await run().then(
        (r) => r,
        (e: unknown) => e,
      );
      await flushMicrotasks();
      return outcome;
    } finally {
      process.off('uncaughtException', onUncaught);
      for (const l of listeners) process.on('uncaughtException', l);
    }
  }

  it('a multi answered under its own id names the per-option ids, even when a backup answers', async () => {
    const primary = createMockProvider({ respond: () => ({ topics: answer.boolean(0.1) }) });
    const client = createDecisionClient({ providers: { primary, backup: createMockProvider() }, route: ['primary', 'backup'] });
    await decideCatchingUncaught(() => client.decide({ input: 'x', questions: { topics: q.multi('Topics?', ['refund', 'delivery']) } }));
    expect(uncaught).toHaveLength(1);
    expect(String(uncaught[0])).toMatch(
      /mock "mock": respond\(\) "topics" is a multi question, which is asked per option: answer "topics\[0\]", "topics\[1\]" with answer.boolean\(p\), or use respondWith\(\)/,
    );
  });

  it('a misspelled id of an unanswered question gets a did-you-mean', async () => {
    const m = createMockProvider({ respond: () => ({ spma: answer.boolean(0.1) }) });
    const client = createDecisionClient({ providers: { m } });
    const outcome = await decideCatchingUncaught(() => client.decide({ input: 'x', questions: spam }));
    expect(String((outcome as Error).message)).toMatch(/respond\(\) answers "spma", which this request does not ask; did you mean "spam"\?/);
    expect(uncaught).toHaveLength(1);
  });

  it('one respond() serving calls that ask different questions is still fine', async () => {
    const m = createMockProvider({ respond: () => ({ spam: answer.boolean(0.1), urgent: answer.boolean(0.9) }) });
    const client = createDecisionClient({ providers: { m } });
    const outcome = await decideCatchingUncaught(() => client.decide({ input: 'x', questions: spam }));
    expect(uncaught).toEqual([]);
    expect((outcome as { answers: { spam: { probability: number } } }).answers.spam.probability).toBe(0.1);
  });

  it('respondWith answers only what each chunk asks', async () => {
    const questions = { a: q.boolean('A?'), b: q.boolean('B?') };
    const m = createMockProvider({ limits: { maxQuestions: 1 }, respond: respondWith(questions, { a: 0.9, b: 0.2 }) });
    const client = createDecisionClient({ providers: { m } });
    const r = await client.decide({ input: 'x', questions });
    expect([r.answers.a.probability, r.answers.b.probability]).toEqual([0.9, 0.2]);
    expect(m.calls.map((c) => c.request.questions.map(([id]) => id))).toEqual([['a'], ['b']]);
  });
});

// Found in a review of the fixes above.
describe('follow-ups', () => {
  it('a timer callback that throws does not stall pending sleeps; the error is raised uncaught', async () => {
    const clock = new ManualClock();
    const uncaught: unknown[] = [];
    const listeners = process.listeners('uncaughtException');
    process.removeAllListeners('uncaughtException');
    const onUncaught = (e: unknown) => void uncaught.push(e);
    process.on('uncaughtException', onUncaught);
    try {
      clock.setTimer(() => {
        throw new Error('assertion inside a timer');
      }, 10);
      const start = clock.now();
      await clock.sleep(100);
      await flushMicrotasks();
      expect(clock.now() - start).toBe(100);
      expect(String(uncaught[0])).toContain('assertion inside a timer');
    } finally {
      process.off('uncaughtException', onUncaught);
      for (const l of listeners) process.on('uncaughtException', l);
    }
  });

  it('a respond() that returns nothing (a bare spy) means the defaults', async () => {
    const respond = vi.fn();
    const client = createDecisionClient({ providers: { m: createMockProvider({ respond }) }, retry: { maxRetries: 0 } });
    const r = await client.decide({ input: 'x', questions: { a: q.boolean('A?') } });
    expect(r.answers.a.probability).toBe(0.8);
    expect(respond).toHaveBeenCalledTimes(1);
  });

  it('a raw respond() answering only some questions works when the request is split into chunks', async () => {
    const questions = { intent_a: q.boolean('A?'), intent_b: q.boolean('B?') };
    const m = createMockProvider({ limits: { maxQuestions: 1 }, respond: () => ({ intent_b: answer.boolean(0.1) }) });
    const r = await createDecisionClient({ providers: { m } }).decide({ input: 'x', questions });
    expect([r.answers.intent_a.probability, r.answers.intent_b.probability]).toEqual([0.8, 0.1]);
  });

  it('providers learn when a request is one chunk of several', async () => {
    const m = createMockProvider({ limits: { maxQuestions: 1 } });
    const chunks: unknown[] = [];
    const spy = createMockProvider({ respond: (_req, ctx) => (chunks.push(ctx.chunk), {}) });
    await createDecisionClient({ providers: { m } }).decide({ input: 'x', questions: { a: q.boolean('A?'), b: q.boolean('B?') } });
    await createDecisionClient({ providers: { spy } }).decide({ input: 'x', questions: { a: q.boolean('A?') } });
    expect(m.calls).toHaveLength(2);
    expect(chunks).toEqual([undefined]);
    const split: unknown[] = [];
    const splitter = createMockProvider({ limits: { maxQuestions: 1 }, respond: (_req, ctx) => (split.push(ctx.chunk), {}) });
    await createDecisionClient({ providers: { splitter }, maxConcurrentChunks: 1 }).decide({ input: 'x', questions: { a: q.boolean('A?'), b: q.boolean('B?') } });
    expect(split).toEqual([{ index: 0, count: 2 }, { index: 1, count: 2 }]);
  });
});
