import { describe, expect, it } from 'vitest';
import { AllTargetsFailedError, DecisionError, createDecisionClient, q, type DecisionClientConfig } from '../src/index.js';
import { answer, createMockProvider, type MockProvider } from '../src/testing.js';
import { ManualClock, flushMicrotasks } from './helpers/clock.js';

const request = { input: 'Is this spam? WIN A FREE CRUISE', questions: { spam: q.boolean('Is it spam?') } };

/** A provider whose calls stay pending until the test settles them. */
function controllable(name: string, probability: number) {
  const pending: Array<{ resolve: () => void; reject: (e: unknown) => void; aborted: boolean }> = [];
  const provider: MockProvider = createMockProvider({
    name,
    respond: (_req, ctx) =>
      new Promise((resolve, reject) => {
        const entry = {
          resolve: () => resolve({ spam: answer.boolean(probability) }),
          reject,
          aborted: false,
        };
        ctx.signal.addEventListener(
          'abort',
          () => {
            entry.aborted = true;
            reject(ctx.signal.reason);
          },
          { once: true },
        );
        pending.push(entry);
      }),
  });
  return { provider, pending };
}

function setup(providers: Record<string, MockProvider>, extra: Partial<DecisionClientConfig> = {}) {
  const clock = new ManualClock();
  const events: string[] = [];
  const client = createDecisionClient({
    providers,
    route: Object.keys(providers),
    clock,
    random: () => 0,
    retry: { maxRetries: 0 },
    hedge: { afterMs: 100 },
    hooks: {
      onHedge: (e) => events.push(`hedge -> ${e.to.label}`),
      onFallback: (e) => events.push(`fallback ${e.from.label} -> ${e.to.label}`),
      onSuccess: (e) => events.push(`success ${e.target.label}`),
    },
    ...extra,
  });
  return { client, clock, events };
}

describe('hedged requests', () => {
  it('does not hedge when the primary answers in time', async () => {
    const a = controllable('a', 0.9);
    const b = controllable('b', 0.1);
    const { client, clock, events } = setup({ a: a.provider, b: b.provider });

    const pending = client.decide(request);
    await clock.advance(50);
    a.pending[0]!.resolve();
    const result = await pending;

    expect(result.provider).toBe('a');
    expect(b.provider.calls).toHaveLength(0);
    expect(events).toEqual(['success a/mock-model']);
    expect(clock.pendingTimers).toBe(0);
  });

  it('starts the next target after afterMs and takes the first answer, cancelling the loser', async () => {
    const a = controllable('a', 0.9);
    const b = controllable('b', 0.2);
    const { client, clock, events } = setup({ a: a.provider, b: b.provider });

    const pending = client.decide(request);
    await clock.advance(100);
    expect(b.provider.calls).toHaveLength(1);
    b.pending[0]!.resolve();
    const result = await pending;

    expect(result.provider).toBe('b');
    expect(result.answers.spam.probability).toBe(0.2);
    expect(events).toEqual(['hedge -> b/mock-model', 'success b/mock-model']);
    await flushMicrotasks();
    expect(a.pending[0]!.aborted).toBe(true);
    // The loser is recorded as cancelled, and its circuit is not penalized.
    expect(result.attempts.find((x) => x.target === 'a/mock-model')?.error?.code).toBe('aborted');
    expect(client.status().targets.find((t) => t.provider === 'a')?.circuit.consecutiveFailures).toBe(0);
  });

  it('the primary can still win after the hedge started', async () => {
    const a = controllable('a', 0.9);
    const b = controllable('b', 0.2);
    const { client, clock } = setup({ a: a.provider, b: b.provider });
    const pending = client.decide(request);
    await clock.advance(100);
    a.pending[0]!.resolve();
    expect((await pending).provider).toBe('a');
    await flushMicrotasks();
    expect(b.pending[0]!.aborted).toBe(true);
  });

  it('a fast failure launches the next target immediately, without waiting for the hedge delay', async () => {
    const a = createMockProvider({ name: 'a', failures: ['server'] });
    const b = controllable('b', 0.3);
    const { client, events } = setup({ a, b: b.provider });
    const pending = client.decide(request);
    await flushMicrotasks();
    expect(b.provider.calls).toHaveLength(1);
    b.pending[0]!.resolve();
    expect((await pending).provider).toBe('b');
    expect(events).toEqual(['fallback a/mock-model -> b/mock-model', 'success b/mock-model']);
  });

  it('never runs more than maxParallel targets at once', async () => {
    const a = controllable('a', 0.9);
    const b = controllable('b', 0.8);
    const c = controllable('c', 0.7);
    const { client, clock } = setup({ a: a.provider, b: b.provider, c: c.provider }, { hedge: { afterMs: 100, maxParallel: 2 } });

    const pending = client.decide(request);
    await clock.advance(100);
    await clock.advance(500);
    expect([a, b, c].map((x) => x.provider.calls.length)).toEqual([1, 1, 0]);

    a.pending[0]!.reject(new DecisionError({ code: 'overloaded', message: 'busy' }));
    await flushMicrotasks();
    expect(c.provider.calls).toHaveLength(1); // a slot freed up
    c.pending[0]!.resolve();
    expect((await pending).provider).toBe('c');
  });

  it('reports every target when all hedged attempts fail', async () => {
    const a = controllable('a', 0.9);
    const b = controllable('b', 0.8);
    const { client, clock } = setup({ a: a.provider, b: b.provider });
    const pending = client.decide(request).catch((e: unknown) => e);
    await clock.advance(100);
    b.pending[0]!.reject(new DecisionError({ code: 'server', message: 'b down' }));
    a.pending[0]!.reject(new DecisionError({ code: 'server', message: 'a down' }));
    const error = (await pending) as AllTargetsFailedError;
    expect(error).toBeInstanceOf(AllTargetsFailedError);
    expect(error.attempts.map((x) => x.target).sort()).toEqual(['a/mock-model', 'b/mock-model']);
  });

  it('a caller abort cancels every running target', async () => {
    const a = controllable('a', 0.9);
    const b = controllable('b', 0.8);
    const { client, clock } = setup({ a: a.provider, b: b.provider });
    const controller = new AbortController();
    const pending = client.decide(request, { signal: controller.signal }).catch((e: unknown) => e);
    await clock.advance(100);
    controller.abort();
    expect(await pending).toMatchObject({ code: 'aborted' });
    await flushMicrotasks();
    expect([a.pending[0]!.aborted, b.pending[0]!.aborted]).toEqual([true, true]);
  });

  it('can be enabled or disabled per call', async () => {
    const a = controllable('a', 0.9);
    const b = controllable('b', 0.2);
    const { client, clock } = setup({ a: a.provider, b: b.provider }, { hedge: undefined });
    const pending = client.decide(request, { hedge: { afterMs: 10 } });
    await clock.advance(10);
    expect(b.provider.calls).toHaveLength(1);
    b.pending[0]!.resolve();
    expect((await pending).provider).toBe('b');

    const second = client.decide(request, { hedge: false });
    await clock.advance(1000);
    expect(b.provider.calls).toHaveLength(1);
    a.pending[1]!.resolve();
    expect((await second).provider).toBe('a');
  });
});

describe('hedging edge cases', () => {
  it('a target disabled while the hedge timer runs is not hedged to; the call keeps waiting', async () => {
    const a = controllable('a', 0.9);
    const b = controllable('b', 0.2);
    const { client, clock, events } = setup({ a: a.provider, b: b.provider });

    const pending = client.decide(request);
    await clock.advance(50);
    client.disable('b');
    await clock.advance(50);
    a.pending[0]!.resolve();

    expect((await pending).provider).toBe('a');
    expect(b.provider.calls).toHaveLength(0);
    expect(events).toEqual(['success a/mock-model']);
  });

  it('a disabled target between the primary and the hedge target is recorded as skipped', async () => {
    const a = controllable('a', 0.9);
    const b = controllable('b', 0.5);
    const c = controllable('c', 0.2);
    const skipped: string[] = [];
    const { client, clock, events } = setup({ a: a.provider, b: b.provider, c: c.provider });
    client.on({ onTargetSkipped: (e) => skipped.push(e.target.label) });
    client.disable('b');

    const pending = client.decide(request);
    await clock.advance(100);
    c.pending[0]!.resolve();
    const result = await pending;

    expect(result.provider).toBe('c');
    expect(events[0]).toBe('hedge -> c/mock-model');
    expect(skipped).toEqual(['b/mock-model']);
    expect(result.attempts.map((x) => [x.target, x.error?.code])).toEqual([
      ['b/mock-model', 'configuration'],
      ['c/mock-model', undefined],
      ['a/mock-model', 'aborted'],
    ]);
  });

  it('a hedge target failing with a non-fallback error does not discard the primary answer', async () => {
    const a = controllable('a', 0.9);
    const b = createMockProvider({ name: 'b', failures: ['not_found'] });
    const c = controllable('c', 0.2);
    const { client, clock } = setup({ a: a.provider, b, c: c.provider }, { fallbackOn: ['server', 'timeout'] });

    const pending = client.decide(request);
    await clock.advance(100); // b is hedged and fails with not_found
    await clock.advance(500); // no further hedging after a terminal error
    expect(c.provider.calls).toHaveLength(0);
    a.pending[0]!.resolve();

    expect((await pending).provider).toBe('a');
  });

  it('the terminal error is thrown once nothing else can answer', async () => {
    const a = controllable('a', 0.9);
    const b = createMockProvider({ name: 'b', failures: ['not_found'] });
    const { client, clock } = setup({ a: a.provider, b }, { fallbackOn: ['server', 'timeout'] });

    const pending = client.decide(request);
    await clock.advance(100); // b is hedged and fails with not_found
    a.pending[0]!.reject(new DecisionError({ code: 'server', message: 'boom' }));

    // a falls back to b, whose error does not fall back: as in a sequential call.
    await expect(pending).rejects.toMatchObject({ code: 'not_found' });
  });

  it("the earliest target's terminal error wins, as in a sequential call", async () => {
    const a = controllable('a', 0.9);
    const b = createMockProvider({ name: 'b', failures: ['not_found'] });
    const { client, clock } = setup({ a: a.provider, b }, { fallbackOn: ['timeout'] });

    const pending = client.decide(request);
    await clock.advance(100);
    a.pending[0]!.reject(new DecisionError({ code: 'server', message: 'boom' }));

    // A sequential call would have stopped at a's error and never asked b.
    await expect(pending).rejects.toMatchObject({ code: 'server' });
  });

  it('a terminal error stops hedges started after it: their answers are not used', async () => {
    const a = controllable('a', 0.9);
    const b = controllable('b', 0.9);
    const c = controllable('c', 0.95);
    const { client, clock } = setup(
      { a: a.provider, b: b.provider, c: c.provider },
      { hedge: { afterMs: 100, maxParallel: 3 }, fallbackOn: ['timeout'] },
    );

    const pending = client.decide(request);
    await clock.advance(200); // b and c are hedged
    b.pending[0]!.reject(new DecisionError({ code: 'content_blocked', message: 'policy' }));
    await flushMicrotasks();
    expect(c.pending[0]!.aborted).toBe(true); // a sequential call never reaches c
    expect(a.pending[0]!.aborted).toBe(false); // but would have had a's answer

    a.pending[0]!.resolve();
    const result = await pending;
    expect(result.provider).toBe('a');
    expect(result.attempts.map((x) => [x.target, x.error?.code])).toEqual([
      ['b/mock-model', 'content_blocked'],
      ['c/mock-model', 'aborted'],
      ['a/mock-model', undefined],
    ]);
  });

  it('an uncertain answer from a hedge after the terminal target is not returned', async () => {
    const a = controllable('a', 0.6);
    const b = controllable('b', 0.6);
    const c = controllable('c', 0.6);
    const { client, clock } = setup(
      { a: a.provider, b: b.provider, c: c.provider },
      { hedge: { afterMs: 100, maxParallel: 3 }, fallbackOn: ['timeout'], escalate: { minConfidence: 0.8 } },
    );

    const pending = client.decide(request);
    await clock.advance(200);
    c.pending[0]!.resolve(); // unsure, kept as a candidate
    await flushMicrotasks();
    b.pending[0]!.reject(new DecisionError({ code: 'content_blocked', message: 'policy' }));
    await flushMicrotasks();
    a.pending[0]!.resolve(); // unsure too, but a sequential call would end with it

    const result = await pending;
    expect(result.provider).toBe('a');
    expect(result.escalated).toBe(true);
  });

  it('of several unsure answers, the one furthest along the route is kept, whatever the arrival order', async () => {
    const a = controllable('a', 0.6);
    const b = controllable('b', 0.6);
    const c = controllable('c', 0.65);
    const { client, clock } = setup(
      { a: a.provider, b: b.provider, c: c.provider },
      { hedge: { afterMs: 100, maxParallel: 3 }, escalate: { minConfidence: 0.8 } },
    );

    const pending = client.decide(request);
    await clock.advance(200);
    c.pending[0]!.resolve(); // furthest along, but arrives first
    await flushMicrotasks();
    a.pending[0]!.resolve();
    await flushMicrotasks();
    b.pending[0]!.reject(new DecisionError({ code: 'server', message: 'boom', retryable: true }));

    // A sequential call would end with c's answer (a escalates, b fails, c is last).
    expect((await pending).provider).toBe('c');
  });

  it('a slow unsure primary does not override an unsure hedge answer kept from further along', async () => {
    const a = controllable('a', 0.6);
    const b = controllable('b', 0.65);
    const { client, clock } = setup({ a: a.provider, b: b.provider }, { escalate: { minConfidence: 0.8 } });

    const pending = client.decide(request);
    await clock.advance(100); // b is hedged
    b.pending[0]!.resolve(); // unsure, kept while a still runs
    await flushMicrotasks();
    a.pending[0]!.resolve(); // unsure too

    // Sequentially: a escalates to b, and b's answer is the last word.
    const result = await pending;
    expect(result).toMatchObject({ provider: 'b', targetIndex: 1, escalated: true });
  });

  it('the same with a second opinion launched by the hedge', async () => {
    const a = controllable('a', 0.6);
    const b = controllable('b', 0.6);
    const c = controllable('c', 0.65);
    const { client, clock } = setup(
      { a: a.provider, b: b.provider, c: c.provider },
      { hedge: { afterMs: 100, maxParallel: 3 }, escalate: { minConfidence: 0.8 } },
    );

    const pending = client.decide(request);
    await clock.advance(100); // b is hedged
    b.pending[0]!.resolve(); // unsure: c is asked at once
    await flushMicrotasks();
    c.pending[0]!.resolve(); // unsure, the last target
    await flushMicrotasks();
    a.pending[0]!.resolve(); // unsure

    expect((await pending).provider).toBe('c');
  });

  it('an unsure answer recorded after the terminal target does not outrank an earlier one', async () => {
    const a = controllable('a', 0.6);
    const b = controllable('b', 0.6);
    const c = controllable('c', 0.6);
    const { client, clock } = setup(
      { a: a.provider, b: b.provider, c: c.provider },
      { hedge: { afterMs: 100, maxParallel: 3 }, fallbackOn: ['timeout'], escalate: { minConfidence: 0.8 } },
    );

    const pending = client.decide(request);
    await clock.advance(200);
    a.pending[0]!.resolve(); // kept
    await flushMicrotasks();
    c.pending[0]!.resolve(); // kept too, for now
    await flushMicrotasks();
    b.pending[0]!.reject(new DecisionError({ code: 'content_blocked', message: 'policy' }));

    // b ends the route: c's answer is one a sequential call never gets.
    expect((await pending).provider).toBe('a');
  });

  it('escalation starts the second opinion at once when a hedge slot is free, and names it', async () => {
    const a = controllable('a', 0.9);
    const b = controllable('b', 0.6);
    const c = controllable('c', 0.95);
    const escalations: string[] = [];
    const { client, clock } = setup(
      { a: a.provider, b: b.provider, c: c.provider },
      { hedge: { afterMs: 100, maxParallel: 3 }, escalate: { minConfidence: 0.8 } },
    );
    client.on({ onEscalate: (e) => escalations.push(`${e.from.label} -> ${e.to?.label}`) });

    const pending = client.decide(request);
    await clock.advance(100);
    b.pending[0]!.resolve();
    await flushMicrotasks();

    expect(c.provider.calls).toHaveLength(1); // no waiting for another hedge timer
    expect(escalations).toEqual(['b/mock-model -> c/mock-model']);
    c.pending[0]!.resolve();
    expect((await pending).provider).toBe('c');
  });

  it('when the primary escalates while a hedge target runs, that target gives the second opinion', async () => {
    const a = controllable('a', 0.6);
    const b = controllable('b', 0.95);
    const c = controllable('c', 0.9);
    const escalations: string[] = [];
    const { client, clock } = setup({ a: a.provider, b: b.provider, c: c.provider }, { escalate: { minConfidence: 0.8 } });
    client.on({ onEscalate: (e) => escalations.push(`${e.from.label} -> ${e.to?.label}`) });

    const pending = client.decide(request);
    await clock.advance(100);
    a.pending[0]!.resolve();
    await flushMicrotasks();
    expect(escalations).toEqual(['a/mock-model -> b/mock-model']);
    expect(c.provider.calls).toHaveLength(0);
    b.pending[0]!.resolve();

    expect((await pending).provider).toBe('b');
  });

  it('a provider returning malformed limits is skipped, not a crash', async () => {
    const broken = createMockProvider({ name: 'broken' });
    broken.limits = () => ({}) as never;
    const b = createMockProvider({ name: 'b', respond: () => ({ spam: answer.boolean(0.3) }) });
    const { client } = setup({ broken, b }, { hedge: undefined });

    const result = await client.decide(request);

    expect(result.provider).toBe('b');
    expect(result.attempts[0]).toMatchObject({ target: 'broken/mock-model', skipped: true, error: { code: 'configuration' } });
  });

  it("a chunk's success is not relabelled when the caller aborts during a sibling's backoff", async () => {
    const primary = createMockProvider({
      name: 'p',
      limits: { maxQuestions: 1 },
      respond: (req) => {
        if (req.questions[0]![0] === 'b') throw new DecisionError({ code: 'server', message: 'boom' });
        return {};
      },
    });
    const clock = new ManualClock();
    clock.autoAdvanceSleeps = false;
    const client = createDecisionClient({
      providers: { primary },
      clock,
      retry: { maxRetries: 2, initialDelayMs: 1000, jitter: 'none' },
    });
    const controller = new AbortController();

    const pending = client.decide({ input: 'x', questions: { a: q.boolean('A?'), b: q.boolean('B?') } }, { signal: controller.signal });
    await flushMicrotasks();
    controller.abort();
    const error = (await pending.catch((e: unknown) => e)) as DecisionError;

    expect(error.code).toBe('aborted');
    const trail = error.attempts.map((x) => [x.chunk, x.attempt, x.error?.code]);
    expect(trail.sort((x, y) => Number(x[0]) - Number(y[0]))).toEqual([
      [0, 1, undefined],
      [1, 1, 'server'],
    ]);
  });
});

describe('hedging with escalation keeps the sequential answer', () => {
  it('an uncertain hedge answer waits for the slower primary instead of cancelling it', async () => {
    const a = controllable('a', 0.97);
    const b = controllable('b', 0.55);
    const { client, clock } = setup({ a: a.provider, b: b.provider }, { escalate: { minConfidence: 0.8 } });

    const pending = client.decide(request);
    await clock.advance(100); // b is hedged
    b.pending[0]!.resolve(); // uncertain: not good enough to beat a
    await flushMicrotasks();
    expect(a.pending[0]!.aborted).toBe(false);

    a.pending[0]!.resolve();
    const result = await pending;
    expect(result.provider).toBe('a');
    expect(result.answers.spam.confidence).toBeCloseTo(0.97);
    expect(result.hedged).toBe(true);
  });

  it('returns the hedge answer as escalated when the primary then fails', async () => {
    const a = controllable('a', 0.97);
    const b = controllable('b', 0.55);
    const { client, clock } = setup({ a: a.provider, b: b.provider }, { escalate: { minConfidence: 0.8 } });

    const pending = client.decide(request);
    await clock.advance(100);
    b.pending[0]!.resolve();
    await flushMicrotasks();
    a.pending[0]!.reject(new DecisionError({ code: 'server', message: 'boom', retryable: true }));

    const result = await pending;
    expect(result.provider).toBe('b');
    expect(result.escalated).toBe(true);
  });
});
