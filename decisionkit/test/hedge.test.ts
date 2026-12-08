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
