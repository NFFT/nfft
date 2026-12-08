/**
 * What results, errors and hook events report in the less common paths:
 * deadlines, lost hedge races, escalation and provider lifecycle. These are
 * the fields people put on dashboards and in incident timelines.
 */
import { describe, expect, it } from 'vitest';
import { DecisionError, createDecisionClient, q, type HedgeEvent } from '../src/index.js';
import { answer, createMockProvider, type MockProvider } from '../src/testing.js';
import { ManualClock, flushMicrotasks } from './helpers/clock.js';

const request = { input: 'x', questions: { spam: q.boolean('Spam?') } };

/** Answers `probability` after `delay` ms of virtual time; aborts cleanly. */
function timed(clock: ManualClock, name: string, delay: number, probability = 0.9): MockProvider {
  return createMockProvider({
    name,
    respond: (_req, ctx) =>
      new Promise((resolve, reject) => {
        const cancel = clock.setTimer(() => resolve({ spam: answer.boolean(probability) }), delay);
        ctx.signal.addEventListener(
          'abort',
          () => {
            cancel();
            reject(ctx.signal.reason);
          },
          { once: true },
        );
      }),
  });
}

describe('deadlines', () => {
  it('the attempt cut off by the overall deadline is in the error, with the time it ran', async () => {
    const clock = new ManualClock(false);
    const failures: number[] = [];
    const client = createDecisionClient({
      providers: { slow: timed(clock, 'slow', 10_000) },
      clock,
      timeoutMs: 300,
      attemptTimeoutMs: 5_000,
      hooks: { onFailure: (e) => failures.push(e.totalDurationMs) },
    });
    await clock.advance(5_000); // durations are relative to the call's start, not to clock zero
    const outcome = client.decide(request).then(
      () => expect.unreachable(),
      (e: unknown) => e as DecisionError,
    );
    await clock.advance(300);
    const error = await outcome;

    expect(error.code).toBe('timeout');
    expect(error.attempts).toHaveLength(1);
    expect(error.attempts[0]).toMatchObject({ target: 'slow/mock-model', attempt: 1, durationMs: 300, error: { code: 'timeout' } });
    expect(failures).toEqual([300]);
  });
});

describe('hedging', () => {
  it('onHedge names every target still running, and the loser is recorded with its running time', async () => {
    const clock = new ManualClock(false);
    const hedges: HedgeEvent[] = [];
    const client = createDecisionClient({
      providers: { a: timed(clock, 'a', 1_000), b: timed(clock, 'b', 1_000), c: timed(clock, 'c', 50) },
      route: ['a', 'b', 'c'],
      clock,
      hedge: { afterMs: 100, maxParallel: 3 },
      hooks: { onHedge: (e) => hedges.push(e) },
    });
    const pending = client.decide(request);
    await clock.advance(250);
    const result = await pending;

    expect(hedges.map((e) => [e.from.map((t) => t.label), e.to.label])).toEqual([
      [['a/mock-model'], 'b/mock-model'],
      [['a/mock-model', 'b/mock-model'], 'c/mock-model'],
    ]);
    expect(result.provider).toBe('c');
    expect(result.durationMs).toBe(250);
    const losers = result.attempts.filter((a) => a.error?.code === 'aborted');
    expect(losers.map((a) => [a.target, a.durationMs])).toEqual([
      ['a/mock-model', 250],
      ['b/mock-model', 150],
    ]);
  });
});

describe('escalation', () => {
  it('marks only the answered attempts of the unsure target as escalated', async () => {
    const unsure = createMockProvider({ name: 'unsure', failures: ['server'], respond: () => ({ spam: answer.boolean(0.6) }) });
    const sure = createMockProvider({ name: 'sure', respond: () => ({ spam: answer.boolean(0.97) }) });
    const client = createDecisionClient({
      providers: { unsure, sure },
      route: ['unsure', 'sure'],
      retry: { maxRetries: 1, initialDelayMs: 1 },
      escalate: { minConfidence: 0.8 },
    });
    const result = await client.decide(request);

    expect(result.provider).toBe('sure');
    expect(result.attempts.map((a) => [a.target, a.attempt, a.error?.code, a.escalated ?? false])).toEqual([
      ['unsure/mock-model', 1, 'server', false],
      ['unsure/mock-model', 2, undefined, true],
      ['sure/mock-model', 1, undefined, false],
    ]);
  });

  it('onSuccess for a kept unsure answer reports the attempt that produced it', async () => {
    const successes: Array<{ attempt: number; target: string }> = [];
    const unsure = createMockProvider({ name: 'unsure', failures: ['server'], respond: () => ({ spam: answer.boolean(0.6) }) });
    const down = createMockProvider({ name: 'down', failures: ['server', 'server'] });
    const client = createDecisionClient({
      providers: { unsure, down },
      route: ['unsure', 'down'],
      retry: { maxRetries: 1, initialDelayMs: 1 },
      escalate: { minConfidence: 0.8 },
      hooks: { onSuccess: (e) => successes.push({ attempt: e.attempt, target: e.target.label }) },
    });
    const result = await client.decide(request);

    expect(result).toMatchObject({ provider: 'unsure', escalated: true });
    expect(successes).toEqual([{ attempt: 2, target: 'unsure/mock-model' }]);
  });
});

describe('provider lifecycle', () => {
  it('a provider removed and added again under the same name starts with a closed circuit', async () => {
    const client = createDecisionClient({
      providers: { p: createMockProvider({ name: 'p', failures: ['server'] }), backup: createMockProvider({ name: 'backup' }) },
      route: ['p', 'backup'],
      retry: { maxRetries: 0 },
      circuitBreaker: { failureThreshold: 1 },
    });
    await client.decide(request);
    expect(client.status().targets[0]!.circuit.state).toBe('open');

    client.removeProvider('p', { prune: true });
    client.addProvider('p', createMockProvider({ name: 'p' }));
    client.setPrimary('p');
    expect(client.status().targets[0]!.circuit.state).toBe('closed');
    expect((await client.decide(request)).provider).toBe('p');
  });

  it('a rejected updateProvider leaves the old config in place for the next update', () => {
    const client = createDecisionClient({
      providers: { local: { type: 'ollama', baseUrl: 'http://127.0.0.1:9', defaultModel: 'nimble' } },
    });
    // Switching to a type without a default model would strand the route's `local` target.
    expect(() => client.updateProvider('local', { type: 'llamacpp' })).toThrow(/has no model/);
    client.updateProvider('local', { apiKey: 'k2' }); // merges into the ollama config, not the rejected one
    expect(client.getProvider('local')!.defaultModel).toBe('nimble');
    expect(client.status().route).toEqual(['local/nimble']);
  });
});

describe('waiting', () => {
  it('nothing is left scheduled after a hedged call', async () => {
    const clock = new ManualClock(false);
    const client = createDecisionClient({
      providers: { a: timed(clock, 'a', 500), b: timed(clock, 'b', 10) },
      route: ['a', 'b'],
      clock,
      hedge: { afterMs: 100 },
    });
    const pending = client.decide(request);
    await clock.advance(110);
    await pending;
    await flushMicrotasks();
    expect(clock.pendingTimers).toBe(0);
  });
});
