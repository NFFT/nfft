/**
 * Circuit generations and runtime routing controls that earlier suites left
 * unpinned (found by mutation testing): stale permits after an open + reset,
 * which names disable() accepts, what removeProvider() leaves disabled, and
 * that policy lists are copied when stored.
 */
import { describe, expect, it } from 'vitest';
import { DecisionError, createDecisionClient, q } from '../../src/index.js';
import { answer, createMockProvider } from '../../src/testing.js';
import { ManualClock } from '../helpers/clock.js';
import { request, scripted } from '../reconfig/helpers.js';

const serverError = () => new DecisionError({ code: 'server', message: 'boom', retryable: true });

describe('circuit breaker generations', () => {
  it('a request admitted before the circuit opened and was reset cannot re-open the reset circuit', async () => {
    const clock = new ManualClock(false);
    const a = scripted('a');
    const client = createDecisionClient({
      providers: { a: a.provider, b: createMockProvider() },
      route: ['a', 'b'],
      clock,
      retry: { maxRetries: 0 },
      attemptTimeoutMs: Infinity,
      timeoutMs: Infinity,
      circuitBreaker: { failureThreshold: 1 },
    });
    const slow = client.decide(request); // admitted while closed, still in flight
    await clock.advance(0);
    a.failNext(1);
    expect((await client.decide(request)).provider).toBe('b'); // opens a's circuit
    expect(client.status().targets.find((t) => t.provider === 'a')!.circuit.state).toBe('open');
    client.resetCircuits('a');

    a.pending[0]!.reject(serverError());
    expect((await slow).provider).toBe('b');
    // The late failure belongs to the circuit's previous life: the reset circuit stays closed.
    expect(client.status().targets.find((t) => t.provider === 'a')!.circuit).toEqual({ state: 'closed', consecutiveFailures: 0 });
    const next = client.decide(request);
    await clock.advance(0);
    expect(a.pending).toHaveLength(2);
    a.pending[1]!.resolve();
    expect((await next).provider).toBe('a');
  });
});

describe('disable() names', () => {
  it('accepts a target that only a named route (not the active one) lists, and the route then skips it', async () => {
    const a = createMockProvider({ defaultModel: 'a-1' });
    const client = createDecisionClient({ providers: { a, b: createMockProvider() }, route: ['a'], routes: { spare: ['a/a-2', 'b'] }, retry: { maxRetries: 0 } });
    client.disable('a/a-2');
    expect(client.status().disabled).toEqual(['a/a-2']);
    const result = await client.decide(request, { route: 'spare' });
    expect(result.provider).toBe('b');
    expect(result.attempts[0]).toMatchObject({ target: 'a/a-2', skipped: true, error: { code: 'disabled' } });
    expect(a.calls).toHaveLength(0);
  });

  it('a disabled target stays addressable after it left every route: disable again, resetCircuits and enable accept it', () => {
    const client = createDecisionClient({ providers: { a: createMockProvider(), b: createMockProvider() }, route: ['a/x', 'b'] });
    client.disable('a/x');
    client.setRoute(['b']);
    expect(() => client.disable('a/x')).not.toThrow();
    expect(() => client.resetCircuits('a/x')).not.toThrow();
    expect(client.status().disabled).toEqual(['a/x']);
    client.enable('a/x');
    expect(client.status().disabled).toEqual([]);
    // Once enabled and out of every route it is unknown again: a typo guard, not a leak.
    expect(() => client.disable('a/x')).toThrow(/unknown target "a\/x"/);
  });
});

describe('removeProvider()', () => {
  it("clears only the removed provider's disable entries; other providers and targets stay disabled", async () => {
    const c = createMockProvider();
    const client = createDecisionClient({
      providers: { a: createMockProvider(), b: createMockProvider(), c },
      route: ['a', 'b', 'c'],
      retry: { maxRetries: 0 },
    });
    client.disable('a');
    client.disable('b');
    client.disable('c/mock-model');
    client.removeProvider('a', { prune: true });
    expect(client.status().disabled).toEqual(['b', 'c/mock-model']);
    await expect(client.decide(request)).rejects.toMatchObject({ code: 'all_targets_failed' });
    expect(c.calls).toHaveLength(0);
  });
});

describe('policies are copied when stored', () => {
  it("mutating the escalate.questions array after configuring changes neither status() nor which answers escalate", async () => {
    const unsure = createMockProvider({ respond: () => ({ spam: answer.boolean(0.6) }) });
    const sure = createMockProvider({ respond: () => ({ spam: answer.boolean(0.99) }) });
    const questions = ['spam'];
    const client = createDecisionClient({
      providers: { unsure, sure },
      route: ['unsure', 'sure'],
      escalate: { minConfidence: 0.9, questions },
    });
    questions.splice(0, 1, 'other');
    expect(client.status().settings.escalate).toEqual({ minConfidence: 0.9, questions: ['spam'] });
    const result = await client.decide({ input: 'x', questions: { spam: q.boolean('Spam?'), other: q.boolean('Other?') } });
    expect(result.provider).toBe('sure');
    expect(result.escalated).toBe(true);
  });
});

describe('hooks objects', () => {
  it('may carry helper functions whose names merely contain a hook name (e.g. _onSuccess)', () => {
    const client = createDecisionClient({ providers: { a: createMockProvider() } });
    const hooks = { onSuccess() {}, _onSuccess() {}, retryonError() {} };
    expect(() => client.on(hooks)).not.toThrow();
    // A real near miss at the start is still caught.
    expect(() => client.on({ onSucess() {} } as never)).toThrow(/did you mean "onSuccess"/);
  });
});
