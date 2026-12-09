/**
 * Hooks that subscribe or unsubscribe while an event is being emitted.
 */
import { describe, expect, it } from 'vitest';
import { createDecisionClient } from '../../src/index.js';
import { createMockProvider } from '../../src/testing.js';
import { ManualClock, flushMicrotasks } from '../helpers/clock.js';
import { request, scripted } from './helpers.js';

describe('hook list mutation during emit', () => {
  it('a hook that unsubscribes itself (once-pattern) does not stop later hooks from seeing the event', async () => {
    const client = createDecisionClient({ providers: { a: createMockProvider() }, route: ['a'] });
    const seen: string[] = [];
    const off = client.on({ onSuccess: () => { seen.push('A'); off(); } });
    client.on({ onSuccess: () => seen.push('B') });
    await client.decide(request);
    expect(seen).toEqual(['A', 'B']);
  });

  it('a hook subscribed from inside a hook does not receive the event that is being emitted', async () => {
    const client = createDecisionClient({ providers: { a: createMockProvider() }, route: ['a'] });
    const seen: string[] = [];
    client.on({ onSuccess: () => { seen.push('A'); client.on({ onSuccess: () => seen.push('late') }); } });
    await client.decide(request);
    expect(seen).toEqual(['A']);
  });
});

describe('reconfiguration from hooks', () => {
  it('onFallback disabling its `to` target: the event names a target that is then skipped', async () => {
    const a = createMockProvider({ failures: ['server'] });
    const b = createMockProvider();
    const c = createMockProvider();
    const client = createDecisionClient({ providers: { a, b, c }, route: ['a', 'b', 'c'], retry: { maxRetries: 0 } });
    const tos: string[] = [];
    client.on({ onFallback: (e) => { tos.push(e.to.label); client.disable(e.to.provider); } });
    const r = await client.decide(request);
    expect(r.provider).toBe('c');
    // Reported fallback went to b, but b was skipped: no onFallback b -> c is emitted (skips hand over silently).
    expect(tos).toEqual(['b/mock-model']);
  });

  it('onAttempt calling setRoute/configure/removeProvider(prune) of a later target: call keeps going, status coherent', async () => {
    const clock = new ManualClock();
    const a = createMockProvider({ failures: ['server', 'server'] });
    const b = createMockProvider();
    const c = createMockProvider();
    const client = createDecisionClient({ providers: { a, b, c }, route: ['a', 'b', 'c'], retry: { maxRetries: 1, jitter: 'none' }, clock });
    let n = 0;
    client.on({
      onAttempt: () => {
        n++;
        if (n === 1) client.setRoute(['c', 'b']);
        if (n === 2) client.configure({ retry: { maxRetries: 5 }, hedge: { afterMs: 1 } });
        if (n === 2) client.removeProvider('b', { prune: true });
      },
    });
    const r = await client.decide(request);
    expect(r.provider).toBe('c');
    expect(r.attempts.map((x) => [x.target, x.attempt, x.skipped ?? false])).toEqual([
      ['a/mock-model', 1, false],
      ['a/mock-model', 2, false],
      ['b', 0, true],
      ['c/mock-model', 1, false],
    ]);
    expect(client.status().route).toEqual(['c/mock-model']);
  });

  it('every hook throwing and rejecting, plus onHookError throwing: a hedged + escalated call still resolves', async () => {
    const clock = new ManualClock(false);
    const a = scripted('a');
    const b = scripted('b');
    const errs: string[] = [];
    const boom = (name: string) => () => { throw new Error(name); };
    const reject = (name: string) => () => Promise.reject(new Error(name));
    const client = createDecisionClient({
      providers: { a: a.provider, b: b.provider },
      route: ['a', 'b'],
      clock,
      hedge: { afterMs: 10 },
      escalate: { minConfidence: 0.8 },
      onHookError: (e, h) => { errs.push(h); throw new Error('handler'); },
      hooks: [
        { onAttempt: boom('x'), onAttemptFailed: boom('x'), onTargetSkipped: boom('x'), onFallback: boom('x'), onEscalate: boom('x'), onHedge: boom('x'), onSuccess: boom('x'), onFailure: boom('x') },
        { onAttempt: reject('x'), onAttemptFailed: reject('x'), onTargetSkipped: reject('x'), onFallback: reject('x'), onEscalate: reject('x'), onHedge: reject('x'), onSuccess: reject('x'), onFailure: reject('x') },
      ],
    });
    const p = client.decide(request);
    await clock.advance(10);
    expect(a.pending).toHaveLength(1);
    expect(b.pending).toHaveLength(1);
    b.pending[0]!.resolve(0.55); // unsure: escalation waits for a
    await flushMicrotasks();
    a.pending[0]!.resolve(0.95);
    const r = await p;
    expect(r.provider).toBe('a');
    await flushMicrotasks();
    expect(new Set(errs)).toEqual(new Set(['onAttempt', 'onHedge', 'onEscalate', 'onSuccess']));
  });
});
