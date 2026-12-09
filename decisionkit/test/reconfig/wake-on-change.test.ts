/**
 * A call waiting for a disabled later target is woken by every change that can
 * make one usable: enable(), and provider additions and updates.
 */
import { describe, expect, it } from 'vitest';
import { createDecisionClient } from '../../src/index.js';
import { ManualClock, flushMicrotasks } from '../helpers/clock.js';
import { request, scripted } from './helpers.js';

function setup() {
  const clock = new ManualClock(false);
  const a = scripted('a');
  const b = scripted('b');
  const client = createDecisionClient({
    providers: { a: a.provider, b: b.provider },
    route: ['a', 'b'],
    clock,
    retry: { maxRetries: 0 },
    hedge: { afterMs: 100 },
  });
  return { clock, a, b, client };
}

describe('a later target that becomes usable mid-call is hedged to', () => {
  it('enable() wakes the waiting call', async () => {
    const { clock, a, b, client } = setup();
    client.disable('b');
    const p = client.decide(request);
    await clock.advance(50);
    client.enable('b');
    await clock.advance(50);
    expect(b.pending).toHaveLength(1);
    b.pending[0]!.resolve();
    expect((await p).provider).toBe('b');
    expect(a.pending[0]!.aborted).toBe(true);
  });

  it('removeProvider + addProvider (the provider starts enabled) wakes the waiting call', async () => {
    const { clock, a, client } = setup();
    client.disable('b');
    const p = client.decide(request);
    await clock.advance(50);
    client.removeProvider('b', { prune: true });
    const b2 = scripted('b');
    client.addProvider('b', b2.provider);
    expect(client.status().disabled).toEqual([]);
    await clock.advance(100);
    // DESIGN: "a target enabled mid-call is hedged to at the usual time".
    expect(b2.pending).toHaveLength(1);
    a.pending[0]!.resolve();
    await p;
  });

  it('updateProvider moving the route entry off a disabled label wakes the waiting call', async () => {
    const { clock, a, b, client } = setup();
    client.disable('b/mock-model');
    const p = client.decide(request);
    await clock.advance(50);
    client.updateProvider('b', { ...b.provider, defaultModel: 'v2' } as never);
    expect(client.status().targets.find((t) => t.provider === 'b')!.enabled).toBe(true);
    await clock.advance(100);
    expect(b.pending).toHaveLength(1);
    a.pending[0]!.resolve();
    await p;
  });

  it('after the call ends no wake listener is left behind', async () => {
    const { clock, a, client } = setup();
    client.disable('b');
    const p = client.decide(request);
    await clock.advance(50);
    a.pending[0]!.resolve();
    await p;
    expect((client as unknown as { onTargetsChanged: Set<unknown> }).onTargetsChanged.size).toBe(0);
    await flushMicrotasks();
  });
});
