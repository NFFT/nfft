/**
 * onEscalate names a running hedge as it was launched, even after a provider
 * update re-resolves its route entry.
 */
import { describe, expect, it } from 'vitest';
import { createDecisionClient } from '../../src/index.js';
import { ManualClock, flushMicrotasks } from '../helpers/clock.js';
import { request, scripted } from './helpers.js';

describe('events name the target that ran', () => {
  it('onEscalate.to names the running hedge as launched, not as re-resolved after updateProvider', async () => {
    const clock = new ManualClock(false);
    const a = scripted('a');
    const b = scripted('b');
    const client = createDecisionClient({
      providers: { a: a.provider, b: b.provider },
      route: ['a', 'b'],
      clock,
      retry: { maxRetries: 0 },
      hedge: { afterMs: 10 },
      escalate: { minConfidence: 0.8 },
    });
    const tos: unknown[] = [];
    client.on({ onEscalate: (e) => tos.push(e.to) });
    const p = client.decide(request);
    await clock.advance(10); // hedge: b/mock-model starts
    expect(b.pending).toHaveLength(1);
    client.updateProvider('b', { ...b.provider, defaultModel: 'v2' } as never);
    a.pending[0]!.resolve(0.5); // unsure: escalates to the running hedge b/mock-model
    await flushMicrotasks();
    b.pending[0]!.resolve(0.9);
    const r = await p;
    expect(r.target).toBe('b/mock-model');
    // The hedge that gives the second opinion is b/mock-model (launched before the update).
    expect(tos).toEqual([{ label: 'b/mock-model', provider: 'b', model: 'mock-model' }]);
  });
});
