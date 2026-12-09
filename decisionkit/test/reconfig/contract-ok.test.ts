/**
 * Documented runtime-reconfiguration contracts that hold (kept as regression tests).
 */
import { describe, expect, it } from 'vitest';
import { createDecisionClient } from '../../src/index.js';
import { createMockProvider } from '../../src/testing.js';
import { ManualClock } from '../helpers/clock.js';
import { request } from './helpers.js';

describe('documented: a reached target is not affected by disable/remove', () => {
  it('disable() of the running target from onAttemptFailed: its retries still run (target already reached)', async () => {
    const a = createMockProvider({ failures: ['server'] });
    const client = createDecisionClient({ providers: { a, b: createMockProvider() }, route: ['a', 'b'], clock: new ManualClock(), retry: { maxRetries: 1 } });
    client.on({ onAttemptFailed: () => client.disable('a') });
    const r = await client.decide(request);
    expect(r.provider).toBe('a');
    expect(a.calls).toHaveLength(2);
  });
  it('removeProvider(prune) of the running target from onAttemptFailed: retries go to the removed instance', async () => {
    const a = createMockProvider({ failures: ['server'] });
    const client = createDecisionClient({ providers: { a, b: createMockProvider() }, route: ['a', 'b'], clock: new ManualClock(), retry: { maxRetries: 1 } });
    client.on({ onAttemptFailed: () => client.removeProvider('a', { prune: true }) });
    const r = await client.decide(request);
    expect(r.provider).toBe('a');
    expect(r.target).toBe('a/mock-model');
  });
});
