/**
 * resetCircuits naming, and hooks objects whose lookup throws.
 */
import { describe, expect, it } from 'vitest';
import { createDecisionClient } from '../../src/index.js';
import { createMockProvider } from '../../src/testing.js';
import { ManualClock } from '../helpers/clock.js';
import { request } from './helpers.js';

describe('resetCircuits target matching', () => {
  it('resetting one target does not reset a different target whose model id extends it after a slash', async () => {
    const clock = new ManualClock();
    const or = createMockProvider({ failures: ['server', 'server'] });
    const b = createMockProvider();
    const client = createDecisionClient({
      providers: { or, b },
      route: ['or/vendor/model-x', 'or/vendor', 'b'],
      clock,
      retry: { maxRetries: 0 },
      circuitBreaker: { failureThreshold: 1 },
    });
    await client.decide(request); // both 'or' targets fail once -> both circuits open
    const st = () => Object.fromEntries(client.status().targets.map((t) => [t.label, t.circuit.state]));
    expect(st()).toMatchObject({ 'or/vendor/model-x': 'open', 'or/vendor': 'open' });
    client.resetCircuits('or/vendor');
    expect(st()).toMatchObject({ 'or/vendor/model-x': 'open', 'or/vendor': 'closed' });
  });

  it('resetCircuits accepts the same spellings as disable() (" a ", "a/")', async () => {
    const a = createMockProvider({ failures: ['server'] });
    const client = createDecisionClient({ providers: { a, b: createMockProvider() }, route: ['a', 'b'], retry: { maxRetries: 0 }, circuitBreaker: { failureThreshold: 1 } });
    await client.decide(request);
    client.disable(' a/ '); // accepted, normalized to 'a'
    client.enable('a');
    client.resetCircuits(' a/ ');
    expect(client.status().targets[0]!.circuit.state).toBe('closed');
  });
});

describe('hooks objects whose hook lookup throws', () => {
  it('a throwing hook getter is reported to onHookError and does not fail the target', async () => {
    let armed = false;
    const hooks = {
      get onAttempt(): (() => void) | undefined {
        if (armed) throw new Error('getter');
        return undefined;
      },
    };
    const errors: unknown[] = [];
    const a = createMockProvider();
    const client = createDecisionClient({ providers: { a, b: createMockProvider() }, route: ['a', 'b'], onHookError: (e) => errors.push(e) });
    client.on(hooks);
    armed = true;
    const r = await client.decide(request);
    expect(r.provider).toBe('a');
    expect(errors).toHaveLength(1);
  });
});
