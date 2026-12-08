/**
 * Circuit breakers are shared by every call of a client. These tests run
 * calls concurrently against one half-open circuit: exactly one probe may be
 * in flight, its outcome decides the state, and a probe that is cancelled
 * (by a caller, a deadline, or a faster hedge) gives the slot back.
 */
import { describe, expect, it } from 'vitest';
import { DecisionError, createDecisionClient, q, type DecisionClientConfig } from '../src/index.js';
import { answer, createMockProvider, type MockProvider } from '../src/testing.js';
import { ManualClock, flushMicrotasks } from './helpers/clock.js';

const request = { input: 'x', questions: { spam: q.boolean('Spam?') } };

/** A provider whose calls stay pending until settled by the test; `failNext` makes the next calls fail at once. */
function scripted(name: string) {
  const pending: Array<{ resolve: () => void; reject: (e: unknown) => void; aborted: boolean }> = [];
  let failing = 0;
  const provider: MockProvider = createMockProvider({
    name,
    respond: (_req, ctx) => {
      if (failing > 0) {
        failing--;
        throw new DecisionError({ code: 'server', message: 'down', retryable: true });
      }
      return new Promise((resolve, reject) => {
        const entry = { resolve: () => resolve({ spam: answer.boolean(0.9) }), reject, aborted: false };
        ctx.signal.addEventListener(
          'abort',
          () => {
            entry.aborted = true;
            reject(ctx.signal.reason);
          },
          { once: true },
        );
        pending.push(entry);
      });
    },
  });
  return { provider, pending, failNext: (n: number) => (failing = n) };
}

async function openPrimary(extra: Partial<DecisionClientConfig> = {}) {
  const clock = new ManualClock(false);
  const primary = scripted('primary');
  const backup = createMockProvider({ name: 'backup' });
  const client = createDecisionClient({
    providers: { primary: primary.provider, backup },
    route: ['primary', 'backup'],
    clock,
    retry: { maxRetries: 0 },
    circuitBreaker: { failureThreshold: 2, cooldownMs: 1_000 },
    ...extra,
  });
  primary.failNext(2);
  await client.decide(request);
  await client.decide(request);
  expect(client.status().targets[0]!.circuit.state).toBe('open');
  await clock.advance(1_000);
  expect(client.status().targets[0]!.circuit.state).toBe('half_open');
  return { client, clock, primary, backup };
}

describe('a half-open circuit under concurrent calls', () => {
  it('admits exactly one probe; the other calls skip to the fallback meanwhile', async () => {
    const { client, primary } = await openPrimary();
    const probe = client.decide(request);
    const others = await Promise.all([client.decide(request), client.decide(request), client.decide(request)]);

    expect(primary.pending).toHaveLength(1);
    for (const result of others) {
      expect(result.provider).toBe('backup');
      expect(result.attempts[0]).toMatchObject({ target: 'primary/mock-model', skipped: true, error: { code: 'circuit_open' } });
    }

    primary.pending[0]!.resolve();
    expect((await probe).provider).toBe('primary');
    expect(client.status().targets[0]!.circuit.state).toBe('closed');
    const after = client.decide(request);
    await flushMicrotasks();
    expect(primary.pending).toHaveLength(2); // closed: calls go to the primary again
    primary.pending[1]!.resolve();
    expect((await after).provider).toBe('primary');
  });

  it('a failed probe re-opens the circuit for a full cooldown', async () => {
    const { client, clock, primary } = await openPrimary();
    const probe = client.decide(request);
    await flushMicrotasks();
    primary.pending[0]!.reject(new DecisionError({ code: 'server', message: 'still down', retryable: true }));
    expect((await probe).provider).toBe('backup');
    expect(client.status().targets[0]!.circuit.state).toBe('open');

    await clock.advance(999);
    expect((await client.decide(request)).attempts[0]).toMatchObject({ error: { code: 'circuit_open' } });
    expect(primary.pending).toHaveLength(1);
    await clock.advance(1);
    void client.decide(request);
    await flushMicrotasks();
    expect(primary.pending).toHaveLength(2); // the next probe
  });

  it('a probe cancelled by its caller gives the slot back without counting as a failure', async () => {
    const { client, primary } = await openPrimary();
    const caller = new AbortController();
    const probe = client.decide(request, { signal: caller.signal });
    await flushMicrotasks();
    caller.abort();
    await expect(probe).rejects.toMatchObject({ code: 'aborted' });
    expect(client.status().targets[0]!.circuit.state).toBe('half_open');

    const next = client.decide(request);
    await flushMicrotasks();
    expect(primary.pending).toHaveLength(2); // a new probe, not a skip
    primary.pending[1]!.resolve();
    expect((await next).provider).toBe('primary');
  });

  it('a probe that loses a hedge race gives the slot back', async () => {
    const { client, clock, primary } = await openPrimary({ hedge: { afterMs: 100 } });
    const first = client.decide(request);
    await clock.advance(100); // backup is hedged and answers at once
    expect((await first).provider).toBe('backup');
    expect(primary.pending[0]!.aborted).toBe(true);
    expect(client.status().targets[0]!.circuit.state).toBe('half_open');

    const second = client.decide(request);
    await flushMicrotasks();
    expect(primary.pending).toHaveLength(2);
    primary.pending[1]!.resolve();
    expect((await second).provider).toBe('primary');
  });

  it('a probe that times out counts as a failure and re-opens the circuit', async () => {
    const { client, clock, primary } = await openPrimary({ attemptTimeoutMs: 200 });
    const probe = client.decide(request);
    await clock.advance(200);
    expect((await probe).provider).toBe('backup');
    expect(primary.pending[0]!.aborted).toBe(true);
    expect(client.status().targets[0]!.circuit.state).toBe('open');
  });

  it('a probe cut off by the overall deadline gives the slot back', async () => {
    const { client, clock, primary } = await openPrimary({ timeoutMs: 300 });
    const probe = expect(client.decide(request)).rejects.toMatchObject({ code: 'timeout' });
    await clock.advance(300);
    await probe;
    expect(client.status().targets[0]!.circuit.state).toBe('half_open');

    void client.decide(request);
    await flushMicrotasks();
    expect(primary.pending).toHaveLength(2);
  });
});
