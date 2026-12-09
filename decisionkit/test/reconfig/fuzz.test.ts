/**
 * Seeded fuzz: random reconfiguration from every hook during concurrent hedged,
 * escalating, aborted calls. Every call settles, no timer leaks, no circuit is
 * stuck half-open, status() stays coherent. More seeds: FUZZ_SEEDS=3000.
 */
import { describe, expect, it } from 'vitest';
import { DecisionError, createDecisionClient, type DecisionClient } from '../../src/index.js';
import { answer, createMockProvider, type MockProvider } from '../../src/testing.js';
import { ManualClock, flushMicrotasks } from '../helpers/clock.js';
import { request } from './helpers.js';

function rng(seed: number) {
  let s = seed >>> 0 || 1;
  return () => ((s = (s * 1664525 + 1013904223) >>> 0) / 2 ** 32);
}

const NAMES = ['a', 'b', 'c', 'd'];

describe('fuzz: random reconfiguration from hooks during concurrent hedged/escalating calls', () => {
  const seeds = Number(process.env.FUZZ_SEEDS ?? 300);
  it(`${seeds} seeds: calls settle, no leaked timers, no stuck probe, status() coherent`, async () => {
    const failures: string[] = [];
    for (let seed = 1; seed <= seeds; seed++) {
      const r = rng(seed);
      const clock = new ManualClock(false);
      const mk = (name: string) =>
        createMockProvider({
          name,
          respond: (_req, ctx) => {
            const roll = r();
            if (roll < 0.25) throw new DecisionError({ code: r() < 0.5 ? 'server' : 'invalid_request', message: 'x', retryable: roll < 0.12 });
            const ms = Math.floor(r() * 200);
            return clock.sleep(ms, ctx.signal).then(() => ({ spam: answer.boolean(0.5 + r() * 0.5) }));
          },
        });
      const providers = Object.fromEntries(NAMES.map((n) => [n, mk(n)]));
      const client: DecisionClient = createDecisionClient({
        providers,
        route: NAMES,
        clock,
        random: r,
        retry: { maxRetries: 1, initialDelayMs: 10 },
        attemptTimeoutMs: 120,
        timeoutMs: 400,
        circuitBreaker: { failureThreshold: 1, cooldownMs: 50 },
        hedge: { afterMs: 30, maxParallel: 3 },
        escalate: { minConfidence: 0.8 },
      });
      const ops = [
        () => client.setRoute([...NAMES].sort(() => r() - 0.5).slice(0, 1 + Math.floor(r() * 4)).filter((n) => client.getProvider(n))),
        () => client.disable(NAMES[Math.floor(r() * 4)]!),
        () => client.enable(NAMES[Math.floor(r() * 4)]!),
        () => client.resetCircuits(),
        () => client.configure({ hedge: r() < 0.5 ? false : { afterMs: Math.floor(r() * 50) }, circuitBreaker: { cooldownMs: Math.floor(r() * 100) } }),
        () => client.removeProvider(NAMES[Math.floor(r() * 4)]!, { prune: true }),
        () => {
          const n = NAMES[Math.floor(r() * 4)]!;
          if (!client.getProvider(n)) client.addProvider(n, mk(n));
          else client.updateProvider(n, mk(n));
        },
      ];
      const maybe = () => {
        if (r() < 0.3) {
          try {
            ops[Math.floor(r() * ops.length)]!();
          } catch {
            /* config errors are fine */
          }
        }
      };
      const off = client.on({ onAttempt: maybe, onFallback: maybe, onHedge: maybe, onEscalate: maybe, onSuccess: maybe, onTargetSkipped: maybe, onAttemptFailed: maybe });
      const calls: Promise<unknown>[] = [];
      for (let i = 0; i < 6; i++) {
        const ac = new AbortController();
        const route = r() < 0.3 ? NAMES.filter((n) => client.getProvider(n) && r() < 0.6) : undefined;
        calls.push(client.decide(request, { signal: ac.signal, ...(route && route.length ? { route } : {}) }).catch((e) => e));
        if (r() < 0.2) clock.setTimer(() => ac.abort(), Math.floor(r() * 300));
        await clock.advance(Math.floor(r() * 40));
        maybe();
      }
      await clock.advance(2_000);
      const settled = await Promise.race([Promise.all(calls).then(() => true), flushMicrotasks(5).then(() => false)]);
      if (!settled) failures.push(`seed ${seed}: calls did not settle`);
      try {
        const st = client.status();
        for (const t of st.targets) if (!st.providers.includes(t.provider)) failures.push(`seed ${seed}: status lists ${t.label} of a removed provider`);
        for (const d of st.disabled) if (!st.providers.includes(d.split('/')[0]!)) failures.push(`seed ${seed}: disabled lists ${d} of a removed provider`);
      } catch (e) {
        failures.push(`seed ${seed}: status threw ${String(e)}`);
      }
      off();
      for (const d of client.status().disabled) { try { client.enable(d); } catch { /* removed */ } }
      // stuck probe detector: after all calls ended and cooldowns lapsed, every circuit must admit a probe.
      client.configure({ hedge: false, circuitBreaker: { cooldownMs: 1 } });
      await clock.advance(10);
      for (const t of client.status().targets) {
        if (t.circuit.state === 'closed') continue;
        const before = (client.getProvider(t.provider) as MockProvider).calls.length;
        const probe = client.decide(request, { route: [t.label], timeoutMs: 1e6 }).catch(() => {});
        await clock.advance(1_000);
        await probe;
        const after = (client.getProvider(t.provider) as MockProvider).calls.length;
        if (after === before) failures.push(`seed ${seed}: ${t.label} stuck ${JSON.stringify(t.circuit)}`);
      }
      await clock.advance(5_000);
      if (clock.pendingTimers !== 0) failures.push(`seed ${seed}: ${clock.pendingTimers} timers leaked`);
    }
    expect(failures).toEqual([]);
  }, 120_000);
});
