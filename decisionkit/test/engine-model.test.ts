/**
 * Model-based tests of the routing engine. Seeded random scenarios (route
 * length, per-call latency and outcome, retries, escalation, hedging,
 * deadlines) run on virtual time and are checked against:
 *
 * - a small reference model of the sequential algorithm, which must agree
 *   exactly on the answering target, escalation, duration and provider calls
 *   (also when the questions are split into chunks that run in parallel);
 * - invariants that hold with hedging too: the call always settles, success
 *   matches the sequential outcome, nothing is left running or scheduled,
 *   every provider call has one attempt record, exactly one terminal hook fires.
 *
 * A failing seed is printed with its scenario, so it can be replayed alone.
 */
import { describe, expect, it } from 'vitest';
import { DecisionError, createDecisionClient, q, type DecisionResult } from '../src/index.js';
import { answer, createMockProvider } from '../src/testing.js';
import { ManualClock } from './helpers/clock.js';

const ATTEMPT_TIMEOUT = 300;
const BACKOFF = 100;
const MIN_CONFIDENCE = 0.8;

type Step =
  | { kind: 'ok'; delay: number; p: number }
  | { kind: 'fail'; delay: number; retryable: boolean }
  | { kind: 'hang' };

interface Scenario {
  seed: number;
  /** Per target, per chunk, the outcome of its 1st, 2nd, ... call (the last one repeats). */
  targets: Step[][][];
  /** 1, or 2 questions sent as two single-question requests. */
  chunks: 1 | 2;
  maxRetries: 0 | 1;
  escalate: boolean;
  /** Fall back only on transient errors, so a non-retryable failure ends the call. */
  transientOnly: boolean;
  hedge?: { afterMs: number; maxParallel: number };
  timeoutMs?: number;
  /** The caller aborts at this time. */
  abortAt?: number;
}

function mulberry32(seed: number): () => number {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

function generate(seed: number, hedging: boolean): Scenario {
  const rnd = mulberry32(seed);
  const pick = <T>(items: readonly T[]): T => items[Math.floor(rnd() * items.length)]!;
  const step = (): Step => {
    const r = rnd();
    const delay = pick([0, 50, 100, 150, 250]);
    if (r < 0.45) return { kind: 'ok', delay, p: pick([0.55, 0.7, 0.9, 0.97]) };
    if (r < 0.85) return { kind: 'fail', delay, retryable: rnd() < 0.6 };
    return { kind: 'hang' };
  };
  const n = 1 + Math.floor(rnd() * 4);
  const chunks = rnd() < 0.3 ? 2 : 1;
  return {
    seed,
    chunks,
    targets: Array.from({ length: n }, () => Array.from({ length: chunks }, () => [step(), step()])),
    maxRetries: rnd() < 0.5 ? 0 : 1,
    escalate: rnd() < 0.5,
    transientOnly: rnd() < 0.3,
    ...(hedging && { hedge: { afterMs: pick([60, 120, 200]), maxParallel: pick([2, 3]) } }),
    // Not multiples of 50, so the deadline never ties with a provider timer.
    ...(rnd() < 0.4 && { timeoutMs: pick([425, 975]) }),
    ...(rnd() < 0.2 && { abortAt: pick([75, 330, 610]) }),
  };
}

const confidenceOf = (p: number) => Math.max(p, 1 - p);

interface Expected {
  ok: boolean;
  index?: number;
  escalated?: boolean;
  errorCode?: string;
  durationMs: number;
  /** Lowest confidence over the questions of the returned answer. */
  confidence?: number;
  /** Simultaneous events make the exact outcome order-dependent: check invariants only. */
  ambiguous?: boolean;
  /** Provider calls per target (unknown after a caller abort). */
  calls?: number[];
}

/** A caller abort ends the call with `aborted` whatever was kept, if it comes first. */
function reference(s: Scenario): Expected {
  const expected = sequential(s);
  if (s.abortAt !== undefined && expected.durationMs > s.abortAt) return { ok: false, errorCode: 'aborted', durationMs: s.abortAt };
  return expected;
}

type ChunkRun =
  | { kind: 'ok'; end: number; p: number; starts: number[] }
  | { kind: 'fail'; end: number; terminal: boolean; starts: number[] }
  | { kind: 'deadline'; starts: number[] };

/** One chunk's attempts with retries, starting at t. */
function chunkRun(s: Scenario, steps: Step[], t: number, deadline: number): ChunkRun {
  const starts: number[] = [];
  for (let k = 0; k <= s.maxRetries; k++) {
    const step = steps[Math.min(k, steps.length - 1)]!;
    starts.push(t);
    const end = t + (step.kind === 'hang' ? ATTEMPT_TIMEOUT : step.delay);
    if (end >= deadline) return { kind: 'deadline', starts };
    t = end;
    if (step.kind === 'ok') return { kind: 'ok', end: t, p: step.p, starts };
    const retryable = step.kind === 'hang' || step.retryable;
    if (!retryable && s.transientOnly) return { kind: 'fail', end: t, terminal: true, starts };
    // A retry whose backoff would end at or past the deadline is skipped.
    if (!retryable || k === s.maxRetries || t + BACKOFF >= deadline) return { kind: 'fail', end: t, terminal: false, starts };
    t += BACKOFF;
  }
  throw new Error('unreachable');
}

type TargetRun =
  | { kind: 'ok'; end: number; confidence: number; calls: number; ambiguous: boolean }
  | { kind: 'fail'; end: number; terminal: boolean; calls: number; ambiguous: boolean }
  | { kind: 'deadline'; calls: number; ambiguous: boolean };

/** A target runs its chunks in parallel; the first chunk to fail cancels the others. */
function targetRun(s: Scenario, chunks: Step[][], t: number, deadline: number): TargetRun {
  const runs = chunks.map((steps) => chunkRun(s, steps, t, deadline));
  const failures = runs.filter((r): r is Extract<ChunkRun, { kind: 'fail' }> => r.kind === 'fail');
  if (failures.length > 0) {
    const first = Math.min(...failures.map((r) => r.end));
    const firsts = failures.filter((r) => r.end === first);
    let calls = 0;
    let ambiguous = new Set(firsts.map((r) => r.terminal)).size > 1;
    for (const r of runs) {
      // First calls start with the target; a retry starting at the very
      // moment of the failure may or may not be made.
      calls += r.starts.filter((st, k) => k === 0 || st < first).length;
      if (r.starts.some((st, k) => k > 0 && st === first)) ambiguous = true;
    }
    return { kind: 'fail', end: first, terminal: firsts[0]!.terminal, calls, ambiguous };
  }
  const calls = runs.reduce((n, r) => n + r.starts.length, 0);
  if (runs.some((r) => r.kind === 'deadline')) return { kind: 'deadline', calls, ambiguous: false };
  const oks = runs as Array<Extract<ChunkRun, { kind: 'ok' }>>;
  return {
    kind: 'ok',
    end: Math.max(...oks.map((r) => r.end)),
    confidence: Math.min(...oks.map((r) => confidenceOf(r.p))),
    calls,
    ambiguous: false,
  };
}

/** The sequential algorithm, written as plainly as possible. */
function sequential(s: Scenario): Expected {
  const deadline = s.timeoutMs ?? Infinity;
  let t = 0;
  let ambiguous = false;
  let escalated: { index: number; confidence: number } | undefined;
  const calls = s.targets.map(() => 0);
  const kept = (durationMs: number): Expected | undefined =>
    escalated && { ok: true, index: escalated.index, escalated: true, confidence: escalated.confidence, durationMs, calls, ambiguous };

  for (let i = 0; i < s.targets.length; i++) {
    const run = targetRun(s, s.targets[i]!, t, deadline);
    calls[i] = run.calls;
    ambiguous ||= run.ambiguous;
    if (run.kind === 'deadline') return kept(deadline) ?? { ok: false, errorCode: 'timeout', durationMs: deadline, calls, ambiguous };
    t = run.end;
    if (run.kind === 'fail') {
      // Must not fall back: an earlier uncertain answer is still returned.
      if (run.terminal) return kept(t) ?? { ok: false, errorCode: 'invalid_response', durationMs: t, calls, ambiguous };
      continue;
    }
    const hasNext = i < s.targets.length - 1;
    if (s.escalate && hasNext && run.confidence < MIN_CONFIDENCE) {
      escalated = { index: i, confidence: run.confidence };
      continue;
    }
    return { ok: true, index: i, escalated: escalated !== undefined, confidence: run.confidence, durationMs: t, calls, ambiguous };
  }
  return kept(t) ?? { ok: false, errorCode: 'all_targets_failed', durationMs: t, calls, ambiguous };
}

interface Observed {
  result?: DecisionResult;
  error?: DecisionError;
  settledAt: number;
  terminalHooks: number;
  hedges: number;
  /** Per target, per call: whether the call finished or was aborted. */
  calls: Array<Array<{ finished: boolean; aborted: boolean }>>;
  pendingTimers: number;
}

async function run(s: Scenario): Promise<Observed> {
  const clock = new ManualClock(false);
  const t0 = clock.now();
  const calls: Observed['calls'] = s.targets.map(() => []);
  const questions = Object.fromEntries(Array.from({ length: s.chunks }, (_, c) => [`q${c}`, q.boolean(`Question ${c}?`)]));
  const providers = Object.fromEntries(
    s.targets.map((chunks, i) => {
      const callsPerChunk = chunks.map(() => 0);
      return [
      `t${i}`,
      createMockProvider({
        name: `t${i}`,
        limits: { maxQuestions: 1 },
        respond: (request, ctx) => {
          const id = request.questions[0]![0];
          const chunk = Number(id.slice(1));
          const steps = chunks[chunk]!;
          const step = steps[Math.min(callsPerChunk[chunk]!++, steps.length - 1)]!;
          const record = { finished: false, aborted: false };
          calls[i]!.push(record);
          return new Promise((resolve, reject) => {
            let cancel = (): void => {};
            const onAbort = (): void => {
              record.aborted = true;
              cancel();
              reject(ctx.signal.reason);
            };
            ctx.signal.addEventListener('abort', onAbort, { once: true });
            if (step.kind === 'hang') return;
            cancel = clock.setTimer(() => {
              ctx.signal.removeEventListener('abort', onAbort);
              record.finished = true;
              if (step.kind === 'ok') resolve({ [id]: answer.boolean(step.p) });
              else reject(new DecisionError({ code: step.retryable ? 'server' : 'invalid_response', message: 'scripted', retryable: step.retryable }));
            }, step.delay);
          });
        },
      }),
      ];
    }),
  );
  let terminalHooks = 0;
  let hedges = 0;
  let settledAt = -1;
  const client = createDecisionClient({
    providers,
    route: Object.keys(providers),
    clock,
    random: () => 0,
    retry: { maxRetries: s.maxRetries, initialDelayMs: BACKOFF, jitter: 'none' },
    attemptTimeoutMs: ATTEMPT_TIMEOUT,
    timeoutMs: s.timeoutMs ?? Infinity,
    circuitBreaker: { enabled: false },
    ...(s.transientOnly && { fallbackOn: ['server', 'timeout'] as const }),
    ...(s.escalate && { escalate: { minConfidence: MIN_CONFIDENCE } }),
    ...(s.hedge && { hedge: s.hedge }),
    hooks: {
      onSuccess: () => {
        terminalHooks++;
        settledAt = clock.now() - t0;
      },
      onFailure: () => {
        terminalHooks++;
        settledAt = clock.now() - t0;
      },
      onHedge: () => void hedges++,
    },
  });

  let done = false;
  const observed: Partial<Observed> = {};
  const caller = new AbortController();
  const cancelAbort = s.abortAt !== undefined ? clock.setTimer(() => caller.abort(), s.abortAt) : () => {};
  client
    .decide({ input: 'x', questions }, { signal: caller.signal })
    .finally(cancelAbort)
    .then((result) => (observed.result = result as unknown as DecisionResult), (error: unknown) => (observed.error = error as DecisionError))
    .finally(() => (done = true));
  // Every scenario ends well within this horizon (4 targets x 2 calls x 400 ms).
  for (let i = 0; i < 40 && !done; i++) await clock.advance(100);
  return { ...observed, settledAt, terminalHooks, hedges, calls, pendingTimers: clock.pendingTimers };
}

function checkInvariants(s: Scenario, o: Observed, expected: Expected): void {
  expect(o.result !== undefined || o.error !== undefined, 'the call settled').toBe(true);
  expect(o.terminalHooks, 'exactly one onSuccess/onFailure').toBe(1);
  expect(o.pendingTimers, 'no timer left scheduled').toBe(0);
  for (const [i, calls] of o.calls.entries()) {
    for (const call of calls) expect(call.finished || call.aborted, `t${i}: every provider call finished or was cancelled`).toBe(true);
  }
  const attempts = o.result?.attempts ?? o.error?.attempts ?? [];
  for (const [i, calls] of o.calls.entries()) {
    const records = attempts.filter((a) => a.provider === `t${i}` && a.attempt > 0);
    expect(records.length, `t${i}: one attempt record per provider call`).toBe(calls.length);
  }
  if (s.timeoutMs !== undefined) expect(o.settledAt, 'settles by the deadline').toBeLessThanOrEqual(s.timeoutMs);
  if (s.abortAt !== undefined) {
    expect(o.settledAt, 'settles by the caller abort').toBeLessThanOrEqual(s.abortAt);
    if (o.settledAt === s.abortAt) expect(o.error?.code, 'a caller abort wins over a kept answer').toBe('aborted');
  }
  if (o.result) {
    expect(o.result.hedged, 'hedged iff onHedge fired').toBe(o.hedges > 0);
    expect(o.result.durationMs).toBe(o.settledAt);
    const winner = o.result.targetIndex;
    const won = attempts.find((a) => a.provider === `t${winner}` && !a.error);
    expect(won, 'the winner has a successful attempt').toBeDefined();
  }
  if (!s.hedge) {
    expect(o.hedges).toBe(0);
    if (expected.ambiguous) return;
    if (expected.ok) {
      expect(o.error, 'sequential call succeeds').toBeUndefined();
      expect(o.result!.targetIndex, 'answering target').toBe(expected.index);
      expect(o.result!.escalated, 'escalated').toBe(expected.escalated);
      expect(lowestConfidence(o.result!), 'answer').toBeCloseTo(expected.confidence!, 10);
    } else {
      expect(o.error?.code, 'error code').toBe(expected.errorCode);
    }
    expect(o.settledAt, 'duration').toBe(expected.durationMs);
    if (expected.calls) expect(o.calls.map((c) => c.length), 'provider calls per target').toEqual(expected.calls);
  } else if (s.abortAt === undefined) {
    // Hedging may answer from another target, but never turns a success into
    // a failure. The reverse needs no deadline (which hedging may beat) and no
    // terminal errors: a later target may answer before an earlier hedge goes
    // on to fail in a way that would have ended a sequential call.
    if (expected.ok || (s.timeoutMs === undefined && !s.transientOnly)) {
      expect(o.result !== undefined, 'hedged success iff sequential success').toBe(expected.ok);
    }
    // Never slower: every target starts no later than in the sequential call.
    // (Not with retries near a deadline: a hedge started earlier may still
    // have time for a retry the sequential call skips, and an unsure answer
    // then waits for it.)
    if (expected.ok && (s.maxRetries === 0 || s.timeoutMs === undefined)) {
      expect(o.settledAt, 'hedging is never slower than the sequential call').toBeLessThanOrEqual(expected.durationMs);
    }
    // When no target is sure (and nothing cuts the route short), every target
    // runs in both modes, so both end with the same, furthest unsure answer.
    if (expected.ok && s.escalate && expected.confidence! < MIN_CONFIDENCE && s.timeoutMs === undefined && !s.transientOnly) {
      expect(o.result?.targetIndex, 'the unsure answer furthest along the route is kept').toBe(expected.index);
    }
    if (expected.ok && s.escalate && expected.confidence! >= MIN_CONFIDENCE) {
      expect(lowestConfidence(o.result!), 'a confident sequential answer stays confident').toBeGreaterThanOrEqual(MIN_CONFIDENCE);
    }
  }
}

function lowestConfidence(result: DecisionResult): number {
  return Math.min(...Object.values(result.answers as Record<string, { confidence: number }>).map((a) => a.confidence));
}

async function check(seed: number, hedging: boolean): Promise<void> {
  const scenario = generate(seed, hedging);
  const expected = reference(scenario);
  const observed = await run(scenario);
  try {
    checkInvariants(scenario, observed, expected);
  } catch (error) {
    const summary = {
      scenario,
      expected,
      observed: {
        target: observed.result?.target,
        escalated: observed.result?.escalated,
        error: observed.error?.code,
        settledAt: observed.settledAt,
        calls: observed.calls.map((c) => c.length),
        attempts: (observed.result?.attempts ?? observed.error?.attempts ?? []).map(
          (a) => `${a.provider}#${a.attempt}${a.error ? `:${a.error.code}` : ''}`,
        ),
      },
    };
    throw new Error(`seed ${seed} (hedging: ${hedging}): ${(error as Error).message}\n${JSON.stringify(summary, null, 1)}`);
  }
}

// ENGINE_MODEL_SEEDS=5000 npx vitest run test/engine-model.test.ts for a deeper sweep.
const SEEDS = Array.from({ length: Number(process.env.ENGINE_MODEL_SEEDS ?? 1000) }, (_, i) => i + 1);

describe('routing engine against a reference model', () => {
  it(`sequential calls match the reference exactly (${SEEDS.length} scenarios)`, async () => {
    for (const seed of SEEDS) await check(seed, false);
  });

  it(`hedged calls keep the sequential guarantees (${SEEDS.length} scenarios)`, async () => {
    for (const seed of SEEDS) await check(seed, true);
  });

  it('the generator covers the interesting cases', () => {
    const scenarios = SEEDS.map((seed) => generate(seed, true));
    const outcomes = SEEDS.map((seed) => reference(generate(seed, false)));
    expect(outcomes.filter((e) => e.ok && e.escalated).length).toBeGreaterThan(20);
    expect(outcomes.filter((e) => e.errorCode === 'timeout').length).toBeGreaterThan(10);
    expect(outcomes.filter((e) => e.errorCode === 'all_targets_failed').length).toBeGreaterThan(10);
    expect(outcomes.filter((e) => e.errorCode === 'invalid_response').length).toBeGreaterThan(10);
    expect(outcomes.filter((e) => e.errorCode === 'aborted').length).toBeGreaterThan(10);
    expect(outcomes.filter((e) => e.ok && e.index! > 0).length).toBeGreaterThan(30);
    expect(scenarios.filter((s) => s.targets.some((t) => t.flat().some((st) => st.kind === 'hang'))).length).toBeGreaterThan(50);
    const chunked = SEEDS.map((seed) => generate(seed, false)).filter((s) => s.chunks === 2);
    expect(chunked.length).toBeGreaterThan(200);
    const chunkedOutcomes = chunked.map(reference);
    expect(chunkedOutcomes.filter((e) => e.ok).length).toBeGreaterThan(50);
    expect(chunkedOutcomes.filter((e) => !e.ok).length).toBeGreaterThan(50);
    expect(outcomes.filter((e) => e.ambiguous).length, 'few scenarios are only checked for invariants').toBeLessThan(SEEDS.length / 10);
  });
});
