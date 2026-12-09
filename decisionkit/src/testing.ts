/**
 * Test utilities: an in-memory provider for exercising routing and your own
 * decision logic without network access.
 *
 * @example
 * import { createDecisionClient } from 'decisionkit';
 * import { createMockProvider, answer } from 'decisionkit/testing';
 *
 * const primary = createMockProvider({ failures: ['overloaded'] });
 * const backup = createMockProvider({ respond: () => ({ spam: answer.boolean(0.97) }) });
 * const client = createDecisionClient({ providers: { primary, backup }, route: ['primary', 'backup'] });
 */
import { DecisionError, ERROR_CODES, type DecisionErrorCode } from './core/errors.js';
import { checkOptionKeys, keysOf, show, suggest, type OptionalFields } from './core/options.js';
import { abortReason, systemClock, type Clock } from './core/runtime.js';
import { checkOptionKinds, checkOptionValues, mergeLimits } from './providers/shared.js';
import { prepareRequest } from './questions.js';
import type { QuestionSet } from './types.js';
import type {
  DecisionProvider,
  PreparedRequest,
  ProviderAnswer,
  ProviderCallContext,
  ProviderLimits,
  ProviderResponse,
} from './providers/types.js';

export const MOCK_LIMITS: ProviderLimits = Object.freeze<ProviderLimits>({
  maxQuestions: 1000,
  minChoiceOptions: 2,
  maxChoiceOptions: 255,
  minScoreLevels: 2,
  maxScoreLevels: 255,
  modalities: ['text', 'json', 'image', 'audio', 'video', 'document'],
  mediaUrls: true,
});

/** Builders for raw provider answers. */
export const answer = {
  boolean: (probability: number): ProviderAnswer => ({ type: 'boolean', probability }),
  choice: (probabilities: Record<string, number>): ProviderAnswer => ({ type: 'choice', probabilities }),
  score: (probabilities: number[]): ProviderAnswer => ({ type: 'score', probabilities }),
  refusal: (reason?: string): ProviderAnswer => (reason ? { type: 'refusal', reason } : { type: 'refusal' }),
};

type OptionValueOf<O> = O extends { value: infer V } ? V : O extends string ? O : never;

/** What `respondWith` accepts for one question, typed by the question. */
export type MockAnswerFor<Q> = Q extends { type: 'boolean' }
  ? number | ProviderAnswer
  : Q extends { type: 'choice' | 'multi'; options: readonly (infer O)[] }
    ? { [V in OptionValueOf<O> & string]?: number | undefined } | ProviderAnswer
    : Q extends { type: 'score' }
      ? readonly number[] | ProviderAnswer
      : ProviderAnswer;

/**
 * Builds a mock `respond` from answers keyed like your questions, so ids and
 * option values are checked by the compiler (and at runtime): a boolean takes
 * P(true), a choice or multi a probability per option, a score a probability
 * per level; any of them may also be a raw `answer.*` (e.g. a refusal).
 * Questions left out get the mock's defaults.
 *
 * @example
 * const questions = { spam: q.boolean('Spam?'), topics: q.multi('Topics?', ['refund', 'delivery']) };
 * const provider = createMockProvider({ respond: respondWith(questions, { spam: 0.1, topics: { refund: 0.9 } }) });
 */
export function respondWith<const Q extends QuestionSet>(
  questions: Q,
  answers: { [K in keyof Q]?: MockAnswerFor<Q[K]> | undefined },
): (request: PreparedRequest) => Record<string, ProviderAnswer> {
  const { plan } = prepareRequest('mock', questions);
  const byId = new Map(plan.map((p) => [p.id, p]));
  const out: Record<string, ProviderAnswer> = {};
  for (const [id, value] of Object.entries(answers as Record<string, unknown>)) {
    const item = byId.get(id);
    if (!item) throw new Error(`respondWith: unknown question id "${id}" (questions: ${[...byId.keys()].join(', ')})`);
    if (value === undefined) continue;
    const raw = isProviderAnswer(value) ? value : undefined;
    if (item.type === 'multi') {
      const values = item.parts.map(([, v]) => v);
      if (!raw) checkPerOption(id, value, values, `{ ${JSON.stringify(values[0])}: 0.9 }`);
      item.parts.forEach(([subId, v]) => {
        const given = value as Record<string, number | undefined>;
        out[subId] = raw ?? answer.boolean((Object.hasOwn(given, v) ? given[v] : undefined) ?? 0);
      });
    } else if (raw) {
      out[id] = raw;
    } else if (item.type === 'boolean') {
      checkProbability(id, value, 'P(true)');
      out[id] = answer.boolean(value as number);
    } else if (item.question.type === 'choice') {
      const options = item.question.options.map((o) => o.value);
      checkPerOption(id, value, options, `{ ${JSON.stringify(options[0])}: 0.9 }`);
      // An option given as undefined is left out, like any undefined option.
      out[id] = answer.choice(Object.fromEntries(Object.entries(value as Record<string, number | undefined>).filter(([, p]) => p !== undefined)) as Record<string, number>);
    } else if (item.question.type === 'score') {
      const n = item.question.levels.length;
      if (!Array.isArray(value)) {
        throw new Error(`respondWith: "${id}" takes one probability per level, e.g. [${Array.from({ length: n }, (_, i) => (i === n - 1 ? '0.8' : '0.1')).join(', ')}]; got ${show(value)}`);
      }
      if (value.length !== n) {
        throw new Error(`respondWith: "${id}" has ${n} levels, got ${value.length} probabilities`);
      }
      value.forEach((p, i) => checkProbability(`${id}[${i}]`, p, 'a probability'));
      out[id] = answer.score([...(value as number[])]);
    }
  }
  // Only the ids this (possibly chunked) request asks.
  return (request) => Object.fromEntries(request.questions.flatMap(([id]) => (Object.hasOwn(out, id) ? [[id, out[id]!]] : [])));
}

function isProviderAnswer(value: unknown): value is ProviderAnswer {
  return typeof value === 'object' && value !== null && !Array.isArray(value) && typeof (value as { type?: unknown }).type === 'string';
}

/** Out-of-range values would only fail later, inside the client, as a provider error. */
function checkProbability(id: string, value: unknown, what: string): void {
  if (typeof value !== 'number' || !(value >= 0 && value <= 1)) {
    throw new Error(`respondWith: "${id}" must be ${what} within [0, 1], got ${show(value)}`);
  }
}

function checkPerOption(id: string, value: unknown, known: readonly string[], example: string): void {
  if (typeof value !== 'object' || value === null || Array.isArray(value)) {
    throw new Error(`respondWith: "${id}" takes probabilities per option, e.g. ${example}; got ${show(value)}`);
  }
  checkKeys(id, value as Record<string, unknown>, known);
  for (const [k, p] of Object.entries(value)) if (p !== undefined) checkProbability(`${id}.${k}`, p, 'a probability');
}

function checkKeys(id: string, given: Record<string, unknown>, known: readonly string[]): void {
  const unknown = Object.keys(given).filter((k) => !known.includes(k));
  if (unknown.length) {
    throw new Error(`respondWith: "${id}" has no option ${unknown.map((u) => JSON.stringify(u)).join(', ')} (options: ${known.join(', ')})`);
  }
}

export interface MockCall {
  request: PreparedRequest;
  model: string;
  attempt: number;
}

export type MockFailure = DecisionError | DecisionErrorCode;

export interface MockProviderOptions {
  /** The provider's `name`. Default `'mock'`. */
  name?: string | undefined;
  /** Default `'mock-model'`. */
  defaultModel?: string | undefined;
  /** Merged over {@link MOCK_LIMITS}. */
  limits?: OptionalFields<ProviderLimits> | undefined;
  /**
   * Produces answers. Return a map of raw answers keyed by question id
   * (omitted questions get deterministic defaults), or a full
   * ProviderResponse, which is returned verbatim.
   */
  respond?:
    | ((
        request: PreparedRequest,
        ctx: ProviderCallContext,
      ) => Record<string, ProviderAnswer> | ProviderResponse | Promise<Record<string, ProviderAnswer> | ProviderResponse>)
    | undefined;
  /** Thrown on successive calls (one per call) before `respond` is used. */
  failures?: readonly MockFailure[] | undefined;
  /** Simulated latency on the client's clock (virtual with `ManualClock`); honours the abort signal. */
  latencyMs?: number | undefined;
}

export interface MockProvider extends DecisionProvider {
  /** Every call received, in order. It is never trimmed: clear it (`calls.length = 0`) in long-running use. */
  readonly calls: MockCall[];
  /** Queue more failures at runtime. */
  fail(...failures: MockFailure[]): void;
}

/**
 * Deterministic default answers: booleans 0.8, choices favour the first
 * option, scores favour the highest level.
 */
export function defaultAnswers(request: PreparedRequest): Record<string, ProviderAnswer> {
  const out: Record<string, ProviderAnswer> = {};
  for (const [id, question] of request.questions) {
    if (question.type === 'boolean') out[id] = answer.boolean(0.8);
    else if (question.type === 'choice') {
      const n = question.options.length;
      const rest = 0.2 / Math.max(1, n - 1);
      out[id] = answer.choice(Object.fromEntries(question.options.map((o, i) => [o.value, i === 0 ? 0.8 : rest])));
    } else {
      const n = question.levels.length;
      const rest = 0.2 / Math.max(1, n - 1);
      out[id] = answer.score(question.levels.map((_, i) => (i === n - 1 ? 0.8 : rest)));
    }
  }
  return out;
}

const MOCK_OPTION_KEYS = keysOf<MockProviderOptions>()(['name', 'defaultModel', 'limits', 'respond', 'failures', 'latencyMs']);

/**
 * Creates an in-memory provider (protocol `'mock'`) that records every call
 * in `calls`. Options, all optional: `name` (default `'mock'`),
 * `defaultModel` (default `'mock-model'`), `limits` (merged over
 * {@link MOCK_LIMITS}), `latencyMs` (default none), `failures` (thrown one
 * per call, in order; queue more with `fail()`) and `respond` (default:
 * {@link defaultAnswers} for every question).
 */
export function createMockProvider(options: MockProviderOptions = {}): MockProvider {
  if (typeof options !== 'object' || options === null) {
    throw new DecisionError({ code: 'configuration', message: `createMockProvider() takes an options object, got ${options === null ? 'null' : typeof options}` });
  }
  checkOptionKeys('createMockProvider()', options, MOCK_OPTION_KEYS);
  checkOptionKinds('createMockProvider()', options, { name: 'string', defaultModel: 'string' });
  checkOptionValues('createMockProvider()', { limits: options.limits });
  const latency = options.latencyMs;
  if (latency !== undefined && !(typeof latency === 'number' && latency >= 0 && Number.isFinite(latency))) {
    throw mockConfigError(`latencyMs must be a non-negative number of milliseconds, got ${show(latency)}`);
  }
  if (options.respond !== undefined && typeof options.respond !== 'function') {
    throw mockConfigError(`respond must be a function (request, ctx) => answers; for fixed answers use respondWith(questions, { … }), got ${show(options.respond)}`);
  }
  if (options.failures !== undefined && !Array.isArray(options.failures)) {
    throw mockConfigError(`failures must be a list, e.g. ['timeout'], got ${show(options.failures)}`);
  }
  const queue: MockFailure[] = checkFailures('failures', options.failures ?? []);
  const calls: MockCall[] = [];
  const name = options.name ?? 'mock';
  const limits = mergeLimits(MOCK_LIMITS, options.limits);

  return {
    name,
    protocol: 'mock',
    defaultModel: options.defaultModel ?? 'mock-model',
    calls,
    fail(...failures) {
      queue.push(...checkFailures('fail()', failures));
    },
    limits: () => limits,
    async decide(request, ctx) {
      calls.push({ request, model: ctx.model, attempt: ctx.attempt });
      if (options.latencyMs) await (ctx.sleep ? ctx.sleep(options.latencyMs, ctx.signal) : systemClock.sleep(options.latencyMs, ctx.signal));
      if (ctx.signal.aborted) throw abortReason(ctx.signal);
      const failure = queue.shift();
      if (failure !== undefined) {
        throw typeof failure === 'string'
          ? new DecisionError({ code: failure, message: `mock failure: ${failure}`, provider: name, model: ctx.model })
          : failure;
      }
      // Nothing returned (a bare vi.fn(), say) means "the defaults".
      const produced = (options.respond ? await options.respond(request, ctx) : undefined) ?? {};
      // A full ProviderResponse is returned verbatim (lets tests simulate missing answers).
      if (isResponse(produced, request)) return produced;
      checkProduced(name, request, produced, ctx.chunk !== undefined);
      const answers = { ...defaultAnswers(request), ...produced };
      return { answers, raw: answers, model: ctx.model };
    },
  };
}

function mockConfigError(message: string): DecisionError {
  return new DecisionError({ code: 'configuration', message: `createMockProvider(): ${message}` });
}

/** A misspelled code would be thrown as an error no retry or fallback rule knows. */
function checkFailures(where: string, failures: readonly unknown[]): MockFailure[] {
  for (const f of failures) {
    if (f instanceof DecisionError || (typeof f === 'string' && ERROR_CODES.includes(f))) continue;
    const hint = typeof f === 'string' ? suggest(f, ERROR_CODES) : undefined;
    throw new DecisionError({
      code: 'configuration',
      message: `${where === 'fail()' ? 'mock.fail()' : 'createMockProvider(): failures'}: ${show(f)} is not an error code or DecisionError${hint ? ` (did you mean "${hint}"?)` : ''}`,
    });
  }
  return failures as MockFailure[];
}

/**
 * Catches the `respond` mistakes that would otherwise pass silently: a `multi`
 * question answered under its own id (it is asked per option), and a near-miss
 * of a question id this request asks and the answers leave out (not checked
 * when the request is one chunk of several: the id may belong to another
 * chunk). Other unknown ids are allowed: one `respond` may serve calls asking
 * different questions.
 * The error is also raised uncaught, so a fallback target cannot hide it.
 */
function checkProduced(name: string, request: PreparedRequest, produced: Record<string, ProviderAnswer>, chunked: boolean): void {
  if (typeof produced !== 'object' || produced === null) return;
  const asked = request.questions.map(([id]) => id);
  for (const id of Object.keys(produced)) {
    if (asked.includes(id)) continue;
    // Only unanswered parts: a literal id such as "a[1]" that is answered is not a mistake.
    const parts = asked.filter((a) => a.startsWith(`${id}[`) && !Object.hasOwn(produced, a));
    const unanswered = asked.filter((a) => !Object.hasOwn(produced, a));
    const near = chunked ? undefined : suggest(id, unanswered);
    const problem = parts.length
      ? `"${id}" is a multi question, which is asked per option: answer ${parts.map((p) => `"${p}"`).join(', ')} with answer.boolean(p), or use respondWith(), which takes { option: p }`
      : near
        ? `answers "${id}", which this request does not ask; did you mean "${near}"? (respondWith() catches this at compile time)`
        : undefined;
    if (problem === undefined) continue;
    const error = new DecisionError({ code: 'configuration', message: `mock "${name}": respond() ${problem}` });
    queueMicrotask(() => {
      throw error;
    });
    throw error;
  }
}

/**
 * A full ProviderResponse, unless the request asks a question named "answers"
 * and the value answers it (an answers map that also answers "raw"). A
 * malformed response with a single answer as `answers` stays a response.
 */
function isResponse(value: unknown, request: PreparedRequest): value is ProviderResponse {
  if (typeof value !== 'object' || value === null || !('answers' in value) || !('raw' in value)) return false;
  const asksAnswers = request.questions.some(([id]) => id === 'answers');
  return !(asksAnswers && isProviderAnswer((value as { answers: unknown }).answers));
}

// ---------------------------------------------------------------------------
// Virtual time
// ---------------------------------------------------------------------------

interface Timer {
  at: number;
  seq: number;
  fn: () => void;
  /** A sleep's own timer: what the auto-advancing driver waits for. */
  sleep?: true;
}

/** Durations: NaN or a non-number would poison `now()`; a negative one means 0. */
function checkDuration(where: string, ms: number): number {
  if (typeof ms !== 'number' || Number.isNaN(ms)) throw new RangeError(`ManualClock.${where}: expected a number of milliseconds, got ${show(ms)}`);
  return Math.max(0, ms);
}

/**
 * A virtual clock for deterministic tests: pass it as the client's `clock`.
 * Time only moves when the test calls `advance()` or, by default, when
 * something sleeps (backoff, mock latency) and nothing else can run: the
 * clock then jumps to the earliest pending sleep, firing the timers that
 * fall due on the way. So sleeps cost no real time, overlapping sleeps
 * overlap, and a timeout or abort cuts a sleep short, as in real time.
 * Timers alone (a hedge delay, a timeout with nothing sleeping) never make
 * time move. Every requested sleep is recorded in `sleeps`. With
 * `new ManualClock(false)` time moves only on `advance()`, for stepping
 * through timeouts, hedging and cooldowns. Starts at 1_000_000 ms.
 */
export class ManualClock implements Clock {
  private time = 1_000_000; // not 0, so "now - started" mistakes show up as wrong durations
  private seq = 0;
  private timers: Timer[] = [];
  private driving = false;
  readonly sleeps: number[] = [];

  /** When true, time jumps to the earliest pending sleep whenever everything else is idle. */
  constructor(public autoAdvanceSleeps = true) {}

  now(): number {
    return this.time;
  }

  sleep(ms: number, signal?: AbortSignal): Promise<void> {
    const delay = checkDuration('sleep', ms);
    this.sleeps.push(ms);
    if (signal?.aborted) return Promise.reject(abortReason(signal));
    const done = new Promise<void>((resolve, reject) => {
      const cancel = this.schedule(
        () => {
          signal?.removeEventListener('abort', onAbort);
          resolve();
        },
        delay,
        true,
      );
      const onAbort = (): void => {
        cancel();
        reject(abortReason(signal!));
      };
      signal?.addEventListener('abort', onAbort, { once: true });
    });
    if (this.autoAdvanceSleeps && delay !== Infinity) void this.drive();
    return done;
  }

  setTimer(fn: () => void, ms: number): () => void {
    return this.schedule(fn, checkDuration('setTimer', ms), false);
  }

  private schedule(fn: () => void, ms: number, sleep: boolean): () => void {
    if (ms === Infinity) return () => {};
    const timer: Timer = { at: this.time + ms, seq: this.seq++, fn, ...(sleep && { sleep: true as const }) };
    this.timers.push(timer);
    return () => {
      this.timers = this.timers.filter((t) => t !== timer);
    };
  }

  /**
   * Auto-advance: while a sleep is pending, let everything else settle, then
   * fire the next timer due no later than the earliest sleep. One timer at a
   * time, so a timeout that cancels a sleep stops the jump at the timeout.
   */
  private async drive(): Promise<void> {
    if (this.driving) return;
    this.driving = true;
    try {
      for (;;) {
        await flushMicrotasks();
        let wake: number | undefined;
        for (const t of this.timers) if (t.sleep && (wake === undefined || t.at < wake)) wake = t.at;
        if (wake === undefined) break;
        try {
          this.fire(this.nextDue(wake)!);
        } catch (error) {
          // A throwing timer (a failed expect() in a callback) must not stall the
          // sleeps still pending: report it as uncaught, as a real timer would.
          queueMicrotask(() => {
            throw error;
          });
        }
      }
    } finally {
      this.driving = false;
    }
  }

  private fire(timer: Timer): void {
    this.time = Math.max(this.time, timer.at);
    this.timers = this.timers.filter((t) => t !== timer);
    timer.fn();
  }

  /** Advances virtual time, firing due timers in order, flushing microtasks between them. */
  async advance(ms: number): Promise<void> {
    const target = this.time + checkDuration('advance', ms);
    for (;;) {
      await flushMicrotasks();
      const next = this.nextDue(target);
      if (!next) break;
      this.fire(next);
    }
    // Auto-advanced sleeps may already have moved time past the target.
    this.time = Math.max(this.time, target);
    await flushMicrotasks();
  }

  /** Timers scheduled and not yet fired or cancelled. */
  get pendingTimers(): number {
    return this.timers.length;
  }

  private nextDue(limit: number): Timer | undefined {
    let best: Timer | undefined;
    for (const t of this.timers) {
      if (t.at <= limit && (!best || t.at < best.at || (t.at === best.at && t.seq < best.seq))) best = t;
    }
    return best;
  }
}

// Captured at load, so a test runner's fake timers (vi.useFakeTimers) cannot
// stall ManualClock.advance() and flushMicrotasks().
const realTurn: (fn: () => void) => unknown = (() => {
  const g = globalThis as { setImmediate?: (fn: () => void) => unknown; setTimeout: (fn: () => void, ms: number) => unknown };
  const immediate = g.setImmediate;
  const timeout = g.setTimeout;
  return immediate ? (fn: () => void) => immediate(fn) : (fn: () => void) => timeout(fn, 0);
})();

/** Lets all pending promise chains settle (a macrotask turn drains the microtask queue). */
export async function flushMicrotasks(rounds = 3): Promise<void> {
  const turn = realTurn;
  for (let i = 0; i < rounds; i++) await new Promise<void>((resolve) => turn(resolve));
}
