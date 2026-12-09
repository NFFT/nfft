/**
 * Round-trip property test: for every wire protocol a fake server (an injected
 * `fetch`) parses the request the adapter actually sent, answers it with
 * random, valid probabilities in that protocol, and remembers what it sent
 * per (request, wire question id, option/level). The client's answers must
 * then reflect exactly what the server sent: right question, right option,
 * right level, argmax and threshold applied, across chunked requests too.
 *
 * The server derives everything from the wire request (ids, choice values /
 * criteria keys, level count); it never looks at the test's question objects.
 * The test links its questions to the server's records through the
 * instructions text (each question's is unique, and a multi option's is
 * `multiOptionInstructions(instructions, option)`), never through wire ids,
 * so a mixed-up id mapping is caught.
 *
 * Seeds per protocol: ROUNDTRIP_SEEDS (default 300). A failure names the
 * protocol and seed; ROUNDTRIP_SEED=<n> reruns just that seed.
 */
import { describe, expect, it } from 'vitest';
import { AllTargetsFailedError, DecisionError } from '../../src/core/errors.js';
import { createDecisionClient, multiOptionInstructions, q } from '../../src/index.js';
import type { ProviderConfig } from '../../src/providers/index.js';
import type { LevelSpec, OptionSpec, Question } from '../../src/types.js';

// ---------------------------------------------------------------------------
// PRNG
// ---------------------------------------------------------------------------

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

type Rnd = () => number;
const int = (rnd: Rnd, lo: number, hi: number) => lo + Math.floor(rnd() * (hi - lo + 1));
const pick = <T>(rnd: Rnd, xs: readonly T[]): T => xs[Math.floor(rnd() * xs.length)]!;
function shuffle<T>(rnd: Rnd, xs: readonly T[]): T[] {
  const out = [...xs];
  for (let i = out.length - 1; i > 0; i--) {
    const j = Math.floor(rnd() * (i + 1));
    [out[i], out[j]] = [out[j]!, out[i]!];
  }
  return out;
}

// ---------------------------------------------------------------------------
// Fake servers
// ---------------------------------------------------------------------------

type Kind = 'boolean' | 'choice' | 'score';

/** What the server answered for one wire question. */
interface Sent {
  request: number;
  wireId: string;
  instructions: string;
  kind: Kind;
  /** boolean: P(true). */
  p?: number;
  /** choice: probability per wire option value, in wire order. */
  choice?: Array<[value: string, p: number]>;
  /** score: probability per level index, and the expected score sent. */
  levels?: number[];
  /** The expected score (0-based) the client should report, and whether it must match exactly (it was sent as is). */
  score?: number;
  exactScore?: boolean;
}

interface Server {
  fetch: (url: string, init: RequestInit) => Promise<Response>;
  sent: Sent[];
  /** Questions per wire request. */
  requestSizes: number[];
  /** Remembered probabilities: `${request}\0${wireId}\0${option|level}`. */
  memory: Map<string, number>;
}

const json = (body: unknown, status = 200) =>
  new Response(JSON.stringify(body), { status, headers: { 'content-type': 'application/json', 'x-request-id': 'rt' } });

/** Wire-level answer generator shared by the three protocols. */
function makeServer(
  seed: number,
  protocol: Protocol,
  answer: (body: any, ctx: AnswerCtx) => unknown,
): Server {
  const rnd = mulberry32(seed ^ 0x5eed);
  const sent: Sent[] = [];
  const requestSizes: number[] = [];
  const memory = new Map<string, number>();
  const used = new Set<number>();
  /** A probability not sent before in this decide() call, so a mix-up cannot go unnoticed. */
  const fresh = (draw: () => number): number => {
    for (;;) {
      const p = draw();
      if (!used.has(p)) {
        used.add(p);
        return p;
      }
    }
  };
  const dist = (n: number): number[] => {
    for (;;) {
      const raw = Array.from({ length: n }, () => 0.02 + rnd());
      const total = raw.reduce((a, b) => a + b, 0);
      const out = raw.map((x) => x / total);
      if (new Set(out).size === n && out.every((p) => !used.has(p))) {
        out.forEach((p) => used.add(p));
        return out;
      }
    }
  };
  let requests = 0;
  const fetch = async (url: string, init: RequestInit): Promise<Response> => {
    const request = requests++;
    const headers = new Headers(init.headers);
    const problem = checkTransport(protocol, url, headers);
    if (problem) return json({ error: { message: problem, code: 400 } }, 400);
    const body = JSON.parse(String(init.body));
    const ctx: AnswerCtx = {
      rnd,
      boolean(wireId, instructions) {
        const p = fresh(rnd);
        sent.push({ request, wireId, instructions, kind: 'boolean', p });
        memory.set(`${request}\0${wireId}\0true`, p);
        return p;
      },
      choice(wireId, instructions, values) {
        const ps = dist(values.length);
        sent.push({ request, wireId, instructions, kind: 'choice', choice: values.map((v, i) => [v, ps[i]!]) });
        values.forEach((v, i) => memory.set(`${request}\0${wireId}\0${v}`, ps[i]!));
        return ps;
      },
      score(wireId, instructions, n, base = 0) {
        const ps = dist(n);
        const score = ps.reduce((acc, p, i) => acc + p * i, 0);
        // On another scale the client must drop the server's score and compute its own.
        sent.push({ request, wireId, instructions, kind: 'score', levels: ps, score, exactScore: base === 0 });
        ps.forEach((p, i) => memory.set(`${request}\0${wireId}\0${i}`, p));
        return { ps, score: score + base };
      },
    };
    const before = sent.length;
    const out = answer(body, ctx);
    requestSizes.push(sent.length - before);
    return typeof out === 'string' ? json({ error: { message: out, code: 400 } }, 400) : json(out);
  };
  return { fetch, sent, requestSizes, memory };
}

interface AnswerCtx {
  rnd: Rnd;
  boolean(wireId: string, instructions: string): number;
  choice(wireId: string, instructions: string, values: string[]): number[];
  /** `base` 1: the server numbers levels from 1 (OpenAI leaves the base open); its `score` is then on that scale. */
  score(wireId: string, instructions: string, levels: number, base?: 0 | 1): { ps: number[]; score: number };
}

function checkTransport(protocol: Protocol, url: string, headers: Headers): string | undefined {
  switch (protocol) {
    case 'openai':
      if (url !== 'https://api.openai.com/v1/decisions') return `unexpected url ${url}`;
      if (headers.get('authorization') !== 'Bearer k') return 'bad auth';
      return undefined;
    case 'gemini':
      if (url !== 'https://generativelanguage.googleapis.com/v1beta/decisions') return `unexpected url ${url}`;
      if (headers.get('x-goog-api-key') !== 'k') return 'bad auth';
      return undefined;
    case 'jev':
      if (url !== 'https://api.typesafe.ai/v1/systemone') return `unexpected url ${url}`;
      if (headers.get('authorization') !== 'Bearer k') return 'bad auth';
      return undefined;
    case 'ollama':
      if (url !== 'http://localhost:11434/v1/systemone') return `unexpected url ${url}`;
      return undefined;
  }
}

const argmaxIndex = (ps: readonly number[]) => ps.reduce((best, p, i) => (p > ps[best]! ? i : best), 0);

/** OpenAI Decisions: `questions: [{type, name, instructions, choices|levels}]` → `answers: [...]` in order. */
function openaiServer(seed: number): Server {
  return makeServer(seed, 'openai', (body, ctx) => {
    if (body.model !== 'gpt-6-luna') return `unexpected model ${body.model}`;
    if (!Array.isArray(body.questions) || body.questions.length < 1 || body.questions.length > 400) return 'questions must have 1..400 items';
    // The spec does not pin the base of score level indices: some requests number them from 1.
    const oneBased = ctx.rnd() < 0.3;
    const answers = body.questions.map((wq: any) => {
      const name: string = wq.name;
      switch (wq.type) {
        case 'predicate':
          return { type: 'predicate', name, probability: ctx.boolean(name, wq.instructions) };
        case 'choice': {
          const values: unknown[] = wq.choices.map((c: any) => c.value);
          if (values.length < 2 || values.length > 255) throw new Error('choices must have 2..255 items');
          if (values.every((v) => typeof v === 'boolean')) {
            // A typed true/false choice: answered as one, remembered as P(true).
            const pTrue = ctx.boolean(name, wq.instructions);
            const entries = values.map((v) => ({ value: v, probability: v ? pTrue : 1 - pTrue }));
            return { type: 'choice', name, choice: pTrue >= 0.5, confidence: Math.max(pTrue, 1 - pTrue), probabilities: shuffle(ctx.rnd, entries) };
          }
          if (!values.every((v) => typeof v === 'string')) throw new Error('mixed choice value types');
          const ps = ctx.choice(name, wq.instructions, values as string[]);
          const best = argmaxIndex(ps);
          const entries = values.map((value, i) => ({ value, probability: ps[i]! }));
          return { type: 'choice', name, choice: values[best], confidence: ps[best], probabilities: shuffle(ctx.rnd, entries) };
        }
        case 'score': {
          const labels: string[] = wq.levels.map((l: any) => l.label);
          if (labels.length < 2 || labels.length > 10) throw new Error('levels must have 2..10 items');
          const base = oneBased ? 1 : 0;
          const { ps, score } = ctx.score(name, wq.instructions, labels.length, base);
          const entries = labels.map((label, i) => ({ value: i + base, label, probability: ps[i]! }));
          return { type: 'score', name, score, confidence: ps[argmaxIndex(ps)], probabilities: shuffle(ctx.rnd, entries) };
        }
        default:
          throw new Error(`unknown question type ${wq.type}`);
      }
    });
    return { id: 'dec_1', object: 'decision', model: body.model, answers, usage: { input_tokens: 10, output_tokens: 1, total_tokens: 11 } };
  });
}

const GEMINI_ID = /^[A-Za-z0-9_-]{1,64}$/;

/** Gemini Decisions: `questions: { [id]: {type: noul|choice|score, criteria} }` → `answers: { [id]: ... }`. */
function geminiServer(seed: number): Server {
  return makeServer(seed, 'gemini', (body, ctx) => {
    if (body.model !== 'gemini-decision-1') return `unexpected model ${body.model}`;
    const answers: Record<string, unknown> = {};
    for (const [id, wq] of Object.entries<any>(body.questions)) {
      if (!GEMINI_ID.test(id)) return `invalid question id ${JSON.stringify(id)}`;
      switch (wq.type) {
        case 'noul': {
          const p = ctx.boolean(id, wq.instructions);
          answers[id] = { type: 'noul', noul: p, confidence: Math.abs(2 * p - 1) };
          break;
        }
        case 'choice': {
          const values = Object.keys(wq.criteria);
          const ps = ctx.choice(id, wq.instructions, values);
          const best = argmaxIndex(ps);
          const probabilities = Object.fromEntries(shuffle(ctx.rnd, values.map((v, i) => [v, ps[i]!] as const)));
          answers[id] = { type: 'choice', choice: values[best], confidence: ps[best], probabilities };
          break;
        }
        case 'score': {
          const { ps, score } = ctx.score(id, wq.instructions, wq.criteria.length);
          answers[id] = { type: 'score', score, confidence: ps[argmaxIndex(ps)], probabilities: Object.fromEntries(ps.map((p, i) => [String(i), p])) };
          break;
        }
        default:
          return `unknown question type ${wq.type}`;
      }
    }
    return { answers, usage: { total_input_tokens: 10, total_output_tokens: 1, total_tokens: 11 } };
  });
}

const SYSTEM_ONE_ID = /^[A-Za-z0-9_.-]{1,100}$/; // Ollama Cloud's name rule, the strictest documented one

/** System One (Jev / Ollama): `questions: { [id]: {type, instructions, criteria} }` → `answers: { [id]: ... }`. */
function systemOneServer(seed: number, protocol: 'jev' | 'ollama'): Server {
  return makeServer(seed, protocol, (body, ctx) => {
    const model = protocol === 'jev' ? 'jev-latest' : 'nimble';
    if (body.model !== model) return `unexpected model ${body.model}`;
    if (body.state !== 'text') return 'unexpected state';
    const answers: Record<string, unknown> = {};
    for (const [id, wq] of Object.entries<any>(body.questions)) {
      if (!SYSTEM_ONE_ID.test(id)) return `invalid question id ${JSON.stringify(id)}`;
      if (typeof wq.instructions !== 'string' || wq.instructions === '') return 'instructions required';
      switch (wq.type) {
        case 'noul': {
          const p = ctx.boolean(id, wq.instructions);
          // vLLM-style extras on some answers (docs/protocols/local.md); `noul` stays authoritative.
          answers[id] = ctx.rnd() < 0.3 ? { type: 'noul', noul: p, probabilities: { yes: p, no: 1 - p }, confidence: 0.5 } : { type: 'noul', noul: p };
          break;
        }
        case 'choice': {
          const values = Object.keys(wq.criteria);
          if (values.length < 2 || values.length > (protocol === 'ollama' ? 26 : 255)) return `choice "${id}" has ${values.length} options`;
          const ps = ctx.choice(id, wq.instructions, values);
          const best = argmaxIndex(ps);
          const probabilities = Object.fromEntries(values.map((v, i) => [v, ps[i]!] as const));
          answers[id] = { type: 'choice', choice: values[best], confidence: ps[best], probabilities };
          break;
        }
        case 'score': {
          const criteria: string[] = wq.criteria;
          const { ps, score } = ctx.score(id, wq.instructions, criteria.length);
          answers[id] = {
            type: 'score',
            score,
            confidence: ps[argmaxIndex(ps)],
            legend: Object.fromEntries(criteria.map((c, i) => [String(i), c])),
            probabilities: Object.fromEntries(ps.map((p, i) => [String(i), p])),
          };
          break;
        }
        default:
          return `unknown question type ${wq.type}`;
      }
    }
    return { model, answers, usage: { input_tokens: 10, output_tokens: 1 } };
  });
}

// ---------------------------------------------------------------------------
// Random question sets
// ---------------------------------------------------------------------------

const LONG = 'x'.repeat(56);
const ID_POOL = [
  'a-b', 'a_b', 'a.b', 'A b', 'a b', 'größe', 'constructor', 'toString', 'hasOwnProperty', 'valueOf', '__defineGetter__',
  'm', 'm[0]', 'm[1]', 'm_0', 'm_1', 'm[0]_', 'topics', 'topics_0', '1', '2', '10', '0', 'q0', 'q1', 'q0_2',
  '!!!', '???', '😀', ' lead', 'a/b', 'ns:key', 'is.billing?', 'is_billing',
  `${LONG}aaaaaaaaaaaaaa`, `${LONG}bbbbbbbbbbbbbb`, `${LONG}.c`, `${LONG}`, 'y'.repeat(64), 'z'.repeat(65), 'z'.repeat(70),
];
const OPTION_POOL = [
  'a b', "it's", 'say "hi"', 'größe', '1', '2', '10', '0', 'constructor', 'toString', 'hasOwnProperty', 'valueOf',
  'true', 'false', 'null', 'a.b', 'a-b', 'a_b', 'x,y', '😀 emoji', 'back\\slash', 'café', 'A', 'a', '[0]', 'label: colon',
  'o'.repeat(100), 'yes', 'no',
];
const LEVEL_POOL = ['0', '1', '2', 'low', 'medium', 'high', 'größe', 'toString', 'constructor', 'a: b', ' spaced', 'say "hi"', 'Low', 'n/a'];
const DESCRIPTIONS = ['', 'plain', 'with "quotes"', 'ümlaut ß', 'colon: inside', 'multi\nline'];

/** What the test asked, kept apart from the question objects the client gets. */
type Spec =
  | { id: string; type: 'boolean'; instructions: string }
  | { id: string; type: 'choice'; instructions: string; values: string[] }
  | { id: string; type: 'score'; instructions: string; labels: string[] }
  | { id: string; type: 'multi'; instructions: string; options: OptionSpec[] };

function distinct<T>(rnd: Rnd, pool: readonly T[], n: number): T[] {
  return shuffle(rnd, pool).slice(0, n);
}

function describeMaybe(rnd: Rnd): string | undefined {
  return rnd() < 0.3 ? pick(rnd, DESCRIPTIONS) : undefined;
}

function genQuestions(rnd: Rnd, count: number, opts: { maxChoice: number; maxLevels: number; uniqueIds?: boolean; oversizedChoice?: number }) {
  const ids = count <= ID_POOL.length && !opts.uniqueIds ? distinct(rnd, ID_POOL, count) : Array.from({ length: count }, (_, i) => `${pick(rnd, ID_POOL)}~${i}`);
  // Often pit a multi question against ids that look like its expanded sub-ids.
  const family = !opts.uniqueIds && count >= 2 && opts.oversizedChoice === undefined && rnd() < 0.3;
  if (family) {
    const base = pick(rnd, ['m', 'topics']);
    const lookalikes = shuffle(rnd, [`${base}[0]`, `${base}[1]`, `${base}_0`, `${base}[0]_`]).slice(0, Math.min(count - 1, int(rnd, 1, 3)));
    const rest = ids.filter((id) => id !== base && !lookalikes.includes(id)).slice(0, count - 1 - lookalikes.length);
    ids.splice(0, ids.length, base, ...shuffle(rnd, [...lookalikes, ...rest]));
  }
  const questions: Record<string, Question> = {};
  const specs: Spec[] = [];
  ids.forEach((id, i) => {
    const instructions = `Q${i} «${id}»: is it so?`;
    const kind =
      opts.oversizedChoice !== undefined && i === 0
        ? 'choice'
        : family && i === 0
          ? 'multi'
          : pick(rnd, ['boolean', 'choice', 'score', 'multi'] as const);
    switch (kind) {
      case 'boolean': {
        const t = describeMaybe(rnd);
        const f = describeMaybe(rnd);
        questions[id] = q.boolean(instructions, { ...(t !== undefined && { trueDescription: t }), ...(f !== undefined && { falseDescription: f }) });
        specs.push({ id, type: 'boolean', instructions });
        break;
      }
      case 'choice': {
        // One choice may be made deliberately larger than the provider allows (see runSeed).
        const size = opts.oversizedChoice !== undefined && i === 0 ? opts.oversizedChoice : int(rnd, 2, Math.min(6, opts.maxChoice));
        const values = distinct(rnd, OPTION_POOL, size);
        const options = values.map((value) => {
          const description = describeMaybe(rnd);
          return description === undefined && rnd() < 0.5 ? value : { value, ...(description !== undefined && { description }) };
        });
        questions[id] = q.choice(instructions, options);
        specs.push({ id, type: 'choice', instructions, values });
        break;
      }
      case 'score': {
        const labels = distinct(rnd, LEVEL_POOL, int(rnd, 2, Math.min(5, opts.maxLevels)));
        const levels: Array<string | LevelSpec> = labels.map((label) => {
          const description = describeMaybe(rnd);
          return description === undefined ? label : { label, description };
        });
        questions[id] = q.score(instructions, levels);
        specs.push({ id, type: 'score', instructions, labels });
        break;
      }
      case 'multi': {
        const options: OptionSpec[] = distinct(rnd, OPTION_POOL, int(rnd, 2, 5)).map((value) => {
          const description = describeMaybe(rnd);
          return description === undefined ? { value } : { value, description };
        });
        // Mix the string and object forms.
        questions[id] = q.multi(instructions, options.map((o) => (o.description === undefined && rnd() < 0.5 ? o.value : o)));
        specs.push({ id, type: 'multi', instructions, options });
        break;
      }
    }
  });
  return { questions, specs };
}

// ---------------------------------------------------------------------------
// Running one seed
// ---------------------------------------------------------------------------

type Protocol = 'openai' | 'gemini' | 'jev' | 'ollama';

const BASE_CONFIG: Record<Protocol, ProviderConfig> = {
  openai: { type: 'openai', apiKey: 'k' },
  gemini: { type: 'gemini', apiKey: 'k' },
  jev: { type: 'jev', apiKey: 'k' },
  ollama: { type: 'ollama', defaultModel: 'nimble' },
};
const NATIVE_MAX: Record<Protocol, number> = { openai: 400, gemini: 1000, jev: 32, ollama: 64 };
const SERVERS: Record<Protocol, (seed: number) => Server> = {
  openai: openaiServer,
  gemini: geminiServer,
  jev: (seed) => systemOneServer(seed, 'jev'),
  ollama: (seed) => systemOneServer(seed, 'ollama'),
};

interface Outcome {
  skipped: boolean;
  /** Wire requests the server received. */
  requests: number;
}

async function runSeed(protocol: Protocol, seed: number, mode: 'small' | 'large'): Promise<Outcome> {
  const rnd = mulberry32(seed * 7919 + protocol.length);
  const limitOverride = mode === 'small' && rnd() < 0.35 ? int(rnd, 1, 4) : undefined;
  const maxQuestions = limitOverride ?? NATIVE_MAX[protocol];
  const count = mode === 'small' ? int(rnd, 1, 8) : NATIVE_MAX[protocol] + int(rnd, 1, 40);
  // Rarely, Ollama gets a 27-option choice (its preset allows 26): the client
  // must refuse that target before sending anything (the only allowed skip).
  const oversized = protocol === 'ollama' && mode === 'small' && rnd() < 0.04;
  const { questions, specs } = genQuestions(rnd, count, {
    maxChoice: protocol === 'ollama' ? 26 : 255,
    maxLevels: 10,
    uniqueIds: mode === 'large',
    ...(oversized && { oversizedChoice: 27 }),
  });
  const server = SERVERS[protocol](seed);
  const config = { ...BASE_CONFIG[protocol], ...(limitOverride !== undefined && { limits: { maxQuestions: limitOverride } }) } as ProviderConfig;
  const where = `${protocol} seed ${seed} (${mode}${limitOverride !== undefined ? `, maxQuestions ${limitOverride}` : ''}); questions: ${JSON.stringify(questions)}`;

  let result;
  try {
    const client = createDecisionClient({
      providers: { p: config },
      fetch: server.fetch,
      retry: { maxRetries: 0 },
      maxConcurrentChunks: int(rnd, 1, 4),
    });
    result = await client.decide({ input: 'text', questions }, { retry: { maxRetries: 0 } });
  } catch (error) {
    // Only a refusal to even try (provider limits, configuration) may be skipped.
    const refusedUpFront =
      error instanceof DecisionError &&
      server.requestSizes.length === 0 &&
      (error instanceof AllTargetsFailedError
        ? error.attempts.length > 0 && error.attempts.every((a) => a.skipped && (a.error?.code === 'configuration' || a.error?.code === 'unsupported'))
        : error.code === 'configuration' || error.code === 'unsupported');
    if (refusedUpFront) {
      expect(oversized, `${where}: skipped (${(error as Error).message}) without an oversized question`).toBe(true);
      return { skipped: true, requests: 0 };
    }
    throw new Error(`${where}\n→ ${error instanceof Error ? `${error.name}: ${error.message}` : String(error)}`, { cause: error });
  }

  expect(oversized, `${where}: a 27-option choice reached the server`).toBe(false);
  // Every question was asked exactly once, and nothing else was.
  const expectedWire = specs.reduce((n, s) => n + (s.type === 'multi' ? s.options.length : 1), 0);
  expect(server.sent.length, `${where}: wire question count`).toBe(expectedWire);
  for (const size of server.requestSizes) expect(size, `${where}: request size`).toBeLessThanOrEqual(maxQuestions);
  expect(server.requestSizes.length, `${where}: request count`).toBeGreaterThanOrEqual(Math.ceil(expectedWire / maxQuestions));
  const byInstructions = new Map<string, Sent>();
  for (const s of server.sent) {
    expect(byInstructions.has(s.instructions), `${where}: asked twice: ${s.instructions}`).toBe(false);
    byInstructions.set(s.instructions, s);
    // The memory agrees with the record (guards the server itself).
    if (s.kind === 'boolean') expect(server.memory.get(`${s.request}\0${s.wireId}\0true`)).toBe(s.p);
  }
  const record = (instructions: string, kind: Kind): Sent => {
    const s = byInstructions.get(instructions);
    expect(s, `${where}: never asked: ${instructions}`).toBeDefined();
    expect(s!.kind, `${where}: wire kind for ${instructions}`).toBe(kind);
    return s!;
  };

  const answers = result.answers as Record<string, any>;
  expect(Object.keys(answers).sort(), `${where}: answer ids`).toEqual(specs.map((s) => s.id).sort());
  for (const spec of specs) {
    const a = answers[spec.id];
    const at = `${where}: question ${JSON.stringify(spec.id)}`;
    switch (spec.type) {
      case 'boolean': {
        const p = record(spec.instructions, 'boolean').p!;
        expect(a, at).toEqual({ type: 'boolean', probability: p, value: p >= 0.5, confidence: Math.max(p, 1 - p), ...(a.providerConfidence !== undefined && { providerConfidence: a.providerConfidence }) });
        break;
      }
      case 'choice': {
        const s = record(spec.instructions, 'choice');
        expect(s.choice!.map(([v]) => v).sort(), `${at}: wire options`).toEqual([...spec.values].sort());
        const sent = new Map(s.choice);
        expect(a.type, at).toBe('choice');
        expect(Object.keys(a.probabilities).sort(), `${at}: option keys`).toEqual([...spec.values].sort());
        for (const v of spec.values) expect(a.probabilities[v], `${at}: option ${JSON.stringify(v)}`).toBe(sent.get(v));
        const best = spec.values.reduce((b, v) => (sent.get(v)! > sent.get(b)! ? v : b));
        expect(a.choice, `${at}: choice`).toBe(best);
        expect(a.confidence, `${at}: confidence`).toBe(sent.get(best));
        break;
      }
      case 'score': {
        const s = record(spec.instructions, 'score');
        expect(s.levels!.length, `${at}: wire level count`).toBe(spec.labels.length);
        expect(a.type, at).toBe('score');
        expect(a.probabilities, `${at}: level probabilities`).toEqual(s.levels);
        const level = argmaxIndex(s.levels!);
        expect(a.level, `${at}: level`).toBe(level);
        expect(a.label, `${at}: label`).toBe(spec.labels[level]);
        expect(a.confidence, `${at}: confidence`).toBe(s.levels![level]);
        if (s.exactScore) expect(a.score, `${at}: score`).toBe(Math.min(spec.labels.length - 1, Math.max(0, s.score!)));
        else expect(a.score, `${at}: score (recomputed)`).toBeCloseTo(s.score!, 12);
        break;
      }
      case 'multi': {
        const ps = new Map(spec.options.map((o) => [o.value, record(multiOptionInstructions(spec.instructions, o), 'boolean').p!]));
        expect(a.type, at).toBe('multi');
        expect(Object.keys(a.probabilities).sort(), `${at}: option keys`).toEqual(spec.options.map((o) => o.value).sort());
        for (const [v, p] of ps) expect(a.probabilities[v], `${at}: option ${JSON.stringify(v)}`).toBe(p);
        const selected = [...ps].filter(([, p]) => p >= 0.5).sort((x, y) => y[1] - x[1]).map(([v]) => v);
        expect(a.selected, `${at}: selected`).toEqual(selected);
        break;
      }
    }
  }
  return { skipped: false, requests: server.requestSizes.length };
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

const SEEDS = Math.max(1, Number(process.env['ROUNDTRIP_SEEDS'] ?? 300) || 300);
const ONLY = process.env['ROUNDTRIP_SEED'] !== undefined ? Number(process.env['ROUNDTRIP_SEED']) : undefined;
const seeds = (n: number) => (ONLY !== undefined ? [ONLY] : Array.from({ length: n }, (_, i) => i + 1));
const PROTOCOLS: Protocol[] = ['openai', 'gemini', 'jev', 'ollama'];

describe('round trip: answers reflect exactly what the server sent', () => {
  for (const protocol of PROTOCOLS) {
    it(`${protocol}: ${ONLY ?? SEEDS} random question sets (1–8 questions, some chunked via limits.maxQuestions)`, async () => {
      let skipped = 0;
      let chunked = 0;
      const list = seeds(SEEDS);
      for (const seed of list) {
        const outcome = await runSeed(protocol, seed, 'small');
        if (outcome.skipped) skipped++;
        if (outcome.requests > 1) chunked++;
      }
      // Skips are only the rare deliberate oversized Ollama choices: a minority.
      expect(skipped).toBeLessThan(Math.max(1, list.length / 4));
      if (list.length >= 100) {
        expect(chunked, 'seeds split into several requests').toBeGreaterThan(list.length / 10);
        if (protocol === 'ollama') expect(skipped, 'oversized choices refused').toBeGreaterThan(0);
      }
    }, 120_000);

    it(`${protocol}: requests above the native question cap (${NATIVE_MAX[protocol]}) are chunked and merged`, async () => {
      const n = ONLY !== undefined ? 1 : Math.max(2, Math.round(SEEDS / (NATIVE_MAX[protocol] >= 400 ? 100 : 30)));
      for (const seed of seeds(n)) {
        const outcome = await runSeed(protocol, seed, 'large');
        expect(outcome.skipped).toBe(false);
        expect(outcome.requests).toBeGreaterThan(1);
      }
    }, 120_000);
  }
});
