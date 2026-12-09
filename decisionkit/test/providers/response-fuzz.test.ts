// Property test: whatever JSON a provider answers with, an adapter either
// returns well-formed answers or fails with a classified DecisionError. A
// TypeError from reading a malformed body would surface as a retryable
// `network` error (and say nothing useful), so that never happens.
import { describe, expect, it } from 'vitest';
import { AllTargetsFailedError, DecisionError, createDecisionClient, q } from '../../src/index.js';
import { jsonResponse } from '../helpers/fetch.js';
import type { FetchLike } from '../../src/core/http.js';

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

// The vocabulary of every adapter's response parser, so random bodies reach deep paths.
const KEYS = [
  'answers', 'model', 'usage', 'error', 'message', 'code', 'details', 'reason', 'prompt_feedback', 'block_reason',
  'block_reason_message', 'type', 'noul', 'choice', 'score', 'probabilities', 'probability', 'confidence', 'name',
  'value', 'refusal', 'total_input_tokens', 'total_output_tokens', 'total_tokens', 'input_tokens', 'output_tokens',
  'prompt_tokens', 'completion_tokens', 'id', 'b', 'c', 's', 'm_0', 'm_1', 'm[0]', 'm[1]', 'calm', 'angry', 'lo', 'hi', '0', '1', '2', '__proto__',
];
const TYPES = ['noul', 'choice', 'score', 'predicate', 'refusal', 'boolean', 'level', 'multi'];
const SCALARS: unknown[] = [0, 1, 0.5, 0.25, -1, 2, 1e308, -0, 3, '0.5', '', 'calm', 'angry', 'lo', 'hi', true, false, null, 'b', 'c', 's'];

function value(rng: () => number, depth: number): unknown {
  const r = rng();
  if (depth <= 0 || r < 0.45) return SCALARS[Math.floor(rng() * SCALARS.length)];
  if (r < 0.6) return Array.from({ length: Math.floor(rng() * 4) }, () => value(rng, depth - 1));
  return object(rng, depth - 1);
}

function object(rng: () => number, depth: number): Record<string, unknown> {
  const out: Record<string, unknown> = {};
  const n = Math.floor(rng() * 5);
  for (let i = 0; i < n; i++) {
    const key = KEYS[Math.floor(rng() * KEYS.length)]!;
    const v = key === 'type' ? TYPES[Math.floor(rng() * TYPES.length)] : value(rng, depth);
    Object.defineProperty(out, key, { value: v, enumerable: true, writable: true, configurable: true });
  }
  return out;
}

/** Mostly answer-shaped: an `answers` map or list whose entries look like answers. */
function body(rng: () => number): unknown {
  const r = rng();
  if (r < 0.05) return value(rng, 3);
  const entry = () => ({ ...object(rng, 2), type: TYPES[Math.floor(rng() * TYPES.length)], ...(rng() < 0.5 && { name: ['b', 'c', 's', 'm[0]'][Math.floor(rng() * 4)] }) });
  const answers =
    rng() < 0.5
      ? Array.from({ length: Math.floor(rng() * 5) }, entry)
      : Object.fromEntries(['b', 'c', 's', 'm_0', 'm_1', 'm[0]', 'm[1]', 'q1', 'q2'].filter(() => rng() < 0.6).map((k) => [k, rng() < 0.85 ? entry() : value(rng, 2)]));
  return { ...object(rng, 2), answers };
}

const questions = {
  b: q.boolean('Spam?'),
  c: q.choice('Tone?', ['calm', 'angry']),
  s: q.score('Urgency?', ['lo', 'hi']),
  m: q.multi('Topics?', ['x', 'y']),
};

const providers = {
  openai: { type: 'openai', apiKey: 'k' },
  gemini: { type: 'gemini', apiKey: 'k' },
  jev: { type: 'jev', apiKey: 'k' },
  ollama: { type: 'ollama', defaultModel: 'nimble' },
} as const;

// A valid body per protocol for `questions`; mutations of it reach the parsers' later checks.
const systemOneAnswers = {
  b: { type: 'noul', noul: 0.9 },
  c: { type: 'choice', probabilities: { calm: 0.7, angry: 0.3 } },
  s: { type: 'score', probabilities: [0.2, 0.8] },
  m_0: { type: 'noul', noul: 0.6 },
  m_1: { type: 'noul', noul: 0.1 },
};
const valid: Record<keyof typeof providers, unknown> = {
  openai: {
    model: 'gpt-6-luna',
    answers: [
      { type: 'predicate', name: 'b', probability: 0.9 },
      { type: 'choice', name: 'c', probabilities: [{ value: 'calm', probability: 0.7 }, { value: 'angry', probability: 0.3 }] },
      { type: 'score', name: 's', probabilities: [{ value: 0, probability: 0.2 }, { value: 1, probability: 0.8 }] },
      { type: 'predicate', name: 'm[0]', probability: 0.6 },
      { type: 'predicate', name: 'm[1]', probability: 0.1 },
    ],
  },
  gemini: { answers: { ...systemOneAnswers, s: { type: 'score', probabilities: { 0: 0.2, 1: 0.8 } } } },
  jev: { answers: systemOneAnswers },
  ollama: { answers: systemOneAnswers },
};

/** Applies 1–3 random edits (drop, replace, retype, duplicate) somewhere in a copy of `json`. */
function mutate(json: unknown, rng: () => number): unknown {
  const copy = structuredClone(json);
  const edits = 1 + Math.floor(rng() * 3);
  for (let e = 0; e < edits; e++) {
    // Walk to a random container.
    let node: any = copy;
    for (let depth = 0; depth < 4; depth++) {
      const keys = node && typeof node === 'object' ? Object.keys(node) : [];
      if (keys.length === 0 || rng() < 0.25) break;
      const next = node[keys[Math.floor(rng() * keys.length)]!];
      if (!next || typeof next !== 'object') break;
      node = next;
    }
    if (!node || typeof node !== 'object') continue;
    const keys = Object.keys(node);
    const key = keys[Math.floor(rng() * keys.length)];
    const r = rng();
    if (key === undefined || r < 0.15) node[Array.isArray(node) ? node.length : KEYS[Math.floor(rng() * KEYS.length)]!] = value(rng, 2);
    else if (r < 0.4) Array.isArray(node) ? node.splice(Number(key), 1) : delete node[key];
    else if (r < 0.55 && key === 'type') node[key] = TYPES[Math.floor(rng() * TYPES.length)];
    else if (r < 0.7) node[key] = SCALARS[Math.floor(rng() * SCALARS.length)];
    else node[key] = value(rng, 2);
  }
  return copy;
}

const inRange = (p: unknown) => typeof p === 'number' && p >= 0 && p <= 1;
const CRASH = /Cannot read|is not a function|is not iterable|undefined is not|null is not|Maximum call stack/;

describe.each(Object.keys(providers) as Array<keyof typeof providers>)('%s: random response bodies', (name) => {
  it('return valid answers or a classified error, never a crash', async () => {
    const seeds = Number(process.env.RESPONSE_FUZZ_SEEDS ?? 1500);
    let ok = 0;
    for (let seed = 1; seed <= seeds; seed++) {
      const rng = mulberry32(seed * 7919 + name.length);
      const json = seed === 1 ? valid[name] : rng() < 0.5 ? mutate(valid[name], rng) : body(rng);
      const fetch: FetchLike = async () => jsonResponse(json);
      const client = createDecisionClient({ providers: { [name]: providers[name] }, retry: { maxRetries: 0 }, fetch });
      try {
        const { answers } = await client.decide({ input: 'x', questions });
        ok++;
        if (seed === 1) expect(answers.c.choice).toBe('calm');
        expect(inRange(answers.b.probability) && inRange(answers.b.confidence), `seed ${seed}`).toBe(true);
        expect(['calm', 'angry'], `seed ${seed}`).toContain(answers.c.choice);
        expect(inRange(answers.c.confidence) && inRange(answers.s.confidence), `seed ${seed}`).toBe(true);
        expect([0, 1], `seed ${seed}`).toContain(answers.s.level);
        expect(Object.values(answers.m.probabilities).every(inRange), `seed ${seed}`).toBe(true);
      } catch (error) {
        if (!(error instanceof AllTargetsFailedError)) throw error;
        const last = error.lastError;
        expect(last, `seed ${seed}: ${JSON.stringify(json)}`).toBeInstanceOf(DecisionError);
        expect(last!.code, `seed ${seed}: ${last!.message} ${JSON.stringify(json)}`).not.toBe('network');
        expect(last!.message, `seed ${seed}: ${JSON.stringify(json)}`).not.toMatch(CRASH);
      }
    }
    // Mutations that keep a body valid (an extra key, a value nudged within
    // range) exercise the success side too.
    expect(ok).toBeGreaterThan(seeds / 50);
  }, 120_000);
});
