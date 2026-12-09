// Runs each file in examples/ end to end, so the README's runnable examples
// cannot rot: hosted APIs answer 401 (no real request leaves the process), and
// local servers speak System One through a stubbed global fetch.
import { readdirSync } from 'node:fs';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';

const EXAMPLES = readdirSync(new URL('../examples/', import.meta.url))
  .filter((f) => f.endsWith('.ts'))
  .map((f) => f.slice(0, -'.ts'.length));

interface WireQuestion {
  type: string;
  criteria?: Record<string, unknown> | unknown[];
}

/** A confident System One answer to every question: yes, the first option, the last level. */
function systemOneAnswers(questions: Record<string, WireQuestion>): Record<string, unknown> {
  const answers: Record<string, unknown> = {};
  for (const [id, question] of Object.entries(questions)) {
    if (question.type === 'noul') answers[id] = { type: 'noul', noul: 0.95 };
    else if (question.type === 'choice') {
      const [first, ...rest] = Object.keys(question.criteria ?? {});
      answers[id] = { type: 'choice', choice: first, probabilities: Object.fromEntries([[first, 0.9], ...rest.map((o) => [o, 0.1 / rest.length])]) };
    } else if (question.type === 'score') {
      const n = (question.criteria as unknown[]).length;
      answers[id] = { type: 'score', probabilities: Object.fromEntries(Array.from({ length: n }, (_, i) => [String(i), i === n - 1 ? 0.9 : 0.1 / (n - 1)])) };
    }
  }
  return answers;
}

/** Imports (runs) examples/<name>.ts; the template keeps Vite's glob and tsc's extension rule both happy. */
const runExample = (name: string): Promise<unknown> => import(`../examples/${name}.ts`);

const requests: string[] = [];
const logged: string[] = [];

beforeEach(() => {
  requests.length = 0;
  logged.length = 0;
  vi.resetModules();
  vi.stubGlobal('fetch', async (input: string | URL | Request, init?: RequestInit) => {
    const url = new URL(typeof input === 'string' || input instanceof URL ? input : input.url);
    requests.push(`${url.host}${url.pathname}`);
    const local = url.hostname === '127.0.0.1' || url.hostname === 'localhost';
    if (!local) return new Response(JSON.stringify({ error: { message: 'stubbed: no real requests' } }), { status: 401 });
    const body = JSON.parse(String(init?.body)) as { model: string; questions: Record<string, WireQuestion> };
    return Response.json({ model: body.model, answers: systemOneAnswers(body.questions) });
  });
  const capture = (...args: unknown[]) => void logged.push(args.map((a) => (typeof a === 'string' ? a : JSON.stringify(a))).join(' '));
  vi.spyOn(console, 'log').mockImplementation(capture);
  vi.spyOn(console, 'warn').mockImplementation(capture);
  vi.spyOn(console, 'error').mockImplementation(capture);
  // Placeholder keys so hosted providers build; their requests get the stub's 401.
  for (const name of ['GEMINI_API_KEY', 'OPENAI_API_KEY', 'TYPESAFE_API_KEY']) vi.stubEnv(name, 'stub-key');
});

afterEach(() => {
  vi.unstubAllGlobals();
  vi.unstubAllEnvs();
  vi.restoreAllMocks();
});

describe('examples run end to end', () => {
  it('there are examples to run', () => {
    expect(EXAMPLES.length).toBeGreaterThanOrEqual(3);
  });

  it.each(EXAMPLES)('%s', async (file) => {
    await runExample(file);
    expect(requests.some((r) => r.startsWith('127.0.0.1') || r.startsWith('localhost')), 'reached the local server').toBe(true);
    expect(logged.join('\n')).not.toMatch(/Error|failed after|undefined/);
    expect(logged.length, 'printed its result').toBeGreaterThan(0);
  });

  it('support-triage falls back from the hosted targets to the local one', async () => {
    await runExample('support-triage');
    expect(requests).toEqual([
      'generativelanguage.googleapis.com/v1beta/decisions',
      'api.typesafe.ai/v1/systemone',
      'localhost:11434/v1/systemone',
    ]);
    expect(logged.filter((l) => l.startsWith('[decisions]'))).toHaveLength(2);
    expect(logged).toContain('→ route to billing: refund duplicate');
  });
});
