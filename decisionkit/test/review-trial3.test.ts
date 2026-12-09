// Found by a drop-in trial and a docs-vs-code review:
// - a hung primary retried at a long attempt timeout used up the call's
//   budget, and the timeout error did not say the fallbacks were never tried;
// - Ollama's 400 for a model that is not a decision model was an
//   `invalid_request` (llama.cpp's 501 for the same case is `unsupported`);
// - a 400 that OpenAI's `x-should-retry: true` marked retryable counted
//   against the circuit, although the docs say a bad request never does.
import { describe, expect, it } from 'vitest';
import { createDecisionClient, q, type DecisionError } from '../src/index.js';
import { countsAgainstCircuit } from '../src/core/circuit.js';
import { DecisionError as DE } from '../src/core/errors.js';
import { createSystemOneProvider } from '../src/providers/systemone.js';
import { ManualClock, createMockProvider } from '../src/testing.js';
import { fakeFetch } from './helpers/fetch.js';

const questions = { spam: q.boolean('Spam?') };
const caught = (p: Promise<unknown>) =>
  p.then(
    () => {
      throw new Error('resolved');
    },
    (e: DecisionError) => e,
  );

describe('a deadline spent before the fallbacks names them', () => {
  const hung = () => createMockProvider({ latencyMs: 60_000 });

  it('lists the targets never reached and how to leave them time', async () => {
    const client = createDecisionClient({
      providers: { primary: hung(), jev: createMockProvider(), local: createMockProvider() },
      route: ['primary', 'jev', 'local'],
      clock: new ManualClock(),
      random: () => 0.5,
    });
    const error = await caught(client.decide({ input: 'x', questions }, { timeoutMs: 2000, attemptTimeoutMs: 15_000 }));
    expect(error.code).toBe('timeout');
    expect(error.message).toBe(
      'decide() exceeded its 2000 ms budget before trying jev/mock-model, local/mock-model' +
        ' (a target may use up to attemptTimeoutMs per attempt, retries included; lower attemptTimeoutMs or retry.maxRetries to leave time for fallbacks)',
    );
  });

  it('only lists the targets after the ones that ran', async () => {
    const client = createDecisionClient({
      providers: { a: createMockProvider({ failures: ['authentication'] }), b: hung(), c: createMockProvider() },
      route: ['a', 'b', 'c'],
      clock: new ManualClock(),
    });
    const error = await caught(client.decide({ input: 'x', questions }, { timeoutMs: 1000 }));
    expect(error.message).toMatch(/budget before trying c\/mock-model \(/);
  });

  it('leaves out targets that would not have run: disabled, removed mid-call, after a terminal failure', async () => {
    const disabled = createDecisionClient({ providers: { primary: hung(), backup: createMockProvider() }, route: ['primary', 'backup'], clock: new ManualClock() });
    disabled.disable('backup');
    expect((await caught(disabled.decide({ input: 'x', questions }, { timeoutMs: 1000 }))).message).toBe('decide() exceeded its 1000 ms budget');

    const removed = createDecisionClient({ providers: { primary: hung(), backup: createMockProvider() }, route: ['primary', 'backup'], clock: new ManualClock() });
    const pending = caught(removed.decide({ input: 'x', questions }, { timeoutMs: 1000 }));
    removed.removeProvider('backup', { prune: true });
    expect((await pending).message).toBe('decide() exceeded its 1000 ms budget');

    const terminal = createDecisionClient({
      providers: { a: hung(), b: createMockProvider({ failures: ['invalid_request'] }), c: createMockProvider(), d: createMockProvider() },
      route: ['a', 'b', 'c', 'd'],
      fallbackOn: ['timeout', 'network', 'server'],
      hedge: { afterMs: 100, maxParallel: 2 },
      clock: new ManualClock(),
    });
    const error = await caught(terminal.decide({ input: 'x', questions }, { timeoutMs: 1000 }));
    expect([error.code, error.message]).toEqual(['timeout', 'decide() exceeded its 1000 ms budget']);
  });

  it('says nothing more when every target was tried', async () => {
    const client = createDecisionClient({ providers: { only: hung() }, clock: new ManualClock() });
    const error = await caught(client.decide({ input: 'x', questions }, { timeoutMs: 1000 }));
    expect(error.message).toBe('decide() exceeded its 1000 ms budget');
  });

  it('the advice works: a short attempt timeout reaches the fallback in time', async () => {
    const client = createDecisionClient({
      providers: { primary: hung(), backup: createMockProvider() },
      route: ['primary', 'backup'],
      clock: new ManualClock(),
    });
    const result = await client.decide({ input: 'x', questions }, { timeoutMs: 2000, attemptTimeoutMs: 400, retry: { maxRetries: 1 } });
    expect(result.provider).toBe('backup');
  });
});

describe("Ollama's 400 for a model that is not a decision model", () => {
  const ollama = () => createSystemOneProvider('local', { preset: 'ollama' });
  const ctx = (fetch: ReturnType<typeof fakeFetch>) => ({ model: 'llama3', signal: new AbortController().signal, fetch, attempt: 1, now: () => 0 });
  const request = { input: [{ type: 'text' as const, text: 'hi' }], questions: [['q', { type: 'boolean' as const, instructions: 'x' }]] as const };

  it('is unsupported and not retried, like llama.cpp 501', async () => {
    const fetch = fakeFetch({ status: 400, json: { error: 'System One requires a local decision model' } });
    const error = await caught(ollama().decide({ ...request, questions: [...request.questions] }, ctx(fetch)));
    expect([error.code, error.retryable, error.status]).toEqual(['unsupported', false, 400]);
    expect(error.message).toContain('requires a local decision model');
  });

  it('other 400s stay invalid_request', async () => {
    const fetch = fakeFetch({ status: 400, json: { error: 'invalid question type' } });
    const error = await caught(ollama().decide({ ...request, questions: [...request.questions] }, ctx(fetch)));
    expect(error.code).toBe('invalid_request');
  });
});

describe('the circuit counts by code, not by the retryable flag', () => {
  it('a 400 marked retryable does not count; a 503 marked not retryable does', () => {
    expect(countsAgainstCircuit(new DE({ code: 'invalid_request', message: 'x', retryable: true }))).toBe(false);
    expect(countsAgainstCircuit(new DE({ code: 'overloaded', message: 'x', retryable: false }))).toBe(true);
  });

  it("OpenAI x-should-retry: true on a 400 is retried but leaves the circuit closed", async () => {
    const fetch = fakeFetch({
      status: 400,
      json: { error: { message: 'bad', type: 'invalid_request_error' } },
      headers: { 'x-should-retry': 'true' },
    });
    const client = createDecisionClient({
      providers: { oa: { type: 'openai', apiKey: 'k' }, backup: createMockProvider() },
      route: ['oa', 'backup'],
      retry: { maxRetries: 1, initialDelayMs: 0, maxDelayMs: 0 },
      circuitBreaker: { failureThreshold: 1 },
      fetch,
      clock: new ManualClock(),
    });
    const result = await client.decide({ input: 'x', questions });
    expect(result.provider).toBe('backup');
    expect(fetch.calls).toHaveLength(2);
    expect(client.status().targets.find((t) => t.provider === 'oa')!.circuit.state).toBe('closed');
  });
});

describe('route name typos get a suggestion', () => {
  it('useRoute and a per-call route name', async () => {
    const client = createDecisionClient({ providers: { a: createMockProvider() }, routes: { careful: ['a'], cheap: ['a'] } });
    expect(() => client.useRoute('carefull')).toThrow('unknown route "carefull" (did you mean "careful"?)');
    expect(() => client.useRoute('zzz')).toThrow('unknown route "zzz" (known routes: careful, cheap)');
    const error = await caught(client.decide({ input: 'x', questions }, { route: 'carefull' }));
    expect(error.message).toBe('unknown route or provider "carefull" (did you mean "careful"?) (routes: careful, cheap; providers: a)');
  });
});
