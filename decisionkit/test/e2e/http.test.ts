/**
 * End-to-end tests over real sockets: a local HTTP server emulates the
 * Gemini, OpenAI and System One (Jev / Ollama) wire formats, and the client
 * uses the platform's real fetch and timers. These cover what unit tests with
 * a fake fetch cannot: connection aborts, real timeouts, refused connections
 * and non-JSON proxy errors.
 */
import { createServer, type IncomingMessage, type Server, type ServerResponse } from 'node:http';
import type { AddressInfo } from 'node:net';
import { afterAll, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { AllTargetsFailedError, createDecisionClient, q, type DecisionClientConfig, type DecisionError } from '../../src/index.js';

type Handler = (req: IncomingMessage, body: any, res: ServerResponse) => void | Promise<void>;

let server: Server;
let base = '';
const handlers = new Map<string, Handler[]>();
const log: Array<{ path: string; headers: IncomingMessage['headers']; body: any }> = [];
let closedEarly = 0;

/** Queue handlers for a path; the last one repeats. */
function on(path: string, ...hs: Handler[]): void {
  handlers.set(path, hs);
}

function json(res: ServerResponse, status: number, body: unknown, headers: Record<string, string> = {}): void {
  res.writeHead(status, { 'content-type': 'application/json', ...headers });
  res.end(JSON.stringify(body));
}

beforeAll(async () => {
  server = createServer(async (req, res) => {
    const chunks: Buffer[] = [];
    for await (const chunk of req) chunks.push(chunk as Buffer);
    const raw = Buffer.concat(chunks).toString('utf8');
    const body = raw ? JSON.parse(raw) : undefined;
    const path = (req.url ?? '').split('?')[0]!;
    log.push({ path, headers: req.headers, body });
    res.on('close', () => {
      if (!res.writableEnded) closedEarly++;
    });
    const queue = handlers.get(path);
    const handler = queue && (queue.length > 1 ? queue.shift()! : queue[0]);
    if (!handler) return json(res, 404, { error: { message: `no handler for ${path}` } });
    await handler(req, body, res);
  });
  await new Promise<void>((resolve) => server.listen(0, '127.0.0.1', resolve));
  base = `http://127.0.0.1:${(server.address() as AddressInfo).port}`;
});

afterAll(async () => {
  server.closeAllConnections();
  await new Promise<void>((resolve) => server.close(() => resolve()));
});

beforeEach(() => {
  handlers.clear();
  log.length = 0;
  closedEarly = 0;
});

const questions = {
  damaged: q.boolean('Is the item damaged?', { trueDescription: 'physical damage is described' }),
  team: q.choice('Which team handles it?', ['billing', 'shipping', 'tech']),
  urgency: q.score('How urgent?', ['low', 'medium', 'high']),
};
const input = 'The parcel arrived crushed and the screen is cracked. I need a replacement before Friday.';

// Native success payloads for each protocol.
const geminiOk: Handler = (_req, body, res) =>
  json(res, 200, {
    answers: Object.fromEntries(
      Object.entries(body.questions as Record<string, { type: string }>).map(([id, question]) => [
        id,
        question.type === 'noul'
          ? { type: 'noul', noul: 0.93, confidence: 0.93 }
          : question.type === 'choice'
            ? { type: 'choice', choice: 'shipping', confidence: 0.8, probabilities: { billing: 0.05, shipping: 0.8, tech: 0.15 } }
            : { type: 'score', score: 1.6, confidence: 0.6, probabilities: { '0': 0.0, '1': 0.4, '2': 0.6 }, legend: { '0': 'low', '1': 'medium', '2': 'high' } },
      ]),
    ),
    usage: { total_input_tokens: 120, total_output_tokens: 0, total_tokens: 120 },
  });

const systemOneOk: Handler = (_req, body, res) =>
  json(
    res,
    200,
    {
      model: body.model === 'jev-latest' ? 'jev-1.14.0' : body.model,
      answers: Object.fromEntries(
        Object.entries(body.questions as Record<string, { type: string }>).map(([id, question]) => [
          id,
          question.type === 'noul'
            ? { type: 'noul', noul: 0.88 }
            : question.type === 'choice'
              ? { type: 'choice', choice: 'shipping', confidence: 0.7, probabilities: { billing: 0.1, shipping: 0.75, tech: 0.15 } }
              : { type: 'score', score: 1.9, confidence: 0.8, legend: { '0': 'low', '1': 'medium', '2': 'high' }, probabilities: { '0': 0.0, '1': 0.1, '2': 0.9 } },
        ]),
      ),
      usage: { input_tokens: 99, output_tokens: null },
    },
    { 'x-typesafe-request-id': 'req_abc' },
  );

function client(extra: Partial<DecisionClientConfig> = {}) {
  return createDecisionClient({
    providers: {
      gemini: { type: 'gemini', apiKey: 'g-key', baseUrl: base },
      openai: { type: 'openai', apiKey: 'o-key', baseUrl: `${base}/v1` },
      jev: { type: 'jev', apiKey: 'j-key', baseUrl: base },
      local: { type: 'ollama', baseUrl: base, defaultModel: 'nimble' },
    },
    route: ['gemini', 'jev', 'local'],
    retry: { initialDelayMs: 5, maxDelayMs: 20 },
    attemptTimeoutMs: 2000,
    ...extra,
  });
}

describe('e2e over HTTP', () => {
  it('normalizes the same decision identically from Gemini and System One wires', async () => {
    on('/v1beta/decisions', geminiOk);
    on('/v1/systemone', systemOneOk);
    const c = client();

    const fromGemini = await c.decide({ input, questions });
    const fromJev = await c.decide({ input, questions }, { route: 'jev' });

    expect(fromGemini.target).toBe('gemini/gemini-decision-1');
    expect(fromGemini.answers.damaged).toMatchObject({ type: 'boolean', probability: 0.93, value: true });
    expect(fromGemini.answers.team).toMatchObject({ choice: 'shipping', confidence: 0.8 });
    expect(fromGemini.answers.urgency).toMatchObject({ level: 2, label: 'high', score: 1.6 });
    expect(fromGemini.usage).toEqual({ inputTokens: 120, outputTokens: 0, totalTokens: 120 });

    expect(fromJev).toMatchObject({ provider: 'jev', model: 'jev-1.14.0', requestIds: ['req_abc'] });
    expect(fromJev.answers.team).toMatchObject({ choice: 'shipping', confidence: 0.75 });
    expect(fromJev.usage).toEqual({ inputTokens: 99 });

    const [g, j] = log;
    expect(g!.headers['x-goog-api-key']).toBe('g-key');
    expect(g!.body.questions.damaged).toEqual({
      type: 'noul',
      instructions: 'Is the item damaged?',
      criteria: { true_description: 'physical damage is described' },
    });
    expect(j!.headers.authorization).toBe('Bearer j-key');
    expect(j!.body).toEqual({
      model: 'jev-latest',
      state: input,
      questions: {
        damaged: { type: 'noul', instructions: 'Is the item damaged?', criteria: { true: 'physical damage is described' } },
        team: { type: 'choice', instructions: 'Which team handles it?', criteria: { billing: null, shipping: null, tech: null } },
        urgency: { type: 'score', instructions: 'How urgent?', criteria: ['low', 'medium', 'high'] },
      },
    });
  });

  it('retries a 503 with Retry-After, then succeeds on the same provider', async () => {
    on(
      '/v1beta/decisions',
      (_q, _b, res) => json(res, 503, { error: { code: 503, message: 'The model is overloaded.', status: 'UNAVAILABLE' } }, { 'retry-after': '0' }),
      geminiOk,
    );
    const result = await client().decide({ input, questions });
    expect(result.provider).toBe('gemini');
    expect(result.attempts.map((a) => a.error?.code ?? 'ok')).toEqual(['overloaded', 'ok']);
  });

  it('falls back when Gemini asks for a long quota back-off (RetryInfo)', async () => {
    on('/v1beta/decisions', (_q, _b, res) =>
      json(res, 429, {
        error: {
          code: 429,
          message: 'Resource has been exhausted (e.g. check quota).',
          status: 'RESOURCE_EXHAUSTED',
          details: [{ '@type': 'type.googleapis.com/google.rpc.RetryInfo', retryDelay: '45s' }],
        },
      }),
    );
    on('/v1/systemone', systemOneOk);
    const result = await client().decide({ input, questions });
    expect(result.provider).toBe('jev');
    expect(result.attempts[0]?.error).toMatchObject({ code: 'rate_limited', retryAfterMs: 45_000 });
  });

  it('times out a slow server, aborts the socket, and falls back', async () => {
    on('/v1beta/decisions', async (_q, _b, res) => {
      await new Promise((r) => setTimeout(r, 1500));
      if (!res.destroyed) geminiOk(_q, _b, res);
    });
    on('/v1/systemone', systemOneOk);
    const started = Date.now();
    const result = await client({ attemptTimeoutMs: 150, retry: { maxRetries: 0 } }).decide({ input, questions });
    expect(result.provider).toBe('jev');
    expect(result.attempts[0]?.error?.code).toBe('timeout');
    expect(Date.now() - started).toBeLessThan(1200);
    await expect.poll(() => closedEarly).toBe(1); // the client really hung up
  });

  it('hedges a slow primary: the backup answers, the primary connection is hung up', async () => {
    on('/v1beta/decisions', async (_q, _b, res) => {
      await new Promise((r) => setTimeout(r, 1500));
      if (!res.destroyed) geminiOk(_q, _b, res);
    });
    on('/v1/systemone', systemOneOk);
    const started = Date.now();
    const result = await client({ hedge: { afterMs: 100 } }).decide({ input, questions });
    expect(result.provider).toBe('jev');
    expect(Date.now() - started).toBeLessThan(1000);
    expect(result.attempts.map((a) => [a.target, a.error?.code])).toEqual([
      ['jev/jev-latest', undefined],
      ['gemini/gemini-decision-1', 'aborted'],
    ]);
    await expect.poll(() => closedEarly).toBe(1);
  });

  it("a custom fetch's own AbortSignal.timeout() counts as a timeout and falls back", async () => {
    on('/v1beta/decisions', async (_q, _b, res) => {
      await new Promise((r) => setTimeout(r, 1500));
      if (!res.destroyed) geminiOk(_q, _b, res);
    });
    on('/v1/systemone', systemOneOk);
    const fetchWithTimeout: typeof fetch = (url, init) =>
      fetch(url, { ...init, signal: AbortSignal.any([init!.signal!, AbortSignal.timeout(100)]) });
    const result = await client({ fetch: fetchWithTimeout, retry: { maxRetries: 0 } }).decide({ input, questions });
    expect(result.provider).toBe('jev');
    expect(result.attempts[0]?.error).toMatchObject({ code: 'timeout', retryable: true });
  });

  it('propagates a caller abort over a live connection without falling back', async () => {
    on('/v1beta/decisions', async () => {
      await new Promise((r) => setTimeout(r, 2000));
    });
    on('/v1/systemone', systemOneOk);
    const controller = new AbortController();
    setTimeout(() => controller.abort(), 50);
    const error = (await client().decide({ input, questions }, { signal: controller.signal }).catch((e: unknown) => e)) as DecisionError;
    expect(error.code).toBe('aborted');
    expect(log.map((l) => l.path)).toEqual(['/v1beta/decisions']);
  });

  it('treats an HTML 502 from a proxy as a retryable server error', async () => {
    on(
      '/v1beta/decisions',
      (_q, _b, res) => {
        res.writeHead(502, { 'content-type': 'text/html' });
        res.end('<html><body>Bad Gateway</body></html>');
      },
      geminiOk,
    );
    const result = await client().decide({ input, questions });
    expect(result.attempts[0]?.error).toMatchObject({ code: 'server', status: 502 });
    expect(result.attempts[0]?.error?.message).toContain('Bad Gateway');
    expect(result.provider).toBe('gemini');
  });

  it('survives a refused connection by falling back to the local model', async () => {
    on('/v1/systemone', systemOneOk);
    const c = createDecisionClient({
      providers: {
        dead: { type: 'openai', apiKey: 'k', baseUrl: 'http://127.0.0.1:1/v1' },
        local: { type: 'ollama', baseUrl: base, defaultModel: 'nimble' },
      },
      route: 'dead, local',
      retry: { maxRetries: 1, initialDelayMs: 1 },
    });
    const result = await c.decide({ input, questions });
    expect(result.target).toBe('local/nimble');
    expect(result.attempts.slice(0, 2).map((a) => a.error?.code)).toEqual(['network', 'network']);
    expect(log[0]?.headers.authorization).toBeUndefined(); // no key sent to the local server
  });

  it('splits 70 questions into Jev-sized requests and reassembles them in order', async () => {
    on('/v1/systemone', systemOneOk);
    const many = Object.fromEntries(Array.from({ length: 70 }, (_, i) => [`flag_${i}`, q.boolean(`Is statement ${i} true?`)]));
    const result = await client().decide({ input, questions: many }, { route: 'jev' });
    expect(log.map((l) => Object.keys(l.body.questions).length)).toEqual([32, 32, 6]);
    expect(Object.keys(result.answers)).toEqual(Object.keys(many));
    expect(result.requestIds).toEqual(['req_abc', 'req_abc', 'req_abc']);
    expect(result.usage.inputTokens).toBe(297);
  });

  it('surfaces every hop when all providers are down', async () => {
    on('/v1beta/decisions', (_q, _b, res) => json(res, 500, { error: { code: 500, message: 'internal', status: 'INTERNAL' } }));
    on('/v1/systemone', (_q, _b, res) => json(res, 401, { error: { message: 'invalid api key' } }));
    const error = await client({ retry: { maxRetries: 1, initialDelayMs: 1 } })
      .decide({ input, questions })
      .catch((e: unknown) => e);
    expect(error).toBeInstanceOf(AllTargetsFailedError);
    const attempts = (error as AllTargetsFailedError).attempts;
    expect(attempts.map((a) => `${a.provider}:${a.error?.code}`)).toEqual([
      'gemini:server',
      'gemini:server',
      'jev:authentication',
      'local:authentication',
    ]);
    // Secrets never leak into error messages.
    expect(JSON.stringify(attempts.map((a) => a.error?.message))).not.toMatch(/g-key|j-key/);
  });
});
