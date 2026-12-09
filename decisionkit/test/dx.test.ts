/**
 * Developer-experience contracts: mistakes fail early and point at the fix,
 * results and hooks carry enough context for production use, and the testing
 * helpers catch typos instead of silently answering with defaults.
 */
import { describe, expect, expectTypeOf, it } from 'vitest';
import { AllTargetsFailedError, DecisionError, createDecisionClient, q, type DecisionHooks } from '../src/index.js';
import { answer, createMockProvider, respondWith } from '../src/testing.js';
import { ManualClock } from './helpers/clock.js';

const questions = {
  damaged: q.boolean('Is the item damaged?'),
  team: q.choice('Which team?', ['billing', 'shipping', 'tech']),
  urgency: q.score('How urgent?', ['can wait', 'this week', 'today']),
  topics: q.multi('Topics?', ['refund', 'delivery', 'invoice']),
};
const request = { input: 'The parcel arrived crushed; I want a refund today.', questions };

describe('respondWith: typed mock answers', () => {
  it('maps answers keyed like the questions, including multi options by value', async () => {
    const provider = createMockProvider({
      respond: respondWith(questions, {
        damaged: 0.1,
        team: { shipping: 0.7, billing: 0.3 },
        urgency: [0.1, 0.1, 0.8],
        topics: { refund: 0.9, invoice: 0.6 },
      }),
    });
    const { answers } = await createDecisionClient({ providers: { provider } }).decide(request);

    expect(answers.damaged).toMatchObject({ probability: 0.1, value: false });
    expect(answers.team).toMatchObject({ choice: 'shipping', probabilities: { billing: 0.3, shipping: 0.7, tech: 0 } });
    expect(answers.urgency).toMatchObject({ level: 2, label: 'today' });
    expect(answers.topics).toEqual({ type: 'multi', selected: ['refund', 'invoice'], probabilities: { refund: 0.9, delivery: 0, invoice: 0.6 } });
  });

  it('rejects unknown question ids, unknown options and wrong level counts up front', () => {
    expect(() => respondWith(questions, { dmaged: 0.1 } as never)).toThrow(/unknown question id "dmaged"/);
    expect(() => respondWith(questions, { team: { shiping: 0.9 } as never })).toThrow(/"team" has no option "shiping"/);
    expect(() => respondWith(questions, { topics: { refnd: 0.9 } as never })).toThrow(/no option "refnd"/);
    expect(() => respondWith(questions, { urgency: [0.5, 0.5] })).toThrow(/3 levels, got 2/);
  });

  it('is checked by the compiler', () => {
    // @ts-expect-error misspelled question id
    expect(() => respondWith(questions, { dmaged: 0.1 })).toThrow();
    // @ts-expect-error misspelled option
    expect(() => respondWith(questions, { team: { shiping: 0.9 } })).toThrow();
    // @ts-expect-error a boolean takes a probability
    expect(() => respondWith(questions, { damaged: { yes: 1 } })).not.toThrow(/never/);
  });

  it('accepts raw answers, e.g. a refusal of a multi question', async () => {
    const provider = createMockProvider({ respond: respondWith(questions, { topics: answer.refusal('policy') }) });
    const result = await createDecisionClient({ providers: { provider }, allowRefusals: true }).decide(request);
    expect(result.answers.topics).toEqual({ type: 'refusal', reason: 'policy' });
  });
});

describe('answer typing', () => {
  it('types score labels as the level literals', async () => {
    const provider = createMockProvider();
    const { answers } = await createDecisionClient({ providers: { provider } }).decide(request);
    expectTypeOf(answers.urgency.label).toEqualTypeOf<'can wait' | 'this week' | 'today'>();
    const described = q.score('?', [{ label: 'low', description: 'fine' }, 'high']);
    const r = await createDecisionClient({ providers: { provider } }).decide({ input: 'x', questions: { s: described } });
    expectTypeOf(r.answers.s.label).toEqualTypeOf<'low' | 'high'>();
  });
});

describe('call context on results and hooks', () => {
  it('passes the caller requestId and metadata to every event and returns it on the result', async () => {
    const primary = createMockProvider({ failures: ['authentication'] });
    const backup = createMockProvider();
    const seen: Array<[string, unknown, unknown]> = [];
    const record = (name: string) => (e: { requestId: string; metadata?: unknown }) => seen.push([name, e.requestId, e.metadata]);
    const hooks: DecisionHooks = {
      onAttempt: record('attempt'),
      onAttemptFailed: record('failed'),
      onFallback: record('fallback'),
      onSuccess: record('success'),
    };
    const client = createDecisionClient({ providers: { primary, backup }, route: ['primary', 'backup'], hooks });

    const result = await client.decide(request, { requestId: 'ticket-42', metadata: { tenant: 'acme' } });

    expect(result).toMatchObject({ requestId: 'ticket-42', targetIndex: 1, escalated: false, hedged: false });
    expect(seen.map((s) => s[0])).toEqual(['attempt', 'failed', 'fallback', 'attempt', 'success']);
    expect(new Set(seen.map((s) => JSON.stringify(s.slice(1))))).toEqual(new Set([JSON.stringify(['ticket-42', { tenant: 'acme' }])]));
  });

  it('generates distinct request ids and flags escalation and hedging on the result', async () => {
    const clock = new ManualClock();
    const unsure = createMockProvider({ respond: () => ({ damaged: answer.boolean(0.55) }) });
    const sure = createMockProvider({ respond: () => ({ damaged: answer.boolean(0.99) }) });
    const client = createDecisionClient({
      providers: { unsure, sure },
      route: ['unsure', 'sure'],
      clock,
      escalate: { minConfidence: 0.9 },
    });
    const one = { input: 'x', questions: { damaged: q.boolean('?') } };

    const a = await client.decide(one);
    const b = await client.decide(one, { escalate: false });

    expect(a).toMatchObject({ target: 'sure/mock-model', targetIndex: 1, escalated: true, hedged: false });
    expect(b).toMatchObject({ target: 'unsure/mock-model', targetIndex: 0, escalated: false });
    expect(a.requestId).not.toBe(b.requestId);
  });

  it('reports hook exceptions to onHookError without affecting the call', async () => {
    const errors: string[] = [];
    const client = createDecisionClient({
      providers: { p: createMockProvider() },
      hooks: {
        onSuccess: () => {
          throw new Error('metrics backend down');
        },
      },
      onHookError: (error, hook) => {
        errors.push(`${hook}: ${(error as Error).message}`);
        throw new Error('and the handler fails too');
      },
    });
    expect((await client.decide(request)).provider).toBe('p');
    expect(errors).toEqual(['onSuccess: metrics backend down']);
  });
});

describe('status() shows the effective settings', () => {
  it('reflects configure() and summarizes functions', () => {
    const client = createDecisionClient({ providers: { p: createMockProvider() }, escalate: () => false });
    client.configure({ attemptTimeoutMs: 1234, hedge: { afterMs: 300 }, retry: { maxRetries: 1 } });
    const { settings } = client.status();
    expect(settings).toMatchObject({
      attemptTimeoutMs: 1234,
      timeoutMs: 60_000,
      hedge: { afterMs: 300 },
      escalate: 'custom',
      fallbackOn: 'default',
      allowRefusals: false,
      retry: { maxRetries: 1, initialDelayMs: 250 },
    });
    settings.retry.maxRetries = 99; // a copy
    expect(client.status().settings.retry.maxRetries).toBe(1);
  });
});

describe('mistakes fail early, with a pointer to the fix', () => {
  const two = () => createDecisionClient({ providers: { gemini: createMockProvider(), jev: createMockProvider() }, route: ['gemini', 'jev'], routes: { cheap: ['jev'] } });

  it('disable/enable reject unknown providers (a typo is not a kill switch)', () => {
    const client = two();
    expect(() => client.disable('gemni')).toThrow(/unknown provider "gemni" \(known: gemini, jev\)/);
    expect(() => client.enable('gemni')).toThrow(/unknown provider "gemni"/);
    client.disable(' jev/mock-model ');
    expect(client.status().disabled).toEqual(['jev/mock-model']);
    client.enable('jev/mock-model');
    expect(client.status().disabled).toEqual([]);
  });

  it('a target must be known too: in a route, the default model, or used by a call', async () => {
    const client = two();
    expect(() => client.disable('jev/mock-modle')).toThrow(
      /^unknown target "jev\/mock-modle" \(did you mean "jev\/mock-model"\?\); known targets of "jev": jev\/mock-model\. .*disable\("jev"\) covers every model/,
    );
    expect(() => client.disable('jev/other')).toThrow(/^unknown target "jev\/other"; known targets/);
    expect(() => client.resetCircuits('jev/other')).toThrow(/unknown target "jev\/other"/);
    expect(() => client.resetCircuits('jevv')).toThrow(/unknown provider "jevv"/);
    // A model used through a per-call route becomes known.
    await client.decide(request, { route: 'jev/other' });
    client.disable('jev/other');
    expect(client.status().disabled).toEqual(['jev/other']);
    client.resetCircuits('jev/other').resetCircuits('jev').resetCircuits();
  });

  it('a mistyped route name is reported as such', async () => {
    const error = await two().decide(request, { route: 'chep' }).catch((e: unknown) => e);
    expect(error).toMatchObject({ code: 'configuration' });
    expect((error as Error).message).toBe('unknown route or provider "chep" (did you mean "cheap"?) (routes: cheap; providers: gemini, jev)');
  });

  it('configure() refuses settings it cannot change, even from untyped code', () => {
    const client = two();
    expect(() => client.configure({ allowRefusals: true } as never)).toThrow(/fixed at construction/);
    expect(() => client.configure({ route: ['jev'] } as never)).toThrow(/use the dedicated method/);
  });

  it('rejects an unknown jitter mode', () => {
    expect(() => createDecisionClient({ providers: { p: createMockProvider() }, retry: { jitter: 'Full' as never } })).toThrow(
      /retry.jitter must be 'full', 'equal' or 'none', got "Full"/,
    );
  });

  it('updateProvider with a different type replaces the config instead of merging foreign options', () => {
    const client = createDecisionClient({ providers: { main: { type: 'openai', apiKey: 'k', organization: 'org' } }, route: ['main'] });
    client.updateProvider('main', { type: 'gemini', apiKey: 'g' });
    expect(client.getProvider('main')?.protocol).toBe('gemini');
    expect(client.status().route).toEqual(['main/gemini-decision-1']);
  });

  it('updateProvider that would leave a route without a model changes nothing', () => {
    const client = createDecisionClient({ providers: { local: { type: 'ollama', defaultModel: 'nimble' } }, route: ['local'] });
    expect(() => client.updateProvider('local', { type: 'llamacpp' })).toThrow(/target "local" has no model/);
    expect(client.status().route).toEqual(['local/nimble']);
  });

  it("an OpenAI-compatible vLLM endpoint needs a model (OpenAI's default would 404)", () => {
    const vllm = { type: 'openai', compat: 'vllm', baseUrl: 'http://localhost:8000/v1' } as const;
    expect(() => createDecisionClient({ providers: { vllm }, route: ['vllm'] })).toThrow(/target "vllm" has no model/);
    expect(createDecisionClient({ providers: { vllm }, route: ['vllm/qwen3-decide'] }).status().route).toEqual(['vllm/qwen3-decide']);
  });
});

describe('AllTargetsFailedError points at the real failure', () => {
  it('lastError prefers a provider failure over a later skip; hasCode searches every attempt', async () => {
    const a = createMockProvider({ failures: ['content_blocked'] });
    const b = createMockProvider({ failures: ['server'] });
    const client = createDecisionClient({ providers: { a, b }, route: ['a', 'b'], retry: { maxRetries: 0 } });
    client.disable('b');
    const error = (await client.decide(request).catch((e: unknown) => e)) as import('../src/index.js').AllTargetsFailedError;

    expect(error.code).toBe('all_targets_failed');
    expect(error.attempts.map((x) => x.error?.code)).toEqual(['content_blocked', 'disabled']);
    expect(error.lastError?.code).toBe('content_blocked');
    expect(error.cause).toBe(error.lastError);
    expect(error.hasCode('content_blocked')).toBe(true);
    expect(error.hasCode('authentication')).toBe(false);
  });
});

describe('review regressions: runtime control', () => {
  it('a single provider without a default model fails at construction, not on the first key rotation', () => {
    expect(() => createDecisionClient({ providers: { local: { type: 'ollama' } } })).toThrow(
      /provider "local" has no default model.*"local\/<model>"/,
    );
    const client = createDecisionClient({ providers: { local: { type: 'ollama' } }, route: 'local/llama3' });
    expect(() => client.updateProvider('local', { apiKey: 'k2' })).not.toThrow();
    expect(() => client.setFallbacks([])).not.toThrow();
    expect(client.status().route).toEqual(['local/llama3']);
  });

  it('an empty defaultModel counts as none, at construction and in routes', () => {
    expect(() => createDecisionClient({ providers: { local: { type: 'ollama', defaultModel: '' } } })).toThrow(/has no default model/);
    expect(() =>
      createDecisionClient({ providers: { local: { type: 'ollama', defaultModel: '' }, b: createMockProvider() }, route: ['b', 'local'] }),
    ).toThrow(/target "local" has no model/);
  });

  it('disable() normalizes a target like routes do, so it really switches the target off', async () => {
    const p = createMockProvider({ name: 'p', defaultModel: 'm0' });
    const client = createDecisionClient({ providers: { p }, route: ['p/m1', 'p/m2'], retry: { maxRetries: 0 } });
    client.disable(' p / m1 ');
    expect(client.status().disabled).toEqual(['p/m1']);
    expect(client.status().targets.find((t) => t.label === 'p/m1')?.enabled).toBe(false);
    expect((await client.decide(request)).model).toBe('m2');
    client.enable('p/m1 ');
    expect((await client.decide(request)).model).toBe('m1');
    expect(() => client.disable('p /m1')).not.toThrow(); // same spelling a route accepts
    client.enable('p/m1');
    client.disable('p/'); // a bare provider
    expect(client.status().disabled).toEqual(['p']);
  });

  it('configure() refuses every construction-only key instead of ignoring it', () => {
    const client = createDecisionClient({ providers: { p: createMockProvider() } });
    for (const key of ['defaultRoute', 'random', 'onHookError']) {
      expect(() => client.configure({ [key]: () => 0 } as never), key).toThrow(new RegExp(`cannot change \`${key}\``));
    }
  });

  it('status() reports a fallbackOn function as custom and the built-in policy as default', () => {
    const client = createDecisionClient({ providers: { p: createMockProvider() }, fallbackOn: () => true });
    expect(client.status().settings.fallbackOn).toBe('custom');
    client.configure({ fallbackOn: ['timeout'] });
    expect(client.status().settings.fallbackOn).toEqual(['timeout']);
  });

  it('status() hands out a copy of the escalation question list', () => {
    const client = createDecisionClient({ providers: { p: createMockProvider() }, escalate: { minConfidence: 0.8, questions: ['spam'] } });
    const escalate = client.status().settings.escalate as unknown as { questions: string[] };
    escalate.questions.push('other');
    expect(client.status().settings.escalate).toEqual({ minConfidence: 0.8, questions: ['spam'] });
  });

  it('decide() with null options (from JS) behaves like no options', async () => {
    const client = createDecisionClient({ providers: { p: createMockProvider({ name: 'p' }) } });
    expect((await client.decide(request, null as never)).provider).toBe('p');
  });

  it('lastError points at the failing chunk, not at the sibling chunk it cancelled', async () => {
    const p = createMockProvider({
      name: 'p',
      limits: { maxQuestions: 1 },
      respond: (req, ctx) => {
        if (req.questions[0]![0] === 'a') throw new DecisionError({ code: 'authentication', message: 'bad key' });
        return new Promise((_, reject) => ctx.signal.addEventListener('abort', () => reject(ctx.signal.reason)));
      },
    });
    const client = createDecisionClient({ providers: { p }, retry: { maxRetries: 0 } });
    const error: AllTargetsFailedError = await client
      .decide({ input: 'x', questions: { a: q.boolean('A?'), b: q.boolean('B?') } })
      .then(
        () => expect.unreachable(),
        (e: unknown) => e as AllTargetsFailedError,
      );
    expect(error.attempts.map((a) => a.error?.code).sort()).toEqual(['aborted', 'authentication']);
    expect(error.lastError?.code).toBe('authentication');
    expect((error.cause as DecisionError).code).toBe('authentication');
  });
});

describe('an undefined option means its default', () => {
  it('timeoutMs: undefined (e.g. from an unset env var) keeps the 60 s deadline', () => {
    const fromEnv = process.env['DECISIONKIT_TEST_UNSET'];
    const client = createDecisionClient({ providers: { p: createMockProvider() }, timeoutMs: fromEnv ? Number(fromEnv) : undefined });
    expect(client.status().settings.timeoutMs).toBe(60_000);
  });
});

describe('types accept what dynamic code produces', () => {
  it('optional call and target fields take undefined (exactOptionalPropertyTypes), routes take string[]', async () => {
    const maybeSignal: AbortSignal | undefined = undefined;
    const maybeModel: string | undefined = undefined;
    const fromConfig: string[] = JSON.parse('["p", "p/m2"]') as string[];
    const client = createDecisionClient({ providers: { p: createMockProvider({ name: 'p' }) }, route: fromConfig });
    client.setPrimary({ provider: 'p', model: maybeModel, attemptTimeoutMs: undefined });
    const result = await client.decide(request, { signal: maybeSignal, timeoutMs: undefined, route: undefined, requestId: undefined });
    expectTypeOf(result.answers.damaged.probability).toEqualTypeOf<number>();
    expect(result.target).toBe('p/mock-model');
  });
});

describe('resetCircuits matches what disable() names', () => {
  it('a target is matched exactly, a provider covers its targets, and spelling is normalised', async () => {
    const failing = () => createMockProvider({ failures: Array(20).fill('server') });
    const client = createDecisionClient({
      providers: { or: failing() },
      route: ['or/vendor', 'or/vendor/model-x'],
      retry: { maxRetries: 0 },
      circuitBreaker: { failureThreshold: 1, cooldownMs: 60_000 },
    });
    await client.decide(request).catch(() => undefined);
    const states = () => Object.fromEntries(client.status().targets.map((t) => [t.label, t.circuit.state]));
    expect(states()).toEqual({ 'or/vendor': 'open', 'or/vendor/model-x': 'open' });
    client.resetCircuits(' or/vendor ');
    expect(states()).toEqual({ 'or/vendor': 'closed', 'or/vendor/model-x': 'open' });
    client.resetCircuits('or');
    expect(states()).toEqual({ 'or/vendor': 'closed', 'or/vendor/model-x': 'closed' });
  });
});

describe('per-call escalate.questions', () => {
  const setup = () => {
    const a = createMockProvider({ respond: () => ({ damaged: answer.boolean(0.55) }) });
    const b = createMockProvider();
    return { a, b, client: createDecisionClient({ providers: { a, b }, route: ['a', 'b'] }) };
  };
  const req = { input: 'x', questions: { damaged: q.boolean('Damaged?') } };

  it('rejects an id the request does not ask, with a hint, before any call', async () => {
    const { a, client } = setup();
    const err = await client.decide(req, { escalate: { minConfidence: 0.8, questions: ['damagd'] } }).catch((e: unknown) => e);
    expect(err).toBeInstanceOf(DecisionError);
    expect(err).toMatchObject({
      code: 'configuration',
      message: 'escalate.questions lists "damagd", which this request does not ask (did you mean "damaged"?); asked: damaged',
    });
    expect(a.calls).toHaveLength(0);
  });

  it('escalates on a listed id it asks; a client-wide list may name ids a request does not ask', async () => {
    const { b, client } = setup();
    const r = await client.decide(req, { escalate: { minConfidence: 0.8, questions: ['damaged'] } });
    expect(r).toMatchObject({ provider: 'b', escalated: true });
    expect(b.calls).toHaveLength(1);
    const wide = createDecisionClient({
      providers: { a: createMockProvider(), b: createMockProvider() },
      route: ['a', 'b'],
      escalate: { minConfidence: 0.8, questions: ['damaged', 'asked-elsewhere'] },
    });
    await expect(wide.decide(req)).resolves.toMatchObject({ provider: 'a' });
    // ask() has no ids of its own to list: a shared per-call policy is not checked there.
    await expect(wide.ask('x', q.boolean('Damaged?'), { escalate: { minConfidence: 0.5, questions: ['damaged'] } })).resolves.toBeDefined();
  });
});
