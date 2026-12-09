/**
 * Mistakes a JavaScript caller makes that TypeScript would have caught, each
 * found by a plain-JS integration trial. Every one used to be either silent
 * (a default quietly used instead) or a confusing error; now each fails
 * early with a message that names the fix.
 */
import { describe, expect, it } from 'vitest';
import { DecisionError, createDecisionClient, q, type DecisionClientConfig } from '../src/index.js';
import { createMockProvider } from '../src/testing.js';

const ask = { input: 'Is this spam?', questions: { spam: q.boolean('Spam?') } };
const build = (config: Record<string, unknown>) => createDecisionClient(config as unknown as DecisionClientConfig);
const providers = () => ({ a: createMockProvider() });

function thrown(fn: () => unknown): DecisionError {
  try {
    fn();
  } catch (error) {
    expect(error).toBeInstanceOf(DecisionError);
    return error as DecisionError;
  }
  return expect.unreachable('expected a DecisionError');
}

async function rejected(promise: Promise<unknown>): Promise<DecisionError> {
  const error = await promise.then(
    () => expect.unreachable('expected a rejection'),
    (e: unknown) => e,
  );
  expect(error).toBeInstanceOf(DecisionError);
  return error as DecisionError;
}

describe('policy values of the wrong kind', () => {
  it.each([
    [{ retry: false }, /config\.retry must be an object such as \{ maxRetries: 0 \}, got false/],
    [{ retry: 3 }, /config\.retry must be an object .*got 3/],
    [{ retry: null }, /config\.retry is null: leave it out \(or undefined\) for the default; Infinity, false or \[\] switch things off/],
    [{ timeoutMs: null }, /config\.timeoutMs is null: leave it out/],
    [{ circuitBreaker: false }, /config\.circuitBreaker must be an object \(to turn it off: \{ enabled: false \}\), got false/],
    [{ escalate: true }, /config\.escalate must be \{ minConfidence \}, a function or false, got true/],
    [{ escalate: 0.8 }, /config\.escalate must be .*got 0\.8/],
    [{ hedge: 800 }, /config\.hedge must be \{ afterMs \} or false, got 800/],
    [{ allowRefusals: 'false' }, /config\.allowRefusals must be true or false, got "false"/],
    [{ fallbackOn: 'timeout' }, /config\.fallbackOn must be a list of error codes \(e\.g\. \['timeout', 'server'\]\) or a function, got "timeout"/],
    [{ fallbackOn: ['timeout', 'rate_limit'] }, /config\.fallbackOn: unknown error code "rate_limit" \(did you mean "rate_limited"\?\)/],
    [{ escalate: { minConfidence: '0.8' } }, /escalate\.minConfidence must be a number within \[0, 1\], got "0\.8"/],
    [{ circuitBreaker: { failureThreshold: '5' } }, /circuitBreaker\.failureThreshold must be a number >= 1/],
    [{ circuitBreaker: { enabled: 'no' } }, /circuitBreaker\.enabled must be true or false, got "no"/],
    // A string would be spread into letters that never match: escalation silently off.
    [{ escalate: { minConfidence: 0.8, questions: 'damaged' } }, /config\.escalate\.questions must be a list of question ids, e\.g\. \['damaged'\], got "damaged"/],
    [{ escalate: { minConfidence: 0.8, questions: ['a', 1] } }, /config\.escalate\.questions must be a list of question ids/],
  ])('%j is a configuration error naming the fix', (extra, message) => {
    const error = thrown(() => build({ providers: providers(), ...extra }));
    expect(error.code).toBe('configuration');
    expect(error.message).toMatch(message);
  });

  it('the same checks apply to configure(), per-call options and per-target retry', async () => {
    const client = build({ providers: providers() });
    expect(() => client.configure({ escalate: true } as never)).toThrow(/configure\(\)\.escalate must be/);
    expect(() => client.configure({ fallbackOn: 'server' } as never)).toThrow(/configure\(\)\.fallbackOn must be a list/);
    await expect(client.decide(ask, { retry: false } as never)).rejects.toThrow(/decide\(\) options\.retry must be an object/);
    await expect(client.decide(ask, { allowRefusals: 'true' } as never)).rejects.toThrow(/decide\(\) options\.allowRefusals must be true or false/);
    expect(() => client.setRoute([{ provider: 'a', retry: 2 }] as never)).toThrow(/target "a\/mock-model"\.retry must be an object/);
    expect(() => client.configure({ escalate: { minConfidence: 0.5, questions: 'spam' } } as never)).toThrow(
      /configure\(\)\.escalate\.questions must be a list/,
    );
    await expect(client.decide(ask, { escalate: { minConfidence: 0.5, questions: 'spam' } } as never)).rejects.toThrow(
      /decide\(\) options\.escalate\.questions must be a list/,
    );
  });

  it('the documented "off" spellings and valid values still pass', () => {
    expect(() =>
      build({
        providers: providers(),
        escalate: false,
        hedge: false,
        circuitBreaker: { enabled: false },
        retry: { maxRetries: 0 },
        fallbackOn: ['timeout', 'server', 'rate_limited'],
        allowRefusals: false,
      }),
    ).not.toThrow();
    expect(() => build({ providers: providers(), fallbackOn: () => true, escalate: () => false })).not.toThrow();
  });
});

describe('call-shape mistakes', () => {
  it('providers given as an array explains the keyed object', () => {
    expect(thrown(() => build({ providers: [{ name: 'local', type: 'ollama' }] })).message).toMatch(
      /providers must be an object keyed by provider name, e\.g\. \{ local: \{ type: 'ollama' \} \}, not an array/,
    );
  });

  it('null per call is rejected like in the config', async () => {
    const client = build({ providers: providers() });
    await expect(client.decide(ask, { attemptTimeoutMs: null } as never)).rejects.toThrow(/decide\(\) options\.attemptTimeoutMs is null/);
  });

  it('a signal that is not an AbortSignal is a configuration error, not a TypeError', async () => {
    const a = createMockProvider();
    const client = build({ providers: { a } });
    for (const signal of [5000, new AbortController(), {}]) {
      const error = await rejected(client.decide(ask, { signal } as never));
      expect(error).toMatchObject({ code: 'configuration' });
      expect(error.message).toMatch(/options\.signal must be an AbortSignal \(e\.g\. controller\.signal\)/);
    }
    expect(a.calls).toHaveLength(0);
  });

  it('decide(input, questions) explains the request object', async () => {
    const client = build({ providers: providers() });
    const error = await rejected(client.decide('Is this spam?' as never, ask.questions as never));
    expect(error.code).toBe('invalid_request');
    expect(error.message).toMatch(/decide\(\) takes a request object: decide\(\{ input, questions \}, options\), got "Is this spam\?"; for one question use ask\(input, question\)/);
  });

  it('ask() given a set of questions says it takes one', async () => {
    const client = build({ providers: providers() });
    const error = await rejected(client.ask('x', { spam: q.boolean('Spam?'), angry: q.boolean('Angry?') } as never));
    expect(error.message).toMatch(/expected one question but got a set of questions \(spam, angry\); ask\(\) takes one question, decide\(\) takes a set/);
  });

  it('on() with an event name explains the hooks object', () => {
    const client = build({ providers: providers() });
    expect(() => client.on('success' as never)).toThrow(/on\(\) takes a hooks object, e\.g\. on\(\{ onSuccess\(event\)/);
  });
});

describe('question typos', () => {
  it.each([
    [q.boolean('D?', { trueDesc: 'yes it is' } as never), /questions\.d: unknown option "trueDesc"/],
    [{ ...q.multi('Topics?', ['a', 'b']), treshold: 0.2 }, /questions\.d: unknown option "treshold" \(did you mean "threshold"\?\)/],
    [q.choice('Team?', [{ value: 'a', desc: 'A team' }, 'b'] as never), /questions\.d: option #0: unknown option "desc" \(did you mean "description"\?\)/],
    [q.score('Urgency?', [{ lable: 'low' }, 'high'] as never), /questions\.d: level #0: unknown option "lable" \(did you mean "label"\?\)/],
  ])('%j is rejected before any request', async (question, message) => {
    const a = createMockProvider();
    const client = build({ providers: { a } });
    const error = await rejected(client.decide({ input: 'x', questions: { d: question } } as never));
    expect(error.code).toBe('invalid_request');
    expect(error.message).toMatch(message);
    expect(a.calls).toHaveLength(0);
  });
});

describe('provider options', () => {
  it('`model` points to defaultModel and route syntax', () => {
    expect(thrown(() => build({ providers: { l: { type: 'ollama', model: 'nimble' } } })).message).toMatch(
      /provider "l" \(ollama\): unknown option "model" \(the provider option is `defaultModel`; a route can also name one: 'provider\/model'\)/,
    );
  });

  // Each would otherwise half-work through coercion or fail at the first request.
  it.each([
    [{ type: 'jev', limits: { modalities: 'text' } }, /provider "p" \(jev\): limits\.modalities must be a list of 'text', 'json', 'image', 'audio', 'video', 'document', got "text"/],
    [{ type: 'jev', limits: { modalities: ['text', 'pdf'] } }, /limits\.modalities must be a list of/],
    [{ type: 'jev', limits: { maxQuestions: '5' } }, /limits\.maxQuestions must be a non-negative integer \(or Infinity\), got "5"/],
    [{ type: 'jev', limits: { maxChoiceOptions: 2.5 } }, /limits\.maxChoiceOptions must be a non-negative integer/],
    [{ type: 'jev', limits: { mediaUrls: 'yes' } }, /limits\.mediaUrls must be true or false, got "yes"/],
    [{ type: 'jev', limits: { imageMimeTypes: 'image/png' } }, /limits\.imageMimeTypes must be a list of MIME types/],
    [{ type: 'openai', headers: 'x-tenant: 7' }, /provider "p" \(openai\): headers must be an object of string values/],
    [{ type: 'gemini', headers: { 'x-tenant': 7 } }, /headers must be an object of string values/],
    [{ type: 'systemone', baseUrl: 'http://box', envKeys: 'MY_KEY' }, /envKeys must be a list of variable names, e\.g\. \['MY_KEY'\], got "MY_KEY"/],
    [{ type: 'jev', apiKey: 42 }, /apiKey must be a string or a function returning one, got 42/],
    [{ type: 'jev', defaultModel: 1.14 }, /defaultModel must be a string, got 1\.14/],
  ])('%j is a configuration error', (config, message) => {
    const error = thrown(() => build({ providers: { p: config }, route: ['p/m'] }));
    expect(error.code).toBe('configuration');
    expect(error.message).toMatch(message);
  });

  // Protocol options of the wrong kind: 'no' reads as true, 'VLLM' as the default mode.
  it.each([
    [{ type: 'openai', compat: 'VLLM' }, /provider "p" \(openai\): compat must be one of 'openai', 'vllm', got "VLLM"/],
    [{ type: 'openai', requireApiKey: 'false' }, /provider "p" \(openai\): requireApiKey must be true or false, got "false"/],
    [{ type: 'openai', path: 5 }, /provider "p" \(openai\): path must be a string, got 5/],
    [{ type: 'openai', organization: 5 }, /organization must be a string, got 5/],
    [{ type: 'jev', requireApiKey: 'no' }, /provider "p" \(jev\): requireApiKey must be true or false, got "no"/],
    [{ type: 'jev', imageMode: 'png' }, /imageMode must be one of 'assets', 'images-base64', 'images-data-url', 'none', got "png"/],
    [{ type: 'jev', longContext: 'yes' }, /longContext must be true or false/],
    [{ type: 'jev', requestIdHeaders: 'x-id' }, /requestIdHeaders must be a list of strings, got "x-id"/],
    [{ type: 'gemini', apiVersion: 1 }, /provider "p" \(gemini\): apiVersion must be a string, got 1/],
    [{ type: 'gemini', vertex: 'my-project' }, /vertex must be \{ project, location\?, accessToken \}, got "my-project"/],
    [{ type: 'gemini', vertex: { project: 5, accessToken: 't' } }, /vertex: project must be a string, got 5/],
    [{ type: 'gemini', vertex: { project: 'p' } }, /vertex\.accessToken is required/],
    [{ type: 'gemini', vertex: { project: '', accessToken: 't' } }, /vertex\.project is required/],
    [{ type: 'ollama', preset: 'jev' }, /type 'ollama' is itself a preset, so preset 'jev' would be ignored; use \{ type: 'jev' \}/],
  ])('%j is a configuration error', (config, message) => {
    const error = thrown(() => build({ providers: { p: { apiKey: 'k', ...config } }, route: ['p/m'] }));
    expect(error.code).toBe('configuration');
    expect(error.message).toMatch(message);
  });

  it('the valid spellings of those options pass', () => {
    for (const config of [
      { type: 'openai', compat: 'vllm', requireApiKey: false, path: '/v1/decisions' },
      { type: 'jev', imageMode: 'none', longContext: true, requestIdHeaders: ['x-id'] },
      { type: 'ollama', preset: 'ollama' },
      { type: 'gemini', vertex: { project: 'p', location: 'us', accessToken: async () => 't' } },
    ]) {
      expect(() => build({ providers: { p: { apiKey: 'k', ...config } }, route: ['p/m'] })).not.toThrow();
    }
  });

  it('accepts Infinity as a limit and leaves out headers whose value is undefined', async () => {
    let seen: Headers | undefined;
    const client = createDecisionClient({
      providers: { p: { type: 'jev', apiKey: 'k', limits: { maxQuestions: Infinity }, headers: { 'x-tenant': undefined, authorization: undefined } } },
      fetch: async (_url, init) => {
        seen = new Headers(init?.headers);
        return new Response(JSON.stringify({ answers: { spam: { type: 'noul', noul: 0.9 } } }), { headers: { 'content-type': 'application/json' } });
      },
    });
    await client.decide(ask);
    expect(seen?.has('x-tenant')).toBe(false);
    // An undefined Authorization does not replace the configured key.
    expect(seen?.get('authorization')).toBe('Bearer k');
  });
});

describe('hooks', () => {
  it('an async hook that rejects goes to onHookError and never becomes an unhandled rejection', async () => {
    const seen: [unknown, string][] = [];
    const unhandled: unknown[] = [];
    const onUnhandled = (reason: unknown) => unhandled.push(reason);
    process.on('unhandledRejection', onUnhandled);
    try {
      const client = build({
        providers: providers(),
        hooks: { onSuccess: async () => Promise.reject(new Error('metrics DB down')) },
        onHookError: (error: unknown, hook: string) => seen.push([error, hook]),
      });
      const result = await client.decide(ask);
      expect(result.provider).toBe('a');
      await new Promise((resolve) => setTimeout(resolve, 10));
      expect(seen).toEqual([[new Error('metrics DB down'), 'onSuccess']]);
      expect(unhandled).toEqual([]);
    } finally {
      process.off('unhandledRejection', onUnhandled);
    }
  });
});

describe('null for an option that has a meaning', () => {
  // apiKey: null used to be sent as "Bearer null"; envKeys: null switched the env lookup on.
  it.each([
    [{ type: 'jev', apiKey: null }, 'apiKey'],
    [{ type: 'ollama', envKeys: null }, 'envKeys'],
    [{ type: 'openai', apiKey: 'k', baseUrl: null }, 'baseUrl'],
  ])('provider %j is a configuration error naming the key', (provider, key) => {
    const error = thrown(() => build({ providers: { p: provider } }));
    expect(error.code).toBe('configuration');
    expect(error.message).toContain(`option "${key}" is null; leave it out (or undefined) for the default`);
  });

  it('a route target with model: null is rejected', () => {
    const error = thrown(() => build({ providers: providers(), route: [{ provider: 'a', model: null }] }));
    expect(error.message).toMatch(/target "a": option "model" is null/);
  });

  it('a misspelled key set to null gets the typo hint, not the null message', () => {
    expect(thrown(() => build({ providers: providers(), timeOutMs: null })).message).toMatch(
      /config: unknown option "timeOutMs" \(did you mean "timeoutMs"\?\)/,
    );
  });
});

describe('route targets check retry like the config does', () => {
  it.each([false, 0, 'fast'])('retry: %j on a target is rejected', (retry) => {
    expect(thrown(() => build({ providers: providers(), route: [{ provider: 'a', retry }] })).message).toMatch(
      /target "a\/mock-model"\.retry must be an object/,
    );
  });
});

describe('ask() options are reported as ask() options', () => {
  it('a typo names ask() and does not offer allowRefusals', async () => {
    const client = build({ providers: providers() });
    const error = await rejected(client.ask('x', q.boolean('?'), { timeOutMs: 5 } as never));
    expect(error.message).toMatch(/^ask\(\) options: unknown option "timeOutMs" \(did you mean "timeoutMs"\?\)/);
    expect(error.message).not.toContain('allowRefusals');
  });

  it('allowRefusals explains that ask() never returns refusals', async () => {
    const client = build({ providers: providers() });
    const error = await rejected(client.ask('x', q.boolean('?'), { allowRefusals: true } as never));
    expect(error.message).toContain('ask() never returns a refusal; use decide() to receive refusals');
  });
});

describe('config hooks', () => {
  it('a non-object in the hooks list names config.hooks, not on()', () => {
    const error = thrown(() => build({ providers: providers(), hooks: [{}, undefined] }));
    expect(error.message).toMatch(/^config\.hooks must be a hooks object or a list of them.*got undefined in the list/);
  });

  it('framework lifecycle methods on a class instance pass; a near miss of a hook name is still caught', () => {
    class Service {
      onModuleInit(): void {}
      onApplicationShutdown(): void {}
      onSuccess(): void {}
    }
    expect(() => build({ providers: providers(), hooks: new Service() })).not.toThrow();
    class Typo {
      onSucess(): void {}
    }
    expect(thrown(() => build({ providers: providers(), hooks: new Typo() })).message).toMatch(
      /hooks: unknown option "onSucess" \(did you mean "onSuccess"\?\)/,
    );
    // An own onX function on a plain object is still checked strictly.
    expect(thrown(() => build({ providers: providers(), hooks: { onDone() {} } })).message).toMatch(/unknown option "onDone"/);
  });

  it('an async onHookError that rejects never becomes an unhandled rejection', async () => {
    const unhandled: unknown[] = [];
    const onUnhandled = (reason: unknown) => unhandled.push(reason);
    process.on('unhandledRejection', onUnhandled);
    let reported = 0;
    try {
      const client = build({
        providers: providers(),
        hooks: { onSuccess: () => { throw new Error('hook down'); } },
        onHookError: async () => {
          reported++;
          throw new Error('error sink down too');
        },
      });
      await client.decide(ask);
      await new Promise((resolve) => setTimeout(resolve, 10));
      expect(reported).toBe(1);
      expect(unhandled).toEqual([]);
    } finally {
      process.off('unhandledRejection', onUnhandled);
    }
  });
});

describe('question types are looked up safely', () => {
  it.each(['constructor', 'toString', '__proto__'])('type %j is an unknown question type', async (type) => {
    const client = build({ providers: providers() });
    const error = await rejected(client.decide({ input: 'x', questions: { a: { type, instructions: '?' } as never } }));
    expect(error.code).toBe('invalid_request');
    expect(error.message).toMatch(/unknown question type/);
  });
});

describe('mock provider limits', () => {
  it('each mock owns a mutable copy of its limits', () => {
    const a = createMockProvider();
    const b = createMockProvider();
    expect(Object.isFrozen(a.limits("m"))).toBe(false);
    expect(a.limits("m")).not.toBe(b.limits("m"));
  });
});

describe('numbers read from env vars', () => {
  it.each([
    [{ retry: { maxRetries: Number('') + NaN } }, 'retry.maxRetries must be a non-negative integer, got NaN'],
    [{ retry: { maxRetries: '2' } }, 'retry.maxRetries must be a non-negative integer, got "2"'],
    [{ timeoutMs: Number('abc') }, 'timeoutMs must be a positive number (Infinity for no limit), got NaN'],
    [{ hedge: { afterMs: '50' } }, 'hedge.afterMs must be a non-negative finite number, got "50"'],
  ])('%j names the value it got', (config, message) => {
    expect(thrown(() => build({ providers: providers(), ...config })).message).toBe(message);
  });
});

describe('route targets of the wrong kind', () => {
  it('a target attemptTimeoutMs given as a string is rejected, not silently switched off', () => {
    expect(thrown(() => build({ providers: providers(), route: [{ provider: 'a', attemptTimeoutMs: '50' }] })).message).toBe(
      'target "a/mock-model": attemptTimeoutMs must be a positive number (Infinity for no limit), got "50"',
    );
  });

  it('a target model that is not a string is a configuration error, at construction and per call', async () => {
    expect(thrown(() => build({ providers: providers(), route: [{ provider: 'a', model: 5 }] }))).toMatchObject({
      code: 'configuration',
      message: 'target "a": model must be a string, got 5',
    });
    const client = build({ providers: providers() });
    const error = await rejected(client.decide(ask, { route: [{ provider: 'a', model: 5 }] } as never));
    expect(error).toMatchObject({ code: 'configuration', message: 'target "a": model must be a string, got 5' });
  });

  it('a target object with a cycle is reported, not a crash in the error message', () => {
    const spec: Record<string, unknown> = { provider: 7 };
    spec['self'] = spec;
    expect(thrown(() => build({ providers: providers(), route: [spec] })).message).toBe('invalid target an object');
  });
});

describe('option objects themselves', () => {
  it('decide()/ask() options that are not objects are rejected; null means no options', async () => {
    const client = build({ providers: providers() });
    expect((await rejected(client.decide(ask, 'fast' as never))).message).toBe('decide() options must be an object, got "fast"');
    expect((await rejected(client.ask('x', q.boolean('?'), 5 as never))).message).toBe('ask() options must be an object, got 5');
    await expect(client.decide(ask, null as never)).resolves.toMatchObject({ provider: 'a' });
  });

  it('configure() needs an object; undefined fields, even of settings it cannot change, mean unchanged', () => {
    const client = build({ providers: providers() });
    expect(thrown(() => client.configure(null as never)).message).toBe('configure() takes an object of settings, got null');
    expect(() => client.configure({ route: undefined, allowRefusals: undefined, timeoutMs: undefined } as never)).not.toThrow();
    expect(() => client.configure({ route: ['a'] } as never)).toThrow(/use the dedicated method/);
  });

  it('createMockProvider(null) is a configuration error', () => {
    expect(thrown(() => createMockProvider(null as never)).message).toBe('createMockProvider() takes an options object, got null');
  });
});

describe('updateProvider merges like configure()', () => {
  it('an undefined field keeps its value (apiKey: undefined does not drop the key)', async () => {
    const seen: (string | null)[] = [];
    const client = build({
      providers: { j: { type: 'jev', apiKey: 'k1' } },
      retry: { maxRetries: 0 },
      fetch: async (_url: string, init: RequestInit) => {
        seen.push(new Headers(init.headers).get('authorization'));
        return new Response(JSON.stringify({ model: 'm', answers: { spam: { type: 'noul', noul: 0.9 } } }), { headers: { 'content-type': 'application/json' } });
      },
    });
    client.updateProvider('j', { apiKey: undefined, defaultModel: 'jev-2' });
    const result = await client.decide(ask);
    expect(result.target).toBe('j/jev-2');
    expect(seen).toEqual(['Bearer k1']);
  });
});

describe('question, input and call fields of the wrong kind', () => {
  const client = () => build({ providers: providers() });
  const boolean = { type: 'boolean', instructions: 'Spam?' };

  it.each([
    [{ a: { ...boolean, trueDescription: 5 } }, /questions\.a: trueDescription: description must be a string, got 5/],
    [{ a: { type: 'choice', instructions: 'x', options: [{ value: 'a', description: 3 }, 'b'] } }, /option "a": description must be a string, got 3/],
    [{ a: { type: 'score', instructions: 'x', levels: ['lo', { label: 'hi', description: true }] } }, /level "hi": description must be a string, got true/],
    // Answers can name a level by label, and results report it: duplicates would be ambiguous.
    [{ a: { type: 'score', instructions: 'x', levels: ['lo', 'lo'] } }, /questions\.a: duplicate level "lo"/],
  ])('%j is an invalid_request', async (questions, message) => {
    const error = await rejected(client().decide({ input: 'x', questions } as never));
    expect(error.code).toBe('invalid_request');
    expect(error.message).toMatch(message);
  });

  it('media data must be a string or bytes; an ArrayBuffer gets a hint', async () => {
    const decide = (part: Record<string, unknown>) => client().decide({ input: [{ type: 'image', ...part }], questions: { a: boolean } } as never);
    expect((await rejected(decide({ data: new ArrayBuffer(4) }))).message).toMatch(
      /input\[0\]: image data must be a base64 string, a data: URL or a Uint8Array \(wrap an ArrayBuffer: new Uint8Array\(buffer\)\), got an object/,
    );
    expect((await rejected(decide({ data: 5 }))).message).toMatch(/image data must be a base64 string, a data: URL or a Uint8Array, got 5/);
    expect((await rejected(decide({ data: 'iVBORw0KGgo=', mimeType: 5 }))).message).toMatch(/mimeType must be a string such as "image\/png", got 5/);
    await expect(decide({ data: new Uint8Array([0x89, 0x50, 0x4e, 0x47]) })).resolves.toBeDefined();
  });

  it('requestId and metadata are checked like the other call options', async () => {
    const call = (options: Record<string, unknown>) => client().decide(ask, options as never);
    expect((await rejected(call({ requestId: 5 }))).message).toMatch(/decide\(\) options\.requestId must be a non-empty string, got 5/);
    expect((await rejected(call({ requestId: '' }))).message).toMatch(/requestId must be a non-empty string/);
    expect((await rejected(call({ metadata: 'tenant-7' }))).message).toMatch(/decide\(\) options\.metadata must be an object such as \{ tenant: 'acme' \}, got "tenant-7"/);
    await expect(call({ requestId: 'r1', metadata: { tenant: 'acme' } })).resolves.toMatchObject({ requestId: 'r1' });
  });
});

describe('runtime control names of the wrong kind', () => {
  it('addProvider and defineRoute reject a name that is not a non-empty string', () => {
    const client = build({ providers: providers() });
    expect(thrown(() => client.addProvider(5 as never, { type: 'jev' })).message).toBe(
      'invalid provider name 5 (must be a non-empty string, without "/" or surrounding spaces)',
    );
    // A numeric route name would be stored where useRoute('5') never finds it.
    expect(thrown(() => client.defineRoute(5 as never, ['a'])).message).toBe(
      'invalid route name 5 (must be a non-empty string without surrounding spaces)',
    );
    expect(thrown(() => client.defineRoute(' ', ['a'])).message).toMatch(/^invalid route name " "/);
    // decide({ route }) trims, so a name with spaces around it could never be reached that way.
    expect(thrown(() => client.defineRoute(' spare ', ['a'])).message).toMatch(/^invalid route name " spare "/);
    expect(thrown(() => build({ providers: providers(), routes: { ' spare ': ['a'] }, defaultRoute: ' spare ' })).message).toMatch(
      /^invalid route name " spare "/,
    );
    expect(() => client.defineRoute('night', ['a']).useRoute('night')).not.toThrow();
  });
});

describe('incomplete custom providers', () => {
  const build = (provider: Record<string, unknown>) => () =>
    createDecisionClient({
      providers: { x: provider as never },
      route: [{ provider: 'x', model: 'm' }],
    });

  it('a provider object with decide but no limits names the missing method, not "unknown type"', () => {
    const run = build({ decide: async () => ({}) });
    expect(run).toThrow(DecisionError);
    expect(run).toThrow(/"x" looks like a custom provider but limits\(\) \(got undefined\) is not a function/);
    expect(run).not.toThrow(/unknown type/);
  });

  it('names both methods when decide is not a function and limits is missing', () => {
    expect(build({ decide: 'nope', limits: undefined })).toThrow(
      /decide\(\) \(got "nope"\) and limits\(\) \(got undefined\) are not functions; a DecisionProvider needs decide\(request, context\) and limits\(model\)/,
    );
  });

  it('limits given as an object is reported as not a function', () => {
    expect(build({ decide: async () => ({}), limits: { maxQuestions: 5 } })).toThrow(/limits\(\) \(got an object\) is not a function/);
  });

  it('a declarative config without a type still gets the list of types, also with its limits option', () => {
    expect(build({ apiKey: 'k' })).toThrow(/unknown type undefined/);
    expect(build({ apiKey: 'k', limits: { maxQuestions: 5 } })).toThrow(/unknown type undefined/);
    expect(build({ apiKey: 'k', limits: { maxQuestions: 5 } })).not.toThrow(/custom provider/);
  });
});
