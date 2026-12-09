/**
 * Unknown option keys are configuration errors. TypeScript flags them in
 * object literals, but configs built at runtime (from JSON, env, spreads)
 * and plain JavaScript callers get no such help: without this check a typo
 * such as `baseURL` or `timeOutMs` would silently fall back to a default.
 */
import { describe, expect, it } from 'vitest';
import {
  DecisionError,
  SYSTEM_ONE_PRESETS,
  createDecisionClient,
  createOpenAIProvider,
  createSystemOneProvider,
  q,
  type DecisionClientConfig,
  type SuccessEvent,
} from '../src/index.js';
import { createMockProvider } from '../src/testing.js';

const ask = { input: 'Is this spam?', questions: { spam: q.boolean('Spam?') } };

/** Builds a client from an untyped config, as a JavaScript caller would. */
const build = (config: Record<string, unknown>) => createDecisionClient(config as unknown as DecisionClientConfig);

function configError(fn: () => unknown): DecisionError {
  try {
    fn();
  } catch (error) {
    expect(error).toBeInstanceOf(DecisionError);
    expect((error as DecisionError).code).toBe('configuration');
    return error as DecisionError;
  }
  return expect.unreachable('expected a configuration error');
}

describe('client config', () => {
  it('rejects a misspelled top-level option and suggests the right one', () => {
    const error = configError(() => build({ providers: { a: createMockProvider() }, rout: ['a'] }));
    expect(error.message).toMatch(/^config: unknown option "rout" \(did you mean "route"\?\); known options: providers, route, /);
  });

  it('checks the policy objects inside the config', () => {
    const providers = { a: createMockProvider() };
    expect(configError(() => build({ providers, retry: { maxRetry: 1 } })).message).toMatch(
      /config\.retry: unknown option "maxRetry" \(did you mean "maxRetries"\?\)/,
    );
    expect(configError(() => build({ providers, circuitBreaker: { threshold: 2 } })).message).toMatch(/config\.circuitBreaker: unknown option "threshold"/);
    expect(configError(() => build({ providers, hedge: { afterMS: 100 } })).message).toMatch(/config\.hedge: unknown option "afterMS" \(did you mean "afterMs"\?\)/);
    expect(configError(() => build({ providers, escalate: { minConfidance: 0.8 } })).message).toMatch(/did you mean "minConfidence"/);
  });

  it('gives no suggestion when nothing is close, but lists the known options', () => {
    const error = configError(() => build({ providers: { a: createMockProvider() }, retry: { baseDelayMs: 10 } }));
    expect(error.message).toBe(
      'config.retry: unknown option "baseDelayMs"; known options: maxRetries, initialDelayMs, maxDelayMs, multiplier, jitter, maxRetryAfterMs',
    );
  });

  it('ignores unknown keys whose value is undefined, like every undefined option', () => {
    expect(() => build({ providers: { a: createMockProvider() }, retyr: undefined, retry: { maxRetry: undefined } })).not.toThrow();
  });

  it('accepts a function as the escalation policy (no keys to check)', () => {
    expect(() => build({ providers: { a: createMockProvider() }, escalate: () => false })).not.toThrow();
  });
});

describe('provider configs', () => {
  it('catches the classic casing slips of other SDKs', () => {
    expect(configError(() => build({ providers: { o: { type: 'openai', baseURL: 'http://x', apiKey: 'k' } } })).message).toMatch(
      /provider "o" \(openai\): unknown option "baseURL" \(did you mean "baseUrl"\?\)/,
    );
    expect(configError(() => build({ providers: { j: { type: 'jev', apikey: 'k' } } })).message).toMatch(/did you mean "apiKey"/);
  });

  it('knows which options belong to which protocol', () => {
    // `compat` is an OpenAI option; a System One preset does not take it.
    expect(configError(() => build({ providers: { l: { type: 'ollama', compat: 'vllm' } } })).message).toMatch(/provider "l" \(ollama\): unknown option "compat"/);
    expect(() => build({ providers: { o: { type: 'openai', apiKey: 'k', compat: 'vllm', defaultModel: 'm' } } })).not.toThrow();
    expect(() => build({ providers: { l: { type: 'ollama', longContext: true, defaultModel: 'm' } } })).not.toThrow();
  });

  it('checks nested limits and vertex options', () => {
    expect(configError(() => build({ providers: { l: { type: 'ollama', defaultModel: 'm', limits: { maxQuestion: 4 } } } })).message).toMatch(
      /provider "l" \(ollama\): limits: unknown option "maxQuestion" \(did you mean "maxQuestions"\?\)/,
    );
    const vertex = { projectId: 'p', accessToken: 't' };
    expect(configError(() => build({ providers: { g: { type: 'gemini', vertex } } })).message).toMatch(
      /provider "g": vertex: unknown option "projectId" \(did you mean "project"\?\)/,
    );
  });

  it('an unknown provider type is still reported as such', () => {
    expect(configError(() => build({ providers: { x: { type: 'olama', baseURL: 'http://x' } } })).message).toMatch(/unknown type "olama"/);
  });

  it('updateProvider checks the merged config too', () => {
    const client = build({ providers: { j: { type: 'jev', apiKey: 'k' } } });
    expect(() => client.updateProvider('j', { apikey: 'new' } as never)).toThrow(/did you mean "apiKey"/);
  });
});

describe('route targets', () => {
  it('rejects unknown target options and validates per-target retry', () => {
    const providers = { a: createMockProvider() };
    expect(configError(() => build({ providers, route: [{ provider: 'a', attemptTimeout: 50 }] })).message).toMatch(
      /target "a": unknown option "attemptTimeout" \(did you mean "attemptTimeoutMs"\?\)/,
    );
    expect(configError(() => build({ providers, route: [{ provider: 'a', retry: { maxRetires: 2 } }] })).message).toMatch(
      /target "a\/mock-model": retry: unknown option "maxRetires" \(did you mean "maxRetries"\?\)/,
    );
    expect(configError(() => build({ providers, route: [{ provider: 'a', retry: { maxRetries: -1 } }] })).message).toMatch(
      /retry\.maxRetries must be a non-negative integer/,
    );
  });
});

describe('runtime calls', () => {
  it('decide() rejects a misspelled per-call option before any provider is called', async () => {
    const a = createMockProvider();
    const client = build({ providers: { a } });
    const error = await client.decide(ask, { timeOutMs: 100 } as never).then(
      () => expect.unreachable('should reject'),
      (e: unknown) => e as DecisionError,
    );
    expect(error).toMatchObject({ code: 'configuration' });
    expect(error.message).toMatch(/decide\(\) options: unknown option "timeOutMs" \(did you mean "timeoutMs"\?\)/);
    expect(a.calls).toHaveLength(0);
    await expect(client.decide(ask, { hedge: { afterMs: 1, maxParalel: 2 } } as never)).rejects.toThrow(/decide\(\) options\.hedge: .*"maxParallel"/);
  });

  it('configure() rejects a misspelled key and changes nothing', () => {
    const client = build({ providers: { a: createMockProvider() }, timeoutMs: 5_000 });
    expect(() => client.configure({ timeoutMs: 1_000, hedges: { afterMs: 10 } } as never)).toThrow(/configure\(\): unknown option "hedges" \(did you mean "hedge"\?\)/);
    expect(client.status().settings).toMatchObject({ timeoutMs: 5_000, hedge: undefined });
    expect(() => client.configure({ circuitBreaker: { cooldown: 1 } } as never)).toThrow(/configure\(\)\.circuitBreaker: unknown option "cooldown" \(did you mean "cooldownMs"\?\)/);
  });

  it('a misspelled hook name throws instead of never firing', () => {
    const client = build({ providers: { a: createMockProvider() } });
    expect(() => client.on({ onsuccess: () => {} } as never)).toThrow(/hooks: unknown option "onsuccess" \(did you mean "onSuccess"\?\)/);
    expect(configError(() => build({ providers: { a: createMockProvider() }, hooks: [{ onFallBack: () => {} }] })).message).toMatch(/did you mean "onFallback"/);
  });

  it('a hooks object may carry fields and helpers of its own', () => {
    class MetricsHooks {
      readonly counts = new Map<string, number>();
      readonly label = 'metrics';
      onSuccess = () => this.counts.set('ok', (this.counts.get('ok') ?? 0) + 1);
    }
    const client = build({ providers: { a: createMockProvider() } });
    expect(() => client.on(new MetricsHooks())).not.toThrow();
  });
});

describe('what must keep working (regressions found in review)', () => {
  it('targets as events and status() describe them can be passed back as targets', async () => {
    const providers = { a: createMockProvider({ failures: ['server'] }), b: createMockProvider() };
    const client = build({ providers, route: ['a', 'b'], retry: { maxRetries: 0 } });
    let promoted: unknown;
    // Hook errors are swallowed, so a rejected target here would fail silently.
    client.on({ onSuccess: (e: SuccessEvent) => (promoted = client.setPrimary(e.target)) });
    await client.decide(ask);
    expect(promoted).toBe(client);
    expect(client.status().route).toEqual(['b/mock-model', 'a/mock-model']);
    client.setRoute(client.status().targets.filter((t) => t.enabled));
    expect(client.status().route).toEqual(['b/mock-model', 'a/mock-model']);
  });

  it('a spread preset, and an explicit preset on the bare protocol, are accepted', () => {
    expect(() => build({ providers: { l: { type: 'systemone', ...SYSTEM_ONE_PRESETS.ollama, defaultModel: 'm' } } })).not.toThrow();
    expect(() => build({ providers: { l: { type: 'systemone', preset: 'ollama', defaultModel: 'm' } } })).not.toThrow();
  });

  it('hook objects may have helpers named on-something; only hook-like names are checked', () => {
    const client = build({ providers: { a: createMockProvider() } });
    expect(() => client.on({ onSuccess() {}, online: () => true, once: () => {} } as never)).not.toThrow();
    expect(() => client.on({ onSucess() {} } as never)).toThrow(/did you mean "onSuccess"/);
  });

  it('hooks written as class methods are checked too', () => {
    class Metrics {
      private count = 0;
      onSucess() {
        this.count++;
      }
      helper() {
        return this.count;
      }
    }
    const client = build({ providers: { a: createMockProvider() } });
    expect(() => client.on(new Metrics() as never)).toThrow(/hooks: unknown option "onSucess" \(did you mean "onSuccess"\?\)/);
  });
});

describe('more places a typo was silently lost', () => {
  it('the provider factories check their options as well', () => {
    expect(() => createOpenAIProvider('o', { baseURL: 'http://x' } as never)).toThrow(/provider "o" \(openai\): unknown option "baseURL" \(did you mean "baseUrl"\?\)/);
    expect(() => createSystemOneProvider('s', { preset: 'ollama', baseURL: 'http://x' } as never)).toThrow(/provider "s" \(ollama\): unknown option "baseURL"/);
  });

  it('call options put on the request are pointed to the second argument', async () => {
    const a = createMockProvider();
    const client = build({ providers: { a } });
    await expect(client.decide({ ...ask, timeoutMs: 1 } as never)).rejects.toThrow(
      /decide\(\) request: unknown option "timeoutMs" \(call options go in the second argument: decide\(request, \{ \.\.\. \}\)\)/,
    );
    await expect(client.decide({ ...ask, question: {} } as never)).rejects.toThrow(/did you mean "questions"/);
    expect(a.calls).toHaveLength(0);
  });

  it('"fallbacks" in the config points to the route instead of fallbackOn', () => {
    const error = configError(() => build({ providers: { a: createMockProvider(), b: createMockProvider() }, route: ['a'], fallbacks: ['b'] }));
    expect(error.message).toMatch(/unknown option "fallbacks" \(fallbacks follow the primary in `route`/);
    expect(error.message).not.toMatch(/did you mean/);
  });
});
