// Found in review: an attempt failed in finalization was recorded but never
// reported to onAttemptFailed, and an async predicate (JavaScript only) was a
// truthy promise, so it always fell back or escalated, and its rejection went
// unhandled.
import { describe, expect, it } from 'vitest';
import { createDecisionClient, q, type AttemptFailedEvent, type DecisionClientConfig } from '../src/index.js';
import { answer, createMockProvider } from '../src/testing.js';

const request = { input: 'x', questions: { spam: q.boolean('Spam?') } };

describe('every recorded failed attempt is reported to onAttemptFailed', () => {
  it.each([
    ['a refusal (allowRefusals: false)', () => ({ spam: answer.refusal('policy') }), 'content_blocked'],
    ['an answer of the wrong type', () => ({ spam: answer.choice({ yes: 1 }) }), 'invalid_response'],
  ])('%s', async (_name, respond, code) => {
    const failed: AttemptFailedEvent[] = [];
    const a = createMockProvider({ respond });
    const b = createMockProvider();
    const client = createDecisionClient({ providers: { a, b }, route: ['a', 'b'], hooks: { onAttemptFailed: (e) => failed.push(e) } });
    const result = await client.decide(request);
    expect(result.provider).toBe('b');
    const recorded = result.attempts.filter((x) => x.error && !x.skipped);
    expect(recorded.map((x) => [x.target, x.attempt, x.error!.code])).toEqual([['a/mock-model', 1, code]]);
    expect(failed.map((e) => [e.target.label, e.attempt, e.targetIndex, e.error.code, e.retryInMs])).toEqual([
      ['a/mock-model', 1, 0, code, undefined],
    ]);
    // The event carries the same error object as the record.
    expect(failed[0]!.error).toBe(recorded[0]!.error);
  });
});

describe('predicates that return a promise (JavaScript callers)', () => {
  // Hides the async-ness from the configuration check, as a transpiled
  // async function or a plain function returning a promise would.
  const returnsPromise = (outcome: 'resolve true' | 'reject') => () =>
    outcome === 'reject' ? Promise.reject(new Error('predicate failed')) : Promise.resolve(true);

  it.each([
    ['fallbackOn', 'reject'],
    ['fallbackOn', 'resolve true'],
    ['escalate', 'reject'],
    ['escalate', 'resolve true'],
  ] as const)('a %s predicate whose promise would %s counts as false and leaves no unhandled rejection', async (key, outcome) => {
    const rejections: unknown[] = [];
    const onRejection = (reason: unknown) => rejections.push(reason);
    process.on('unhandledRejection', onRejection);
    try {
      const a = createMockProvider(key === 'fallbackOn' ? { failures: ['invalid_request'] } : {});
      const b = createMockProvider();
      const client = createDecisionClient({ providers: { a, b }, route: ['a', 'b'], [key]: returnsPromise(outcome) as never });
      const outcomeOfCall = await client.decide(request).then(
        (r) => r.provider,
        (e: { code: string }) => e.code,
      );
      await new Promise((resolve) => setTimeout(resolve, 10));
      expect(outcomeOfCall).toBe(key === 'fallbackOn' ? 'invalid_request' : 'a');
      expect(b.calls).toHaveLength(0);
      expect(rejections).toEqual([]);
    } finally {
      process.off('unhandledRejection', onRejection);
    }
  });

  it('an async function is refused when configured, in the config, configure() and per call', async () => {
    const providers = { a: createMockProvider() };
    const asyncFn = async () => true;
    const message = /must be a synchronous function: the client does not await it/;
    for (const key of ['fallbackOn', 'escalate'] as const) {
      expect(() => createDecisionClient({ providers, route: 'a', [key]: asyncFn } as DecisionClientConfig)).toThrow(message);
    }
    const client = createDecisionClient({ providers, route: 'a' });
    expect(() => client.configure({ fallbackOn: asyncFn as never })).toThrow(/fallbackOn must be a synchronous function/);
    await expect(client.decide(request, { escalate: asyncFn as never })).rejects.toThrow(/escalate must be a synchronous function/);
  });

  it('a plain function returning a truthy non-boolean still counts as true', async () => {
    const a = createMockProvider({ failures: ['invalid_request'] });
    const b = createMockProvider();
    const client = createDecisionClient({ providers: { a, b }, route: ['a', 'b'], fallbackOn: (() => 1) as never });
    expect((await client.decide(request)).provider).toBe('b');
  });
});
