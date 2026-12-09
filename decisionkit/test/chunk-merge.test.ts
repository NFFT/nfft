// Found in review of the answer pipeline: a chunk's answer to a question it
// was not asked overrode the chunk that asked it; usage totals summed only the
// chunks that reported them; onSuccess.attempt ignored an earlier chunk's
// retries; and an input of only blank text parts reached the provider.
import { describe, expect, it } from 'vitest';
import { createDecisionClient, q, type SuccessEvent } from '../src/index.js';
import { ManualClock, answer, createMockProvider } from '../src/testing.js';

const two = { a: q.boolean('A?'), b: q.boolean('B?') };

describe('merging chunk responses', () => {
  it('each chunk contributes only the answers it asked for', async () => {
    const p = createMockProvider({
      limits: { maxQuestions: 1 },
      respond: (req) => ({
        answers: req.questions[0]![0] === 'a' ? { a: answer.boolean(0.9) } : { b: answer.boolean(0.2), a: answer.boolean(0.1) },
        raw: null,
      }),
    });
    const client = createDecisionClient({ providers: { p }, clock: new ManualClock(), maxConcurrentChunks: 1 });
    const r = await client.decide({ input: 'x', questions: two });
    expect([r.answers.a.probability, r.answers.b.probability]).toEqual([0.9, 0.2]);
  });

  it.each([
    ['every chunk reports all three', [{ inputTokens: 10, outputTokens: 2, totalTokens: 13 }, { inputTokens: 5, outputTokens: 1, totalTokens: 6 }], { inputTokens: 15, outputTokens: 3, totalTokens: 19 }],
    ['one chunk has no total: its input + output counts', [{ inputTokens: 10, outputTokens: 2, totalTokens: 12 }, { inputTokens: 10, outputTokens: 2 }], { inputTokens: 20, outputTokens: 4, totalTokens: 24 }],
    ['one chunk reports nothing: no partial sums', [{ inputTokens: 10, outputTokens: 2, totalTokens: 12 }, undefined], {}],
    ['only totals everywhere', [{ totalTokens: 7 }, { totalTokens: 8 }], { totalTokens: 15 }],
  ] as const)('usage: %s', async (_name, usages, expected) => {
    const p = createMockProvider({
      limits: { maxQuestions: 1 },
      respond: (req) => {
        const id = req.questions[0]![0];
        const usage = usages[id === 'a' ? 0 : 1];
        return { answers: { [id]: answer.boolean(0.9) }, raw: null, ...(usage && { usage }) };
      },
    });
    const client = createDecisionClient({ providers: { p }, clock: new ManualClock() });
    const r = await client.decide({ input: 'x', questions: two });
    expect(r.usage).toEqual(expected);
  });

  it('chunks answered by different models keep the first and say so in warnings', async () => {
    const p = createMockProvider({
      limits: { maxQuestions: 1 },
      respond: (req) => {
        const id = req.questions[0]![0];
        return { answers: { [id]: answer.boolean(0.9) }, raw: null, model: id === 'a' ? 'v1' : 'v2' };
      },
    });
    const client = createDecisionClient({ providers: { p }, clock: new ManualClock(), maxConcurrentChunks: 1 });
    const r = await client.decide({ input: 'x', questions: two });
    expect(r.model).toBe('v1');
    expect(r.warnings).toContain('chunks were answered by different models: v1, v2');
  });

  it('onSuccess.attempt counts the retries of an earlier chunk', async () => {
    let first = true;
    const p = createMockProvider({
      limits: { maxQuestions: 1 },
      respond: (req) => {
        if (req.questions[0]![0] === 'a' && first) {
          first = false;
          return { answers: {}, raw: null }; // missing answers: retried
        }
        return {};
      },
    });
    const seen: SuccessEvent[] = [];
    const client = createDecisionClient({
      providers: { p },
      clock: new ManualClock(),
      maxConcurrentChunks: 1,
      hooks: { onSuccess: (e) => void seen.push(e) },
    });
    await client.decide({ input: 'x', questions: two });
    expect(p.calls).toHaveLength(3);
    expect(seen.map((e) => e.attempt)).toEqual([2]);
  });
});

describe('blank input', () => {
  it('only blank text parts are rejected like an empty string, before any call', async () => {
    const p = createMockProvider();
    const client = createDecisionClient({ providers: { p }, clock: new ManualClock() });
    for (const input of ['  ', [{ type: 'text' as const, text: '  ' }], [{ type: 'text' as const, text: '' }, { type: 'text' as const, text: '\n' }]]) {
      await expect(client.decide({ input, questions: two })).rejects.toMatchObject({ code: 'invalid_request' });
    }
    expect(p.calls).toHaveLength(0);
  });

  it('a blank text part next to real content is fine', async () => {
    const client = createDecisionClient({ providers: { p: createMockProvider() }, clock: new ManualClock() });
    await expect(
      client.decide({ input: [{ type: 'text', text: ' ' }, { type: 'json', data: { order: 1 } }], questions: two }),
    ).resolves.toBeDefined();
  });
});
