// Compile-time contracts of the public types. `npm run typecheck` covers this
// file, so each @ts-expect-error fails the check once the line stops erroring:
// the negative cases are as load-bearing as the positive ones.
import { describe, expect, expectTypeOf, it } from 'vitest';
import {
  createDecisionClient,
  q,
  type AnswerFor,
  type BooleanAnswer,
  type ChoiceAnswer,
  type DecisionClient,
  type MultiAnswer,
  type QuestionSet,
  type RefusalAnswer,
  type ScoreAnswer,
} from '../src/index.js';
import { createMockProvider, respondWith } from '../src/testing.js';

const questions = {
  spam: q.boolean('Is it spam?'),
  topic: q.choice('Topic?', ['billing', 'bug', { value: 'other', description: 'anything else' }]),
  tags: q.multi('Tags?', ['refund', 'angry']),
  urgency: q.score('Urgency?', ['low', { label: 'high', description: 'act now' }]),
};

function client() {
  return createDecisionClient({
    providers: { mock: createMockProvider({ respond: respondWith(questions, {}) }) },
    route: 'mock/m',
  });
}

describe('answer inference', () => {
  it('q.* keeps literal option values and level labels, whether given as strings or specs', () => {
    type A = AnswerFor<typeof questions.topic>;
    expectTypeOf<A>().toEqualTypeOf<ChoiceAnswer<'billing' | 'bug' | 'other'>>();
    expectTypeOf<AnswerFor<typeof questions.tags>>().toEqualTypeOf<MultiAnswer<'refund' | 'angry'>>();
    expectTypeOf<AnswerFor<typeof questions.urgency>>().toEqualTypeOf<ScoreAnswer<'low' | 'high'>>();
    expectTypeOf<AnswerFor<typeof questions.spam>>().toEqualTypeOf<BooleanAnswer>();
  });

  it('decide() types every answer by id, and probabilities by option', async () => {
    const r = await client()
      .decide({ input: 'x', questions })
      .catch(() => null);
    if (!r) return;
    expectTypeOf(r.answers.topic.choice).toEqualTypeOf<'billing' | 'bug' | 'other'>();
    expectTypeOf(r.answers.topic.probabilities).toEqualTypeOf<Record<'billing' | 'bug' | 'other', number>>();
    expectTypeOf(r.answers.tags.selected).toEqualTypeOf<('refund' | 'angry')[]>();
    expectTypeOf(r.answers.urgency.label).toEqualTypeOf<'low' | 'high'>();
    expectTypeOf(r.answers.spam.value).toEqualTypeOf<boolean>();
    expectTypeOf(r.refusals).toEqualTypeOf<('spam' | 'topic' | 'tags' | 'urgency')[]>();
    // @ts-expect-error: not a question of this request
    void r.answers.missing;
  });

  it('inline object literals infer as well as q.* does', async () => {
    const r = await client()
      .decide({
        input: 'x',
        questions: { pick: { type: 'choice', instructions: 'Pick', options: ['a', 'b'] } },
      })
      .catch(() => null);
    if (!r) return;
    expectTypeOf(r.answers.pick.choice).toEqualTypeOf<'a' | 'b'>();
  });

  it('questions kept in a variable: satisfies keeps the literals, a QuestionSet annotation widens them (as the README says)', async () => {
    const kept = { topic: q.choice('Topic?', ['a', 'b']) } satisfies QuestionSet;
    const widened: QuestionSet = { topic: q.choice('Topic?', ['a', 'b']) };
    const c = client();
    const r1 = await c.decide({ input: 'x', questions: kept }).catch(() => null);
    const r2 = await c.decide({ input: 'x', questions: widened }).catch(() => null);
    if (r1) expectTypeOf(r1.answers.topic.choice).toEqualTypeOf<'a' | 'b'>();
    if (r2) expectTypeOf(r2.answers['topic']!).toEqualTypeOf<BooleanAnswer | ChoiceAnswer | ScoreAnswer | MultiAnswer>();
  });

  it('ask() returns the one answer, never a refusal', async () => {
    const c = client();
    const a = await c.ask('x', questions.urgency).catch(() => null);
    if (!a) return;
    expectTypeOf(a).toEqualTypeOf<ScoreAnswer<'low' | 'high'>>();
    // Type-only: never called.
    // @ts-expect-error: ask() has no allowRefusals option
    const _bad = () => c.ask('x', questions.spam, { allowRefusals: true });
  });
});

describe('refusals in the types', () => {
  it('a client without allowRefusals has no refusal in its answers', async () => {
    const r = await client()
      .decide({ input: 'x', questions })
      .catch(() => null);
    if (!r) return;
    expectTypeOf(r.answers.spam).toEqualTypeOf<BooleanAnswer>();
  });

  it('allowRefusals per call or on the client adds RefusalAnswer, and narrowing on type removes it', async () => {
    const perCall = await client()
      .decide({ input: 'x', questions }, { allowRefusals: true })
      .catch(() => null);
    if (!perCall) return;
    expectTypeOf(perCall.answers.spam).toEqualTypeOf<BooleanAnswer | RefusalAnswer>();
    const a = perCall.answers.topic;
    if (a.type !== 'refusal') expectTypeOf(a.choice).toEqualTypeOf<'billing' | 'bug' | 'other'>();

    const refusing = createDecisionClient({
      providers: { mock: createMockProvider() },
      route: 'mock/m',
      allowRefusals: true,
    });
    expectTypeOf(refusing).toEqualTypeOf<DecisionClient<true>>();
    const r = await refusing.decide({ input: 'x', questions }).catch(() => null);
    if (!r) return;
    expectTypeOf(r.answers.spam).toEqualTypeOf<BooleanAnswer | RefusalAnswer>();
    // An explicit false on the call turns them off again.
    const off = await refusing.decide({ input: 'x', questions }, { allowRefusals: false }).catch(() => null);
    if (off) expectTypeOf(off.answers.spam).toEqualTypeOf<BooleanAnswer>();
  });

  it('allowRefusals only known at run time gives the wider type', async () => {
    const flag = Math.random() > 2;
    const r = await client()
      .decide({ input: 'x', questions }, { allowRefusals: flag })
      .catch(() => null);
    if (r) expectTypeOf(r.answers.spam).toEqualTypeOf<BooleanAnswer | RefusalAnswer>();
  });
});

describe('respondWith', () => {
  it('accepts per-option probabilities keyed by the literal option values', () => {
    respondWith(questions, { spam: 0.9, topic: { bug: 0.7, billing: 0.3 }, tags: { refund: 0.8 }, urgency: [0.2, 0.8] });
    // Each mistake is a compile error and, from plain JavaScript, a throw.
    // @ts-expect-error: 'feature' is not an option of topic
    expect(() => respondWith(questions, { topic: { feature: 1 } })).toThrow(/has no option "feature"/);
    // @ts-expect-error: not a question id
    expect(() => respondWith(questions, { nope: 1 })).toThrow(/nope/);
    // @ts-expect-error: a boolean answer is a probability, not a value
    expect(() => respondWith(questions, { spam: true })).toThrow(/spam/);
  });
});

describe('question builders reject malformed specs at compile time', () => {
  it('flags the wrong shapes', () => {
    // Type-only: never called (each would also throw at run time).
    const _bad = [
      // @ts-expect-error: a choice needs a list of options
      () => q.choice('Pick', 'a'),
      // @ts-expect-error: levels are strings or { label }
      () => q.score('How much?', [1, 2, 3]),
      () =>
        client().decide({
          input: 'x',
          // @ts-expect-error: unknown question type
          questions: { a: { type: 'rating', instructions: 'Rate' } },
        }),
    ];
  });
});
