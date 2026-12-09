/**
 * Request preparation: validation of caller input and questions, the
 * normalized (wire-level) form adapters receive, the multi-label expansion,
 * per-target capability checks and question chunking.
 */
import { describe, expect, it } from 'vitest';
import { DecisionError, multiOptionInstructions, q, type DecisionInput, type InputPart, type MediaPart, type QuestionSet } from '../src/index.js';
import type { ProviderLimits } from '../src/providers/types.js';
import { checkLimits, chunkQuestions, prepareRequest } from '../src/questions.js';
import { MOCK_LIMITS } from '../src/testing.js';

/** Runs `fn` and returns the DecisionError it throws (any other outcome fails the test). */
function thrown(fn: () => unknown): DecisionError {
  try {
    fn();
  } catch (error) {
    if (error instanceof DecisionError) return error;
    throw new Error(`expected a DecisionError, got ${String(error)}`);
  }
  throw new Error('expected a DecisionError, but nothing was thrown');
}

/** Asserts that preparing the request fails as invalid_request with the given message. */
function rejects(input: DecisionInput, questions: QuestionSet, message: string | RegExp): void {
  const error = thrown(() => prepareRequest(input, questions));
  expect(error.code).toBe('invalid_request');
  expect(error.retryable).toBe(false);
  if (typeof message === 'string') expect(error.message).toBe(message);
  else expect(error.message).toMatch(message);
}

const yes = { ok: q.boolean('Is it ok?') };
const loose = <T>(value: unknown): T => value as T;

describe('input validation', () => {
  it('wraps a string input into a single text part', () => {
    expect(prepareRequest('hello', yes).request.input).toEqual([{ type: 'text', text: 'hello' }]);
  });

  it('rejects empty or whitespace-only string input', () => {
    rejects('', yes, 'input must not be empty');
    rejects('  \n\t', yes, 'input must not be empty');
  });

  it('rejects an empty part list and anything that is neither a string nor an array', () => {
    const message = 'input must be a non-empty string or array of parts';
    rejects([], yes, message);
    rejects(loose({ type: 'text', text: 'not wrapped in an array' }), yes, message);
    rejects(loose(42), yes, message);
  });

  it('accepts every part type in its valid form and reports the modalities used', () => {
    const parts: InputPart[] = [
      { type: 'text', text: '' },
      { type: 'json', data: { orderId: 'A-77' } },
      { type: 'image', data: new Uint8Array([1, 2, 3]), mimeType: 'image/png' },
      { type: 'audio', url: 'https://example.com/a.mp3' },
      { type: 'video', data: 'AAAA', mimeType: 'video/mp4' },
      { type: 'document', url: 'https://example.com/a.pdf' },
    ];
    const prepared = prepareRequest(parts, yes);
    expect(prepared.request.input).toEqual(parts);
    expect([...prepared.modalities].sort()).toEqual(['audio', 'document', 'image', 'json', 'text', 'video']);
  });

  it('accepts falsy JSON data; only a missing `data` is an error', () => {
    expect(prepareRequest([{ type: 'json', data: null }], yes).request.input).toEqual([{ type: 'json', data: null }]);
    rejects(loose([{ type: 'text', text: 'x' }, { type: 'json' }]), yes, 'input[1]: json part needs `data`');
  });

  it('requires a string text in text parts', () => {
    rejects(loose([{ type: 'text', text: 5 }]), yes, 'input[0]: text part needs a string `text`');
  });

  it('requires exactly one of data or url for media; empty strings count as absent', () => {
    // Empty strings are ignored, so these each carry exactly one source.
    expect(() => prepareRequest([{ type: 'image', data: '', url: 'https://example.com/x.png' }], yes)).not.toThrow();
    expect(() => prepareRequest([{ type: 'image', data: 'AAAA', url: '', mimeType: 'image/png' }], yes)).not.toThrow();

    const message = 'input[0]: image part needs exactly one of `data` or `url`';
    rejects([{ type: 'image' }], yes, message);
    rejects([{ type: 'image', data: '', url: '' }], yes, message);
    rejects([{ type: 'image', data: 'AAAA', url: 'https://example.com/x.png' }], yes, message);
    rejects([{ type: 'text', text: 'x' }, { type: 'audio' }], yes, 'input[1]: audio part needs exactly one of `data` or `url`');
  });

  it('rejects unknown and missing parts, naming the index and the type', () => {
    rejects(loose([{ type: 'text', text: 'x' }, { type: 'pdf' }]), yes, 'input[1]: unknown part type "pdf"');
    rejects(loose([null]), yes, 'input[0]: unknown part type undefined');
    rejects(loose(['plain string part']), yes, 'input[0]: unknown part type undefined');
  });
});

describe('question set validation', () => {
  it('rejects a question set that is not a plain object', () => {
    const message = 'questions must be an object keyed by question id';
    rejects('x', loose(null), message);
    rejects('x', loose([q.boolean('a?')]), message);
    rejects('x', loose('ok'), message);
  });

  it('rejects an empty question set', () => {
    rejects('x', {}, 'at least one question is required');
  });

  it('rejects blank and reserved question ids', () => {
    rejects('x', { '': q.boolean('a?') }, 'question ids must be non-empty');
    rejects('x', { '  ': q.boolean('a?') }, 'question ids must be non-empty');
    const proto = JSON.parse('{"__proto__": {"type": "boolean", "instructions": "a?"}}') as QuestionSet;
    rejects('x', proto, '"__proto__" is reserved and cannot be a question id');
  });

  it('rejects entries that are not question objects, naming the question', () => {
    const message = 'questions.spam: expected a question object (use the q.* builders)';
    rejects('x', loose({ spam: 'Is it spam?' }), message);
    rejects('x', loose({ spam: null }), message);
    rejects('x', loose({ spam: [] }), message);
  });

  it('requires non-blank instructions', () => {
    rejects('x', { spam: q.boolean('   ') }, 'questions.spam: instructions must be a non-empty string');
    rejects('x', loose({ spam: { type: 'boolean' } }), 'questions.spam: instructions must be a non-empty string');
  });

  it('rejects unknown question types', () => {
    rejects('x', loose({ spam: { type: 'ranking', instructions: 'Rank' } }), 'questions.spam: unknown question type "ranking"');
  });
});

describe('boolean questions', () => {
  it('keeps true/false rubrics and drops empty ones', () => {
    const { request } = prepareRequest('x', {
      both: q.boolean('A?', { trueDescription: 'yes means A', falseDescription: 'no means not A' }),
      onlyFalse: q.boolean('B?', { falseDescription: 'no means not B' }),
      empty: q.boolean('C?', { trueDescription: '', falseDescription: '' }),
    });
    expect(request.questions).toStrictEqual([
      ['both', { type: 'boolean', instructions: 'A?', trueDescription: 'yes means A', falseDescription: 'no means not A' }],
      ['onlyFalse', { type: 'boolean', instructions: 'B?', falseDescription: 'no means not B' }],
      ['empty', { type: 'boolean', instructions: 'C?' }],
    ]);
  });
});

describe('choice options', () => {
  const choice = (options: unknown) => ({ team: { type: 'choice', instructions: 'Which team?', options } }) as QuestionSet;

  it('normalizes options to objects and drops empty descriptions', () => {
    const { request } = prepareRequest(
      'x',
      choice(['billing', { value: 'tech', description: 'Technical issues' }, { value: 'sales', description: '' }, { value: 'other', description: undefined }]),
    );
    expect(request.questions).toStrictEqual([
      [
        'team',
        {
          type: 'choice',
          instructions: 'Which team?',
          options: [{ value: 'billing' }, { value: 'tech', description: 'Technical issues' }, { value: 'sales' }, { value: 'other' }],
        },
      ],
    ]);
  });

  it('does not mutate the caller option objects', () => {
    const option = { value: 'sales', description: '' };
    prepareRequest('x', choice(['billing', option]));
    expect(option).toEqual({ value: 'sales', description: '' });
  });

  it('requires an options array', () => {
    rejects('x', choice(undefined), 'questions.team: options must be an array');
    rejects('x', choice('billing,tech'), 'questions.team: options must be an array');
  });

  it('rejects option entries that are neither strings nor objects', () => {
    rejects('x', choice(['billing', 42]), 'questions.team: option #1 must be a string or { value, description }');
    rejects('x', choice(['billing', null]), 'questions.team: option #1 must be a string or { value, description }');
  });

  it('rejects option values that are not non-empty strings', () => {
    rejects('x', choice(['billing', '']), 'questions.team: option #1 must have a non-empty string value');
    rejects('x', choice(['billing', { value: '' }]), 'questions.team: option #1 must have a non-empty string value');
    rejects('x', choice(['billing', { value: 42 }]), 'questions.team: option #1 must have a non-empty string value');
    rejects('x', choice(['billing', { description: 'no value' }]), 'questions.team: option #1 must have a non-empty string value');
  });

  it('rejects control characters and surrounding whitespace in values', () => {
    rejects('x', choice(['billing', ' tech']), /questions\.team: option " tech" must not contain control characters/);
    rejects('x', choice(['billing', 'tech\n']), /must not contain control characters or leading\/trailing whitespace/);
    rejects('x', choice(['billing', 'te\u0000ch']), /must not contain control characters/);
    expect(() => prepareRequest('x', choice(['billing', 'tech support']))).not.toThrow();
  });

  it('rejects duplicate and reserved values', () => {
    rejects('x', choice(['billing', 'tech', 'billing']), 'questions.team: duplicate option "billing"');
    rejects('x', choice(['billing', { value: 'billing', description: 'again' }]), 'questions.team: duplicate option "billing"');
    rejects('x', choice(['billing', '__proto__']), 'questions.team: "__proto__" is reserved and cannot be an option value');
  });

  it('needs at least two options', () => {
    rejects('x', choice(['billing']), 'questions.team: a choice needs at least 2 options');
  });
});

describe('score levels', () => {
  const score = (levels: unknown) => ({ urgency: { type: 'score', instructions: 'How urgent?', levels } }) as QuestionSet;

  it('normalizes levels to objects and drops empty descriptions', () => {
    const { request } = prepareRequest(
      'x',
      score(['low', { label: 'medium', description: 'this week' }, { label: 'high', description: '' }, { label: 'now', description: undefined }]),
    );
    expect(request.questions).toStrictEqual([
      [
        'urgency',
        {
          type: 'score',
          instructions: 'How urgent?',
          levels: [{ label: 'low' }, { label: 'medium', description: 'this week' }, { label: 'high' }, { label: 'now' }],
        },
      ],
    ]);
  });

  it('requires a levels array', () => {
    rejects('x', score(undefined), 'questions.urgency: levels must be an array');
    rejects('x', score({ 0: 'low', 1: 'high' }), 'questions.urgency: levels must be an array');
  });

  it('rejects level entries that are neither strings nor objects', () => {
    rejects('x', score(['low', 3]), 'questions.urgency: level #1 must be a string or { label, description }');
    rejects('x', score(['low', null]), 'questions.urgency: level #1 must be a string or { label, description }');
  });

  it('rejects blank or non-string labels', () => {
    rejects('x', score(['low', '']), 'questions.urgency: level #1 must have a non-empty label');
    rejects('x', score(['low', '   ']), 'questions.urgency: level #1 must have a non-empty label');
    rejects('x', score(['low', { label: 7 }]), 'questions.urgency: level #1 must have a non-empty label');
  });

  it('needs at least two levels', () => {
    rejects('x', score(['only']), 'questions.urgency: a score needs at least 2 levels');
  });
});

describe('multi questions', () => {
  it('expands into one yes/no question per option, in order, with the default threshold 0.5', () => {
    const prepared = prepareRequest('x', {
      topics: q.multi('Which topics?', ['pricing', { value: 'bug', description: 'a defect' }]),
    });
    expect(prepared.request.questions).toStrictEqual([
      ['topics[0]', { type: 'boolean', instructions: 'Which topics?\nDoes the option "pricing" apply?' }],
      ['topics[1]', { type: 'boolean', instructions: 'Which topics?\nDoes the option "bug" (a defect) apply?' }],
    ]);
    expect(prepared.plan).toEqual([
      {
        type: 'multi',
        id: 'topics',
        threshold: 0.5,
        parts: [
          ['topics[0]', 'pricing'],
          ['topics[1]', 'bug'],
        ],
      },
    ]);
  });

  it('never reuses a caller question id for a generated sub-question id', () => {
    const prepared = prepareRequest('x', {
      'tags[0]': q.boolean('Literal id?'),
      'tags[0]_': q.boolean('Another literal id?'),
      tags: q.multi('Tags?', ['a', 'b']),
    });
    const ids = prepared.request.questions.map(([id]) => id);
    expect(ids).toEqual(['tags[0]', 'tags[0]_', 'tags[0]__', 'tags[1]']);
    expect(prepared.plan[2]).toMatchObject({
      parts: [
        ['tags[0]__', 'a'],
        ['tags[1]', 'b'],
      ],
    });
  });

  it('accepts thresholds in [0, 1], inclusive', () => {
    for (const threshold of [0, 0.25, 1]) {
      expect(prepareRequest('x', { m: q.multi('?', ['a'], { threshold }) }).plan[0]).toMatchObject({ threshold });
    }
  });

  it('rejects thresholds outside [0, 1] or not numbers', () => {
    for (const threshold of [-0.01, 1.01, Number.NaN, '0.5']) {
      rejects('x', { m: q.multi('?', ['a'], { threshold: threshold as number }) }, 'questions.m: threshold must be a number in [0, 1]');
    }
  });

  it('needs at least one option and validates options like a choice', () => {
    rejects('x', { m: q.multi('?', []) }, 'questions.m: a multi question needs at least 1 option');
    rejects('x', { m: q.multi('?', ['a', 'a']) }, 'questions.m: duplicate option "a"');
  });
});

describe('multiOptionInstructions', () => {
  it('appends the yes/no question for one option, with its description when present', () => {
    expect(multiOptionInstructions('Which topics are mentioned?', { value: 'bug' })).toBe(
      'Which topics are mentioned?\nDoes the option "bug" apply?',
    );
    expect(multiOptionInstructions('Which topics are mentioned?', { value: 'bug', description: 'a defect report' })).toBe(
      'Which topics are mentioned?\nDoes the option "bug" (a defect report) apply?',
    );
    expect(multiOptionInstructions('Topics?', { value: 'bug', description: '' })).toBe('Topics?\nDoes the option "bug" apply?');
  });
});

describe('q builders', () => {
  it('build plain question objects', () => {
    expect(q.boolean('A?')).toStrictEqual({ type: 'boolean', instructions: 'A?' });
    expect(q.boolean('A?', { trueDescription: 't' })).toStrictEqual({ type: 'boolean', instructions: 'A?', trueDescription: 't' });
    expect(q.choice('C?', ['a', 'b'])).toStrictEqual({ type: 'choice', instructions: 'C?', options: ['a', 'b'] });
    expect(q.score('S?', ['lo', 'hi'])).toStrictEqual({ type: 'score', instructions: 'S?', levels: ['lo', 'hi'] });
    expect(q.multi('M?', ['x'])).toStrictEqual({ type: 'multi', instructions: 'M?', options: ['x'] });
    expect(q.multi('M?', ['x'], { threshold: 0.3 })).toStrictEqual({ type: 'multi', instructions: 'M?', options: ['x'], threshold: 0.3 });
  });
});

describe('checkLimits', () => {
  const limits = (overrides: Partial<ProviderLimits> = {}): ProviderLimits => ({ ...MOCK_LIMITS, ...overrides });
  const check = (input: DecisionInput, overrides: Partial<ProviderLimits>, questions: QuestionSet = yes) =>
    checkLimits(prepareRequest(input, questions), limits(overrides));

  it('accepts a request within every limit', () => {
    expect(check('hello', {})).toBeUndefined();
  });

  it('rejects input modalities the target does not take', () => {
    expect(check([{ type: 'json', data: 1 }], { modalities: ['text'] })).toBe('input modality "json" is not supported');
  });

  describe('media by URL', () => {
    const image = (url: string): InputPart[] => [{ type: 'text', text: 'look:' }, { type: 'image', url }];

    it('is refused when the target needs inline data', () => {
      expect(check(image('https://example.com/a.png'), { mediaUrls: false })).toBe('image input by URL is not supported (send inline data)');
      expect(check([{ type: 'audio', url: 'https://example.com/a.mp3' }], { mediaUrls: false })).toBe(
        'audio input by URL is not supported (send inline data)',
      );
    });

    it('is accepted when the target fetches URLs', () => {
      expect(check(image('https://example.com/a.png'), { mediaUrls: true })).toBeUndefined();
    });

    it('treats data: URLs and inline data as inline', () => {
      expect(check(image('data:image/png;base64,iVBORw0KGgo='), { mediaUrls: false })).toBeUndefined();
      expect(check([{ type: 'image', data: 'iVBORw0KGgo=', mimeType: 'image/png' }], { mediaUrls: false })).toBeUndefined();
    });
  });

  describe('image MIME types', () => {
    const pngJpeg = { imageMimeTypes: ['image/png', 'image/jpeg'] };
    const image = (part: Omit<MediaPart, 'type'>): InputPart[] => [{ type: 'image', ...part }];

    it('rejects an explicit MIME type outside the accepted list, naming both', () => {
      expect(check(image({ data: new Uint8Array([0x47, 0x49, 0x46]), mimeType: 'image/gif' }), pngJpeg)).toBe(
        'image type image/gif is not supported (accepted: image/png, image/jpeg)',
      );
    });

    it('compares MIME types case-insensitively', () => {
      expect(check(image({ data: 'AAAA', mimeType: 'IMAGE/PNG' }), pngJpeg)).toBeUndefined();
    });

    it('reads the MIME type of a data: URL given as data or as url', () => {
      expect(check(image({ data: 'data:image/webp;base64,UklGR' }), pngJpeg)).toBe(
        'image type image/webp is not supported (accepted: image/png, image/jpeg)',
      );
      expect(check(image({ data: 'data:image/jpeg;base64,/9j/4AAQ' }), pngJpeg)).toBeUndefined();
      expect(check(image({ data: 'data:image/png,raw' }), pngJpeg)).toBeUndefined();
      // As url: an inline image too, so the restriction applies (a skip, not a failed attempt).
      expect(check(image({ url: 'data:image/webp;base64,UklGR' }), pngJpeg)).toBe(
        'image type image/webp is not supported (accepted: image/png, image/jpeg)',
      );
      expect(check(image({ url: 'DATA:image/jpeg;base64,/9j/4AAQ' }), { ...pngJpeg, mediaUrls: false })).toBeUndefined();
    });

    it('a URL that merely contains "data:" is a URL, not inline data', () => {
      expect(check(image({ url: 'https://cdn.example/data:image/png' }), { mediaUrls: false })).toBe(
        'image input by URL is not supported (send inline data)',
      );
      // Nor does its path name a MIME type: the provider fetches and checks it.
      expect(check(image({ url: 'https://cdn.example/data:image/gif' }), { ...pngJpeg, mediaUrls: true })).toBeUndefined();
    });

    it('prefers the explicit mimeType over the data: URL', () => {
      expect(check(image({ data: 'data:image/webp;base64,UklGR', mimeType: 'image/png' }), pngJpeg)).toBeUndefined();
    });

    it('lets an unknown MIME type through for the provider to sniff', () => {
      expect(check(image({ data: 'iVBORw0KGgo=' }), pngJpeg)).toBeUndefined();
      expect(check(image({ data: new Uint8Array([0x89, 0x50, 0x4e, 0x47]) }), pngJpeg)).toBeUndefined();
    });

    it('only applies to images', () => {
      expect(check([{ type: 'audio', data: 'AAAA', mimeType: 'audio/mpeg' }], pngJpeg)).toBeUndefined();
    });

    it('accepts any image type when the target sets no restriction', () => {
      expect(check(image({ data: 'AAAA', mimeType: 'image/gif' }), {})).toBeUndefined();
    });
  });

  describe('option and level counts', () => {
    const choice3 = { team: q.choice('?', ['a', 'b', 'c']) };
    const score3 = { urgency: q.score('?', ['low', 'mid', 'high']) };

    it('accepts choices at either end of the supported range', () => {
      expect(check('x', { minChoiceOptions: 3, maxChoiceOptions: 3 }, choice3)).toBeUndefined();
    });

    it('rejects choices with too many or too few options', () => {
      expect(check('x', { maxChoiceOptions: 2 }, choice3)).toBe('question "team" has 3 options; supported range is 2–2');
      expect(check('x', { minChoiceOptions: 4, maxChoiceOptions: 9 }, choice3)).toBe('question "team" has 3 options; supported range is 4–9');
    });

    it('accepts scores at either end of the supported range', () => {
      expect(check('x', { minScoreLevels: 3, maxScoreLevels: 3 }, score3)).toBeUndefined();
    });

    it('rejects scores with too many or too few levels', () => {
      expect(check('x', { maxScoreLevels: 2 }, score3)).toBe('question "urgency" has 3 levels; supported range is 2–2');
      expect(check('x', { minScoreLevels: 4, maxScoreLevels: 10 }, score3)).toBe('question "urgency" has 3 levels; supported range is 4–10');
    });

    it('does not apply option limits to multi questions (they are sent as booleans)', () => {
      expect(check('x', { maxChoiceOptions: 2 }, { m: q.multi('?', ['a', 'b', 'c']) })).toBeUndefined();
    });
  });

  it('rejects a target that accepts no questions at all', () => {
    expect(check('x', { maxQuestions: 0 })).toBe('target accepts no questions');
    expect(check('x', { maxQuestions: 1 })).toBeUndefined();
  });
});

describe('chunkQuestions', () => {
  const idsOf = (chunks: ReturnType<typeof chunkQuestions>) => chunks.map((c) => c.questions.map(([id]) => id));

  it('returns the request unchanged when it fits', () => {
    const prepared = prepareRequest('x', { a: q.boolean('a?'), b: q.boolean('b?') });
    expect(chunkQuestions(prepared, 2)).toEqual([prepared.request]);
  });

  it('keeps the sub-questions of a multi question together when they fit in one chunk', () => {
    const prepared = prepareRequest('x', { a: q.boolean('a?'), m: q.multi('m?', ['x', 'y']), b: q.boolean('b?') });
    expect(idsOf(chunkQuestions(prepared, 2))).toEqual([['a'], ['m[0]', 'm[1]'], ['b']]);
  });

  it('splits a multi question larger than the limit, filling chunks in order', () => {
    const prepared = prepareRequest('x', {
      a: q.boolean('a?'),
      m: q.multi('m?', ['v', 'w', 'x', 'y', 'z']),
      b: q.boolean('b?'),
    });
    const chunks = chunkQuestions(prepared, 2);
    expect(idsOf(chunks)).toEqual([['a', 'm[0]'], ['m[1]', 'm[2]'], ['m[3]', 'm[4]'], ['b']]);
    // Every chunk carries the full input.
    for (const chunk of chunks) expect(chunk.input).toBe(prepared.request.input);
  });

  it('property: chunks preserve order, respect the limit, keep fitting multi groups whole, and close only when full', () => {
    let seed = 7; // mulberry32: well-mixed low bits, unlike a plain LCG
    const rand = (n: number) => {
      seed = (seed + 0x6d2b79f5) | 0;
      let t = Math.imul(seed ^ (seed >>> 15), 1 | seed);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) % n;
    };
    for (let run = 0; run < 500; run++) {
      const set: Record<string, QuestionSet[string]> = {};
      const groupOf = new Map<string, string>(); // prepared id → its question id
      const count = 1 + rand(12);
      for (let i = 0; i < count; i++) {
        const id = `q${i}`;
        const options = Array.from({ length: 2 + rand(6) }, (_, k) => `o${k}`);
        set[id] = rand(2) ? q.multi('m?', options) : q.boolean('b?');
      }
      const prepared = prepareRequest('x', set);
      for (const item of prepared.plan) {
        if (item.type === 'multi') for (const [sub] of item.parts) groupOf.set(sub, item.id);
        else groupOf.set(item.id, item.id);
      }
      const all = prepared.request.questions.map(([id]) => id);
      const groupSize = (id: string) => all.filter((x) => groupOf.get(x) === groupOf.get(id)).length;
      const max = 1 + rand(8);
      const chunks = idsOf(chunkQuestions(prepared, max));
      const context = JSON.stringify({ run, max, chunks });

      expect(chunks.flat(), context).toEqual(all);
      for (const chunk of chunks) {
        expect(chunk.length, context).toBeGreaterThan(0);
        expect(chunk.length, context).toBeLessThanOrEqual(max);
      }
      // A group that fits in one chunk is never split.
      for (const id of all) {
        if (groupSize(id) > max) continue;
        const holding = chunks.filter((c) => c.some((x) => groupOf.get(x) === groupOf.get(id)));
        expect(holding, context).toHaveLength(1);
      }
      // A chunk is closed only when the next whole group would not fit in it.
      for (let i = 0; i + 1 < chunks.length; i++) {
        const next = chunks[i + 1]![0]!;
        const nextGroupStartsHere = all.indexOf(next) === all.findIndex((x) => groupOf.get(x) === groupOf.get(next));
        if (nextGroupStartsHere && groupSize(next) <= max) {
          expect(chunks[i]!.length + groupSize(next), context).toBeGreaterThan(max);
        } else if (nextGroupStartsHere) {
          // A group that must be split anyway first fills the open chunk.
          expect(chunks[i]!.length, context).toBe(max);
        }
      }
    }
  });

  it('splits into single questions when the limit is 1', () => {
    const prepared = prepareRequest('x', { a: q.boolean('a?'), m: q.multi('m?', ['x', 'y']) });
    expect(idsOf(chunkQuestions(prepared, 1))).toEqual([['a'], ['m[0]'], ['m[1]']]);
  });
});

describe('media parts with an empty data or url', () => {
  const PNG = 'iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAYAAAAfFcSJAAAADUlEQVR42mNkYPhfDwAChwGA60e6kgAAAABJRU5ErkJggg==';

  it('an inline image with url: "" is treated as inline (not refused as a URL)', () => {
    const prepared = prepareRequest([{ type: 'image', data: PNG, url: '', mimeType: 'image/png' }], { a: q.boolean('?') });
    expect(prepared.request.input).toEqual([{ type: 'image', data: PNG, mimeType: 'image/png' }]);
    expect(checkLimits(prepared, { ...MOCK_LIMITS, mediaUrls: false })).toBeUndefined();
  });

  it('a URL image with data: "" keeps the URL and sends no empty inline data', () => {
    const { request } = prepareRequest([{ type: 'image', data: '', url: 'https://example.com/cat.png' }], { a: q.boolean('?') });
    expect(request.input).toEqual([{ type: 'image', url: 'https://example.com/cat.png' }]);
  });

  it('null data (a nullable JSON or DB field) counts as absent, not as a crash', () => {
    const { request } = prepareRequest([{ type: 'image', data: null as never, url: 'https://example.com/cat.png' }], {
      a: q.boolean('?'),
    });
    expect(request.input).toEqual([{ type: 'image', url: 'https://example.com/cat.png' }]);
    expect(() => prepareRequest([{ type: 'image', data: null as never }], { a: q.boolean('?') })).toThrow(
      expect.objectContaining({ code: 'invalid_request' }),
    );
  });

  it('empty bytes count as absent like an empty string', () => {
    const { request } = prepareRequest([{ type: 'image', data: new Uint8Array(0), url: 'https://example.com/cat.png' }], {
      a: q.boolean('?'),
    });
    expect(request.input).toEqual([{ type: 'image', url: 'https://example.com/cat.png' }]);
    expect(() => prepareRequest([{ type: 'image', data: new Uint8Array(0) }], { a: q.boolean('?') })).toThrow(/exactly one/);
  });
});
