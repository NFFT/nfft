// Found in review against docs/protocols: requests the confirmed wire specs
// reject. System One `state` must be a non-empty string, an object or an array
// (jev.md, local.md); OpenAI's image_url pattern is case-sensitive, input_json
// has size limits, and safety_identifier / prompt_cache_key have max lengths
// (openai.md).
import { describe, expect, it } from 'vitest';
import { createOpenAIProvider } from '../../src/providers/openai.js';
import { IMAGE_ONLY_STATE, createSystemOneProvider } from '../../src/providers/systemone.js';
import type { PreparedRequest, ProviderCallContext } from '../../src/providers/types.js';
import { fakeFetch } from '../helpers/fetch.js';

const ctx = (fetch: ProviderCallContext['fetch']): ProviderCallContext => ({
  model: 'm',
  signal: new AbortController().signal,
  fetch,
  attempt: 1,
  now: () => 0,
});
const PNG = new Uint8Array([0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a]);

describe('System One: state is a non-empty string, an object or an array', () => {
  const ok = { json: { answers: { spam: { type: 'noul', noul: 0.1 } } } };
  const ask = (input: PreparedRequest['input']): PreparedRequest => ({ input, questions: [['spam', { type: 'boolean', instructions: 'Spam?' }]] });
  const stateOf = async (preset: 'jev' | 'ollama', input: PreparedRequest['input']) => {
    const fetch = fakeFetch(ok);
    await createSystemOneProvider('s1', { preset, apiKey: 'k' }).decide(ask(input), ctx(fetch));
    return fetch.calls[0]!.body.state;
  };

  it.each([
    [42, '42'],
    [true, 'true'],
    [null, 'null'],
    ['', '""'],
    ['plain', 'plain'],
    [{ order: 1 }, { order: 1 }],
    [[1, 2], [1, 2]],
  ] as const)('a lone JSON part %j is sent as %j', async (data, state) => {
    for (const preset of ['jev', 'ollama'] as const) expect(await stateOf(preset, [{ type: 'json', data }])).toEqual(state);
  });

  it('blank text parts are left out; with only an image left the image-only state is used', async () => {
    expect(await stateOf('ollama', [{ type: 'text', text: '' }, { type: 'image', data: PNG }])).toBe(IMAGE_ONLY_STATE);
    expect(await stateOf('jev', [{ type: 'text', text: ' ' }, { type: 'text', text: 'hello' }])).toBe('hello');
    expect(await stateOf('jev', [{ type: 'text', text: 'a' }, { type: 'json', data: 7 }])).toEqual(['a', 7]);
  });
});

describe('OpenAI request limits from the schema', () => {
  const ok = { json: { model: 'gpt-6-luna', answers: [{ type: 'predicate', name: 'q', probability: 0.9 }] } };
  const pred = (input: PreparedRequest['input']): PreparedRequest => ({ input, questions: [['q', { type: 'boolean', instructions: 'Q?' }]] });
  const send = async (input: PreparedRequest['input'], options = {}) => {
    const fetch = fakeFetch(ok);
    const result = await createOpenAIProvider('oa', { apiKey: 'sk', ...options }).decide(pred(input), ctx(fetch));
    return { content: fetch.calls[0]!.body.input[0].content as Array<Record<string, unknown>>, warnings: result.warnings ?? [] };
  };

  it('an image URL with an upper-case scheme is sent with a lower-case one', async () => {
    const { content } = await send([{ type: 'image', url: 'HTTPS://Example.com/A.png' }]);
    expect(content).toEqual([{ type: 'input_image', image_url: 'https://Example.com/A.png' }]);
  });

  const nested = (levels: number): Record<string, unknown> => {
    let value: Record<string, unknown> = { leaf: 1 };
    for (let i = 1; i < levels; i++) value = { d: value };
    return value;
  };

  it.each([
    ['32 levels of nesting', nested(32)],
    ['9,000 values', { items: Array.from({ length: 9_000 }, (_, i) => i) }],
    ['200 KiB', { s: 'x'.repeat(200 * 1024) }],
  ])('JSON within the limits (%s) is sent as input_json', async (_name, data) => {
    const { content, warnings } = await send([{ type: 'json', data }]);
    expect(content.map((p) => p.type)).toEqual(['input_json']);
    expect(warnings).toEqual([]);
  });

  it.each([
    ['33 levels of nesting', nested(33), '32 levels of nesting'],
    ['10,001 values', { items: Array.from({ length: 10_001 }, (_, i) => i) }, '10,000 values'],
    ['300 KiB', { s: 'x'.repeat(300 * 1024) }, '256 KiB'],
    ['200 K multi-byte characters (> 256 KiB as UTF-8)', { s: 'é'.repeat(200 * 1024) }, '256 KiB'],
  ])('JSON past a limit (%s) is sent as text, with a warning', async (_name, data, limit) => {
    const { content, warnings } = await send([{ type: 'json', data }]);
    expect(content).toEqual([{ type: 'input_text', text: JSON.stringify(data) }]);
    expect(warnings).toEqual([`input_json is limited to ${limit}; sent JSON input as text.`]);
  });

  it.each([
    ['safetyIdentifier', 128],
    ['promptCacheKey', 64],
  ] as const)('%s longer than %d characters is a configuration error; at the limit it is sent', async (option, max) => {
    expect(() => createOpenAIProvider('oa', { apiKey: 'sk', [option]: 'x'.repeat(max + 1) })).toThrow(
      `provider "oa" (openai): ${option} must be at most ${max} characters, got ${max + 1}`,
    );
    const fetch = fakeFetch(ok);
    await createOpenAIProvider('oa', { apiKey: 'sk', [option]: 'x'.repeat(max) }).decide(pred([{ type: 'text', text: 'x' }]), ctx(fetch));
    expect(fetch.calls[0]!.body[option === 'safetyIdentifier' ? 'safety_identifier' : 'prompt_cache_key']).toHaveLength(max);
  });
});
