// Found in review of the runtime configuration API: an unsubscribe called
// twice removed another registration of the same hooks object, and a
// per-target retry policy or a provider config was kept by reference, so the
// caller's later changes bypassed validation.
import { describe, expect, it } from 'vitest';
import { createDecisionClient, q } from '../../src/index.js';
import { createMockProvider } from '../../src/testing.js';

const ask = { input: 'Is this spam?', questions: { spam: q.boolean('Spam?') } };

describe('on() unsubscribe', () => {
  it('called twice, it does not remove another registration of the same hooks object', async () => {
    const seen: string[] = [];
    const hooks = { onSuccess: () => void seen.push('hit') };
    const client = createDecisionClient({ providers: { a: createMockProvider() } });
    const off1 = client.on(hooks);
    const off2 = client.on(hooks);
    off1();
    off1();
    await client.decide(ask);
    expect(seen).toEqual(['hit']);
    off2();
    await client.decide(ask);
    expect(seen).toEqual(['hit']);
  });
});

describe('stored policies and configs are copies', () => {
  it('a per-target retry policy changed after setRoute does not change the route', async () => {
    const a = createMockProvider({ failures: ['server', 'server', 'server', 'server'] });
    const client = createDecisionClient({ providers: { a, b: createMockProvider() }, route: ['a', 'b'], retry: { jitter: 'none', initialDelayMs: 0 } });
    const retry = { maxRetries: 0 };
    client.setRoute([{ provider: 'a', retry }, 'b']);
    retry.maxRetries = 3;
    await client.decide(ask);
    expect(a.calls).toHaveLength(1);
  });

  it('an invalid value written into it afterwards is never used', async () => {
    const a = createMockProvider({ failures: ['server', 'server'] });
    const retry = { maxRetries: 1, initialDelayMs: 0 };
    const client = createDecisionClient({ providers: { a, b: createMockProvider() }, routes: { main: [{ provider: 'a', retry }, 'b'] }, defaultRoute: 'main' });
    retry.maxRetries = -1;
    const result = await client.decide(ask);
    expect(a.calls).toHaveLength(2);
    expect(result.provider).toBe('b');
  });

  it("a provider config changed by the caller after construction does not leak into updateProvider()", async () => {
    let seenUrl = '';
    const fetch = async (url: string) => {
      seenUrl = url;
      return Response.json({ model: 'm', answers: { spam: { type: 'noul', noul: 0.9 } } });
    };
    const config = { type: 'ollama' as const, defaultModel: 'nimble', baseUrl: 'http://first:11434' };
    const client = createDecisionClient({ providers: { local: config }, fetch });
    config.baseUrl = 'http://changed-behind-our-back:11434';
    client.updateProvider('local', { defaultModel: 'other' });
    await client.decide(ask);
    expect(seenUrl).toBe('http://first:11434/v1/systemone');
  });
});
