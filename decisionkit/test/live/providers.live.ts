/**
 * Live checks against real provider endpoints. Not part of `npm test`.
 *
 *   GEMINI_API_KEY=… OPENAI_API_KEY=… TYPESAFE_API_KEY=… npm run test:live
 *
 * A provider is tested only when its key is set. For a local server set
 * DECISIONKIT_LIVE_LOCAL_TYPE (ollama, ollaya, llamacpp, lmstudio, vllm,
 * sglang), DECISIONKIT_LIVE_LOCAL_MODEL and optionally
 * DECISIONKIT_LIVE_LOCAL_BASE_URL.
 *
 * The questions have obvious answers, so these also catch a protocol mapping
 * that "works" but scrambles options or inverts probabilities.
 */
import { describe, expect, it } from 'vitest';
import { createDecisionClient, q, type ProviderConfig } from '../../src/index.js';

const env = process.env;

const cases: Array<{ name: string; config: ProviderConfig; badKey?: ProviderConfig }> = [];
if (env.GEMINI_API_KEY || env.GOOGLE_API_KEY) {
  cases.push({ name: 'gemini', config: { type: 'gemini' }, badKey: { type: 'gemini', apiKey: 'invalid-key' } });
}
if (env.OPENAI_API_KEY) cases.push({ name: 'openai', config: { type: 'openai' }, badKey: { type: 'openai', apiKey: 'sk-invalid' } });
if (env.TYPESAFE_API_KEY) cases.push({ name: 'jev', config: { type: 'jev' }, badKey: { type: 'jev', apiKey: 'invalid' } });
if (env.OPENROUTER_API_KEY) cases.push({ name: 'openrouter', config: { type: 'openrouter' } });
if (env.PERPLEXITY_API_KEY) cases.push({ name: 'perplexity', config: { type: 'perplexity' } });
if (env.DECISIONKIT_LIVE_LOCAL_TYPE && env.DECISIONKIT_LIVE_LOCAL_MODEL) {
  cases.push({
    name: 'local',
    config: {
      type: env.DECISIONKIT_LIVE_LOCAL_TYPE,
      defaultModel: env.DECISIONKIT_LIVE_LOCAL_MODEL,
      ...(env.DECISIONKIT_LIVE_LOCAL_BASE_URL && { baseUrl: env.DECISIONKIT_LIVE_LOCAL_BASE_URL }),
    } as ProviderConfig,
  });
}

const request = {
  input:
    'Hi, my invoice for March says $40 but my credit card was charged $400, twice. ' +
    'Please refund the difference today, I cannot pay my rent otherwise.',
  questions: {
    billing: q.boolean('Is this message about a billing or payment problem?'),
    weather: q.boolean('Is this message about the weather?'),
    team: q.choice('Which team should handle this?', [
      { value: 'billing', description: 'payments, invoices, refunds' },
      { value: 'shipping', description: 'deliveries and parcels' },
      { value: 'tech', description: 'software bugs and outages' },
    ]),
    urgency: q.score('How urgent is it?', ['can wait weeks', 'this week', 'today']),
    topics: q.multi('Which topics are mentioned?', ['refund', 'delivery delay', 'double charge']),
  },
};

describe.skipIf(cases.length === 0)('live providers', () => {
  for (const { name, config, badKey } of cases) {
    describe(name, () => {
      it('answers obvious questions correctly, in the normalized shape', async () => {
        const client = createDecisionClient({ providers: { [name]: config }, timeoutMs: 80_000 });
        const result = await client.decide(request);
        const { answers } = result;

        expect(result.provider).toBe(name);
        expect(answers.billing.value).toBe(true);
        expect(answers.weather.value).toBe(false);
        expect(answers.team.choice).toBe('billing');
        expect(Object.keys(answers.team.probabilities).sort()).toEqual(['billing', 'shipping', 'tech']);
        expect(answers.urgency.level).toBeGreaterThanOrEqual(1);
        expect(answers.urgency.probabilities).toHaveLength(3);
        expect(answers.topics.selected).toEqual(expect.arrayContaining(['refund', 'double charge']));
        expect(answers.topics.selected).not.toContain('delivery delay');
        for (const a of [answers.billing, answers.weather, answers.team, answers.urgency]) {
          expect(a.confidence).toBeGreaterThan(0);
          expect(a.confidence).toBeLessThanOrEqual(1);
        }
        console.info(name, result.model, result.durationMs, 'ms', result.usage, result.warnings);
      });

      it.skipIf(!badKey)('maps a rejected key to `authentication` and does not retry it', async () => {
        const client = createDecisionClient({ providers: { [name]: badKey! }, timeoutMs: 30_000 });
        const error = (await client.decide(request).catch((e: unknown) => e)) as { lastError?: { code: string; retryable: boolean } };
        expect(error.lastError).toMatchObject({ code: expect.stringMatching(/^(authentication|permission)$/), retryable: false });
      });
    });
  }
});
