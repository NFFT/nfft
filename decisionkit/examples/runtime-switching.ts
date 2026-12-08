/**
 * Switching providers at runtime, e.g. from an admin endpoint or a feature flag.
 */
import { createDecisionClient, q } from '../src/index.js';

const decisions = createDecisionClient({
  providers: {
    gemini: { type: 'gemini' },
    openai: { type: 'openai' },
    jev: { type: 'jev' },
    local: { type: 'llamacpp', baseUrl: 'http://127.0.0.1:9931' },
  },
  routes: {
    default: ['gemini', 'jev', 'local/openjev'],
    budget: ['local/openjev', 'jev'],
    openai_first: ['openai', 'gemini'],
  },
  defaultRoute: 'default',
});

/** Called by your config service whenever the flag changes. */
export function applyDecisionFlag(flag: { route?: string; primary?: string; disabled?: string[] }): void {
  if (flag.route) decisions.useRoute(flag.route);
  if (flag.primary) decisions.setPrimary(flag.primary);
  for (const target of flag.disabled ?? []) decisions.disable(target);
}

/** Rotate a key without restarting (the provider is rebuilt, its circuit reset). */
export function rotateJevKey(key: string): void {
  decisions.updateProvider('jev', { apiKey: key });
}

/** Health endpoint payload. */
export function decisionHealth() {
  return decisions.status();
}

applyDecisionFlag({ route: 'budget' });
const verdict = await decisions.ask('Refund my order #A-77 please', q.boolean('Is this a refund request?'));
console.log(verdict.probability, decisionHealth().route);
