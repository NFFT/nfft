import { defineConfig } from 'vitest/config';

// Opt-in tests against real provider endpoints: `npm run test:live`.
const env = process.env;
const keys = ['GEMINI_API_KEY', 'GOOGLE_API_KEY', 'OPENAI_API_KEY', 'TYPESAFE_API_KEY', 'OPENROUTER_API_KEY', 'PERPLEXITY_API_KEY'];
if (!keys.some((k) => env[k]) && !(env['DECISIONKIT_LIVE_LOCAL_TYPE'] && env['DECISIONKIT_LIVE_LOCAL_MODEL'])) {
  console.warn(
    'test:live: no provider key is set, so every live test is skipped. Set any of ' +
      `${keys.join(', ')}, or DECISIONKIT_LIVE_LOCAL_TYPE and DECISIONKIT_LIVE_LOCAL_MODEL for a local server ` +
      '(see test/live/providers.live.ts).',
  );
}

export default defineConfig({
  test: {
    include: ['test/live/**/*.live.ts'],
    testTimeout: 90_000,
    fileParallelism: false,
  },
});
