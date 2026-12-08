import { defineConfig } from 'vitest/config';

// Opt-in tests against real provider endpoints: `npm run test:live`.
export default defineConfig({
  test: {
    include: ['test/live/**/*.live.ts'],
    testTimeout: 90_000,
    fileParallelism: false,
  },
});
