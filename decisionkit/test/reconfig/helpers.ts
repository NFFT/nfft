import { DecisionError, q } from '../../src/index.js';
import { answer, createMockProvider, type MockProvider } from '../../src/testing.js';

export const request = { input: 'x', questions: { spam: q.boolean('Spam?') } };

export interface Pending {
  resolve: (p?: number) => void;
  reject: (e: unknown) => void;
  aborted: boolean;
  model: string;
}

/** Calls stay pending until the test settles them; `failNext(n, code)` makes the next n calls fail at once. */
export function scripted(name: string, defaultModel = 'mock-model') {
  const pending: Pending[] = [];
  const failQueue: string[] = [];
  const provider: MockProvider = createMockProvider({
    name,
    defaultModel,
    respond: (_req, ctx) => {
      const code = failQueue.shift();
      if (code) {
        throw new DecisionError({ code: code as never, message: code, retryable: code === 'server' || code === 'timeout' });
      }
      return new Promise((resolve, reject) => {
        const entry: Pending = {
          resolve: (p = 0.9) => resolve({ spam: answer.boolean(p) }),
          reject,
          aborted: false,
          model: ctx.model,
        };
        ctx.signal.addEventListener(
          'abort',
          () => {
            entry.aborted = true;
            reject(ctx.signal.reason);
          },
          { once: true },
        );
        pending.push(entry);
      });
    },
  });
  return { provider, pending, failNext: (n: number, code = 'server') => failQueue.push(...Array(n).fill(code)) };
}
