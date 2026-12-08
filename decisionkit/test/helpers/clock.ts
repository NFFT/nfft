import type { Clock } from '../../src/core/runtime.js';
import { abortReason } from '../../src/core/runtime.js';

interface Timer {
  at: number;
  seq: number;
  fn: () => void;
}

/**
 * Virtual clock. Time only moves when the test calls `advance()` or when a
 * `sleep()` is auto-advanced (see `autoAdvanceSleeps`). Every requested sleep
 * duration is recorded so tests can assert on backoff behaviour.
 */
export class ManualClock implements Clock {
  private time = 1_000_000; // not 0, so "now - started" mistakes show up as wrong durations
  private seq = 0;
  private timers: Timer[] = [];
  readonly sleeps: number[] = [];

  /** When true, sleep() resolves immediately and moves virtual time forward. */
  constructor(public autoAdvanceSleeps = true) {}

  now(): number {
    return this.time;
  }

  sleep(ms: number, signal?: AbortSignal): Promise<void> {
    this.sleeps.push(ms);
    if (signal?.aborted) return Promise.reject(abortReason(signal));
    if (this.autoAdvanceSleeps) {
      this.advanceSync(ms);
      return Promise.resolve();
    }
    return new Promise((resolve, reject) => {
      const cancel = this.setTimer(() => {
        signal?.removeEventListener('abort', onAbort);
        resolve();
      }, ms);
      const onAbort = (): void => {
        cancel();
        reject(abortReason(signal!));
      };
      signal?.addEventListener('abort', onAbort, { once: true });
    });
  }

  setTimer(fn: () => void, ms: number): () => void {
    const timer: Timer = { at: this.time + Math.max(0, ms), seq: this.seq++, fn };
    this.timers.push(timer);
    return () => {
      this.timers = this.timers.filter((t) => t !== timer);
    };
  }

  /** Advances virtual time, firing due timers in order, flushing microtasks between them. */
  async advance(ms: number): Promise<void> {
    const target = this.time + ms;
    for (;;) {
      await flushMicrotasks();
      const next = this.nextDue(target);
      if (!next) break;
      this.time = next.at;
      this.timers = this.timers.filter((t) => t !== next);
      next.fn();
    }
    // Auto-advanced sleeps may already have moved time past the target.
    this.time = Math.max(this.time, target);
    await flushMicrotasks();
  }

  get pendingTimers(): number {
    return this.timers.length;
  }

  private advanceSync(ms: number): void {
    const target = this.time + ms;
    for (;;) {
      const next = this.nextDue(target);
      if (!next) break;
      this.time = next.at;
      this.timers = this.timers.filter((t) => t !== next);
      next.fn();
    }
    this.time = target;
  }

  private nextDue(limit: number): Timer | undefined {
    let best: Timer | undefined;
    for (const t of this.timers) {
      if (t.at <= limit && (!best || t.at < best.at || (t.at === best.at && t.seq < best.seq))) best = t;
    }
    return best;
  }
}

/** Lets all pending promise chains settle (a macrotask turn drains the microtask queue). */
export async function flushMicrotasks(rounds = 3): Promise<void> {
  for (let i = 0; i < rounds; i++) await new Promise<void>((resolve) => setImmediate(resolve));
}
