import type { DecisionError } from './errors.js';
import type { Usage } from '../types.js';

/** Identifies one (provider, model) pair in a route. */
export interface TargetInfo {
  /** `"<provider>/<model>"` — stable label used in logs, events and circuit state. */
  label: string;
  provider: string;
  model: string;
}

/** Fields every event carries. */
export interface CallContext {
  /** Id of the `decide()` call: yours (`DecideOptions.requestId`) or generated. */
  requestId: string;
  /** `DecideOptions.metadata` of the call, if given (tenant, trace id, ...). */
  metadata?: Readonly<Record<string, unknown>>;
}

export interface AttemptEvent extends CallContext {
  target: TargetInfo;
  /** 1-based attempt counter for this target. */
  attempt: number;
  /** 0-based position of the target in the route. */
  targetIndex: number;
}

export interface AttemptFailedEvent extends AttemptEvent {
  error: DecisionError;
  durationMs: number;
  /** Delay before retrying this target, when a retry will happen. */
  retryInMs?: number;
}

export interface TargetSkippedEvent extends CallContext {
  target: TargetInfo;
  targetIndex: number;
  /**
   * Why, as a non-retryable error with code `disabled` (see `disable()`),
   * `configuration` (provider not configured, no model, or `limits()` threw
   * or returned invalid limits), `unsupported` (the request exceeds the
   * target's limits) or `circuit_open`.
   */
  reason: DecisionError;
}

export interface FallbackEvent extends CallContext {
  from: TargetInfo;
  to: TargetInfo;
  error: DecisionError;
}

export interface EscalationEvent extends CallContext {
  from: TargetInfo;
  /**
   * The target that gives the second opinion: the next one in the route, or a
   * hedge target already running. Absent when none is left to ask (the
   * escalated answer is then returned).
   */
  to?: TargetInfo;
}

export interface HedgeEvent extends CallContext {
  /** Targets still running without an answer. */
  from: TargetInfo[];
  /** The target started in parallel. */
  to: TargetInfo;
}

export interface SuccessEvent extends CallContext {
  target: TargetInfo;
  attempt: number;
  targetIndex: number;
  durationMs: number;
  totalDurationMs: number;
  /** Token usage of the answer returned, as reported by the provider (fields may be absent). */
  usage: Usage;
  /** Whether an unsure answer asked another target for a second opinion. */
  escalated: boolean;
  /** Whether a slow target got a parallel hedge. */
  hedged: boolean;
}

export interface FailureEvent extends CallContext {
  error: DecisionError;
  totalDurationMs: number;
}

/**
 * Observability hooks. Hooks are called synchronously and not awaited; a hook
 * that throws (or returns a promise that rejects) never breaks a request: the
 * error goes to the client's `onHookError`, if set. Every hook may be `undefined`.
 */
export interface DecisionHooks {
  onAttempt?: ((event: AttemptEvent) => void) | undefined;
  /**
   * Once per attempt that failed: in transport, with an error response, or
   * after a response arrived (a refusal without `allowRefusals`, an answer of
   * the wrong type). Each matches one `attempts` entry with an `error`.
   */
  onAttemptFailed?: ((event: AttemptFailedEvent) => void) | undefined;
  onTargetSkipped?: ((event: TargetSkippedEvent) => void) | undefined;
  onFallback?: ((event: FallbackEvent) => void) | undefined;
  /** A target answered, but the escalation policy asked the next target for a second opinion. */
  onEscalate?: ((event: EscalationEvent) => void) | undefined;
  /** A slow target got company: the next target was started in parallel. */
  onHedge?: ((event: HedgeEvent) => void) | undefined;
  onSuccess?: ((event: SuccessEvent) => void) | undefined;
  onFailure?: ((event: FailureEvent) => void) | undefined;
}

export type HookErrorHandler = (error: unknown, hook: keyof DecisionHooks) => void;

export function emit<K extends keyof DecisionHooks>(
  hooks: readonly DecisionHooks[],
  name: K,
  event: Parameters<NonNullable<DecisionHooks[K]>>[0],
  onError?: HookErrorHandler,
): void {
  // Instrumentation must never break the request path, not even through
  // the error handler, and an async hook's rejection must not go unhandled.
  const report = (error: unknown): void => {
    try {
      const returned: unknown = onError?.(error, name);
      if (isThenable(returned)) Promise.resolve(returned).then(undefined, () => {});
    } catch {
      // ignored
    }
  };
  // A snapshot: a hook that unsubscribes itself (or subscribes another) while
  // the event is emitted must not make the next hook miss it, or see it twice.
  for (const h of [...hooks]) {
    try {
      // Looked up inside the try: a getter or Proxy that throws is a hook error too.
      const fn = h[name] as ((e: typeof event) => unknown) | undefined;
      if (!fn) continue;
      const returned = fn.call(h, event);
      if (isThenable(returned)) Promise.resolve(returned).then(undefined, report);
    } catch (error) {
      report(error);
    }
  }
}

function isThenable(value: unknown): value is PromiseLike<unknown> {
  return value !== null && typeof value === 'object' && typeof (value as PromiseLike<unknown>).then === 'function';
}
