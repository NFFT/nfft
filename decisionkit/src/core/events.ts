import type { DecisionError } from './errors.js';

/** Identifies one (provider, model) pair in a route. */
export interface TargetInfo {
  /** `"<provider>/<model>"` — stable label used in logs, events and circuit state. */
  label: string;
  provider: string;
  model: string;
}

export interface AttemptEvent {
  requestId: string;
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

export interface TargetSkippedEvent {
  requestId: string;
  target: TargetInfo;
  targetIndex: number;
  reason: DecisionError;
}

export interface FallbackEvent {
  requestId: string;
  from: TargetInfo;
  to: TargetInfo;
  error: DecisionError;
}

export interface EscalationEvent {
  requestId: string;
  from: TargetInfo;
  /** The next target that will be asked, if any remain. */
  to?: TargetInfo;
}

export interface HedgeEvent {
  requestId: string;
  /** Targets still running without an answer. */
  from: TargetInfo[];
  /** The target started in parallel. */
  to: TargetInfo;
}

export interface SuccessEvent {
  requestId: string;
  target: TargetInfo;
  attempt: number;
  targetIndex: number;
  durationMs: number;
  totalDurationMs: number;
}

export interface FailureEvent {
  requestId: string;
  error: DecisionError;
  totalDurationMs: number;
}

/**
 * Observability hooks. Hooks are called synchronously; exceptions thrown by a
 * hook are swallowed so instrumentation can never break a request.
 */
export interface DecisionHooks {
  onAttempt?(event: AttemptEvent): void;
  onAttemptFailed?(event: AttemptFailedEvent): void;
  onTargetSkipped?(event: TargetSkippedEvent): void;
  onFallback?(event: FallbackEvent): void;
  /** A target answered, but the escalation policy asked the next target for a second opinion. */
  onEscalate?(event: EscalationEvent): void;
  /** A slow target got company: the next target was started in parallel. */
  onHedge?(event: HedgeEvent): void;
  onSuccess?(event: SuccessEvent): void;
  onFailure?(event: FailureEvent): void;
}

export function emit<K extends keyof DecisionHooks>(
  hooks: readonly DecisionHooks[],
  name: K,
  event: Parameters<NonNullable<DecisionHooks[K]>>[0],
): void {
  for (const h of hooks) {
    const fn = h[name] as ((e: typeof event) => void) | undefined;
    if (!fn) continue;
    try {
      fn.call(h, event);
    } catch {
      // Instrumentation must never break the request path.
    }
  }
}
