/**
 * Normalized error model.
 *
 * Every failure surfaced by the library is a {@link DecisionError} carrying a
 * stable {@link DecisionErrorCode}. Provider adapters translate their native
 * error payloads into these codes, so routing policy (retry / fall back /
 * give up) can be expressed once, provider-independently.
 */

export type DecisionErrorCode =
  /** Credentials missing, malformed or rejected (HTTP 401). */
  | 'authentication'
  /** Credentials valid but not allowed to use this model/feature (HTTP 403). */
  | 'permission'
  /** The request is malformed or violates a provider limit (HTTP 400/422). */
  | 'invalid_request'
  /** Unknown model or endpoint (HTTP 404). */
  | 'not_found'
  /** Too many requests; usually carries `retryAfterMs` (HTTP 429). */
  | 'rate_limited'
  /** Billing / quota exhausted; retrying soon will not help. */
  | 'quota_exceeded'
  /** Provider is temporarily overloaded (HTTP 503/529). */
  | 'overloaded'
  /** Provider-side failure (HTTP 5xx). */
  | 'server'
  /** The attempt or the whole call exceeded its time budget. */
  | 'timeout'
  /** The request never produced an HTTP response (DNS, TCP, TLS, reset). */
  | 'network'
  /** The caller aborted via AbortSignal. Never retried, never falls back. */
  | 'aborted'
  /** The target cannot serve this request (modality, question type, limits). */
  | 'unsupported'
  /** The provider answered, but the payload could not be understood. */
  | 'invalid_response'
  /** The provider refused to answer for safety/policy reasons. */
  | 'content_blocked'
  /** The target's circuit breaker is open; it was skipped without a call. */
  | 'circuit_open'
  /** The target (or its provider) was switched off with `disable()`; it was skipped without a call. */
  | 'disabled'
  /** The library was configured incorrectly. */
  | 'configuration'
  /** Every target in the route failed; see `attempts`. */
  | 'all_targets_failed';

/** Codes that are worth retrying against the *same* target. */
export const RETRYABLE_CODES: ReadonlySet<DecisionErrorCode> = new Set<DecisionErrorCode>([
  'rate_limited',
  'overloaded',
  'server',
  'timeout',
  'network',
]);

export interface DecisionErrorOptions {
  code: DecisionErrorCode;
  message: string;
  /** Override the default retryability derived from `code`. */
  retryable?: boolean;
  status?: number;
  provider?: string;
  model?: string;
  /** Server-advised delay before retrying, in milliseconds. */
  retryAfterMs?: number;
  /** Provider request id, when one was returned (useful for support tickets). */
  requestId?: string;
  /** The provider's native error code/type string, verbatim. */
  providerCode?: string;
  /** Parsed (or raw text) error body, for debugging. */
  body?: unknown;
  cause?: unknown;
}

export class DecisionError extends Error {
  override readonly name: string = 'DecisionError';
  readonly code: DecisionErrorCode;
  readonly retryable: boolean;
  readonly status: number | undefined;
  readonly provider: string | undefined;
  readonly model: string | undefined;
  readonly retryAfterMs: number | undefined;
  readonly requestId: string | undefined;
  readonly providerCode: string | undefined;
  readonly body: unknown;
  /**
   * For errors thrown by `client.decide()`: every attempt made before giving
   * up (including skipped targets). Empty for errors raised by adapters.
   */
  attempts: readonly AttemptRecord[] = [];

  constructor(options: DecisionErrorOptions) {
    super(options.message, options.cause === undefined ? undefined : { cause: options.cause });
    this.code = options.code;
    this.retryable = options.retryable ?? RETRYABLE_CODES.has(options.code);
    this.status = options.status;
    this.provider = options.provider;
    this.model = options.model;
    this.retryAfterMs = options.retryAfterMs;
    this.requestId = options.requestId;
    this.providerCode = options.providerCode;
    this.body = options.body;
  }

  /** A compact, log-friendly JSON representation (no raw bodies). */
  toJSON(): Record<string, unknown> {
    return {
      name: this.name,
      code: this.code,
      message: this.message,
      retryable: this.retryable,
      status: this.status,
      provider: this.provider,
      model: this.model,
      retryAfterMs: this.retryAfterMs,
      requestId: this.requestId,
      providerCode: this.providerCode,
      // Flattened: the recorded errors may include this one (no cycles in logs).
      ...(this.attempts.length > 0 && {
        attempts: this.attempts.map(({ error, ...rest }) => ({
          ...rest,
          ...(error && { error: { code: error.code, message: error.message } }),
        })),
      }),
    };
  }
}

/** One attempt against one target, as recorded by the router. */
export interface AttemptRecord {
  /** Target label, e.g. `"gemini/gemini-decision-1"`. */
  target: string;
  provider: string;
  model: string;
  /** 1-based attempt number against this target. */
  attempt: number;
  durationMs: number;
  /** Present when the attempt failed (or was skipped). */
  error?: DecisionError;
  /** True when the target was skipped without making a request. */
  skipped?: boolean;
  /** True when the target answered but the escalation policy asked for a second opinion. */
  escalated?: boolean;
  /** 0-based chunk index when the questions were split across several requests. */
  chunk?: number;
}

export class AllTargetsFailedError extends DecisionError {
  override readonly name: string = 'AllTargetsFailedError';

  constructor(attempts: readonly AttemptRecord[], message?: string) {
    const last = mostRelevant(attempts);
    super({
      code: 'all_targets_failed',
      message:
        message ??
        `All targets failed: ${attempts
          .map((a) => `${a.target}#${a.attempt} ${a.error ? `${a.error.code}: ${a.error.message}` : 'ok'}`)
          .join('; ')}`,
      retryable: false,
      cause: last,
    });
    this.attempts = attempts;
  }

  /**
   * The error of the most recent attempt that reached a provider (skips for
   * disabled targets or open circuits only when nothing was tried). Check
   * its `code` for e.g. `content_blocked` or `authentication`.
   */
  get lastError(): DecisionError | undefined {
    return mostRelevant(this.attempts);
  }

  /** Whether any attempt failed with `code`. */
  hasCode(code: DecisionErrorCode): boolean {
    return this.attempts.some((a) => a.error?.code === code);
  }
}

/** The latest real failure: not a skip, and not a cancellation caused by another failure. */
function mostRelevant(attempts: readonly AttemptRecord[]): DecisionError | undefined {
  const failed = [...attempts].reverse().filter((a) => a.error);
  return (
    failed.find((a) => !a.skipped && a.error!.code !== 'aborted') ??
    failed.find((a) => !a.skipped) ??
    failed[0]
  )?.error;
}

/**
 * A copy of `error` with a different `code` and/or `retryable`, keeping every
 * other field (status, ids, body, cause, retry advice). Changing only the code
 * re-derives `retryable` from it.
 */
export function reclassify(
  error: DecisionError,
  change: { code?: DecisionErrorCode; retryable?: boolean; message?: string; status?: number },
): DecisionError {
  const code = change.code ?? error.code;
  const status = change.status ?? error.status;
  return new DecisionError({
    code,
    message: change.message ?? error.message,
    retryable: change.retryable ?? (change.code === undefined ? error.retryable : RETRYABLE_CODES.has(code)),
    ...(status !== undefined && { status }),
    ...(error.provider !== undefined && { provider: error.provider }),
    ...(error.model !== undefined && { model: error.model }),
    ...(error.retryAfterMs !== undefined && { retryAfterMs: error.retryAfterMs }),
    ...(error.requestId !== undefined && { requestId: error.requestId }),
    ...(error.providerCode !== undefined && { providerCode: error.providerCode }),
    ...(error.body !== undefined && { body: error.body }),
    ...(error.cause !== undefined && { cause: error.cause }),
  });
}

export function isDecisionError(value: unknown): value is DecisionError {
  return value instanceof DecisionError;
}

/** Every error code, for validating codes given by name (fallbackOn, mock failures). */
export const ERROR_CODES: readonly string[] = Object.keys({
  authentication: 0,
  permission: 0,
  invalid_request: 0,
  not_found: 0,
  rate_limited: 0,
  quota_exceeded: 0,
  overloaded: 0,
  server: 0,
  timeout: 0,
  network: 0,
  aborted: 0,
  unsupported: 0,
  invalid_response: 0,
  content_blocked: 0,
  circuit_open: 0,
  disabled: 0,
  configuration: 0,
  all_targets_failed: 0,
} satisfies Record<DecisionErrorCode, 0>);

/** Maps an HTTP status code to the closest normalized error code. */
export function codeForStatus(status: number): DecisionErrorCode {
  if (status === 400 || status === 413 || status === 422) return 'invalid_request';
  if (status === 401) return 'authentication';
  if (status === 402) return 'quota_exceeded';
  if (status === 403) return 'permission';
  if (status === 404) return 'not_found';
  if (status === 408 || status === 504) return 'timeout';
  if (status === 409) return 'server';
  if (status === 429) return 'rate_limited';
  if (status === 503 || status === 529) return 'overloaded';
  // Not Implemented: the server cannot serve this request at all (e.g. a local
  // server whose loaded model is not a decision model); retrying cannot help.
  if (status === 501) return 'unsupported';
  if (status >= 500) return 'server';
  return 'invalid_request';
}

/** Converts any thrown value into a DecisionError (never throws). */
export function toDecisionError(
  value: unknown,
  context: { provider?: string; model?: string } = {},
): DecisionError {
  if (value instanceof DecisionError) return value;
  if (isAbortError(value)) {
    return new DecisionError({ code: 'aborted', message: 'The operation was aborted', ...context, cause: value });
  }
  const message = value instanceof Error ? value.message : String(value);
  return new DecisionError({ code: 'network', message, ...context, cause: value });
}

export function isAbortError(value: unknown): boolean {
  return (
    typeof value === 'object' &&
    value !== null &&
    'name' in value &&
    ((value as { name: unknown }).name === 'AbortError' || (value as { name: unknown }).name === 'TimeoutError')
  );
}
