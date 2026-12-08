import { DecisionError } from '../core/errors.js';
import type { HttpResponse } from '../core/http.js';
import { firstHeader, httpError, parseDurationMs, retryAfterFromHeaders } from '../core/http.js';
import type { MediaPart } from '../types.js';
import type { KeySource, ProviderLimits } from './types.js';

// ---------------------------------------------------------------------------
// Environment & credentials
// ---------------------------------------------------------------------------

/** Reads an environment variable without assuming a Node runtime. */
export function readEnv(name: string): string | undefined {
  const proc = (globalThis as { process?: { env?: Record<string, string | undefined> } }).process;
  const value = proc?.env?.[name];
  return value === undefined || value.trim() === '' ? undefined : value.trim();
}

/**
 * Resolves the API key for a request: explicit config first, then the given
 * env vars. Returns undefined when nothing is configured.
 */
export async function resolveKey(source: KeySource | undefined, envNames: readonly string[]): Promise<string | undefined> {
  if (typeof source === 'function') {
    const value = await source();
    return value === undefined || value === '' ? undefined : value;
  }
  if (source !== undefined && source !== '') return source;
  for (const name of envNames) {
    const value = readEnv(name);
    if (value) return value;
  }
  return undefined;
}

export function missingKeyError(provider: string, model: string, envNames: readonly string[]): DecisionError {
  return new DecisionError({
    code: 'authentication',
    message: `No API key configured for provider "${provider}". Set \`apiKey\` in its config${
      envNames.length ? ` or the ${envNames.join(' / ')} environment variable` : ''
    }.`,
    provider,
    model,
  });
}

// ---------------------------------------------------------------------------
// Media encoding
// ---------------------------------------------------------------------------

const DATA_URL = /^data:([^;,]+)?(?:;[^,]*)?;base64,(.*)$/s;

/** Splits a `data:<mime>;base64,<payload>` URL. */
export function parseDataUrl(url: string): { mimeType: string | undefined; base64: string } | undefined {
  const match = DATA_URL.exec(url);
  if (!match) return undefined;
  return { mimeType: match[1], base64: match[2] ?? '' };
}

export function bytesToBase64(bytes: Uint8Array): string {
  const B = (globalThis as { Buffer?: { from(b: Uint8Array): { toString(enc: string): string } } }).Buffer;
  if (B) return B.from(bytes).toString('base64');
  let binary = '';
  const chunk = 0x8000;
  for (let i = 0; i < bytes.length; i += chunk) {
    binary += String.fromCharCode(...bytes.subarray(i, i + chunk));
  }
  return btoa(binary);
}

/**
 * Returns base64 payload + MIME type for an inline media part.
 * Accepts raw bytes, a bare base64 string, or a data URL in `data` or `url`.
 */
export function inlineMedia(part: MediaPart): { base64: string; mimeType: string | undefined } | undefined {
  if (part.data instanceof Uint8Array) return { base64: bytesToBase64(part.data), mimeType: part.mimeType };
  if (typeof part.data === 'string') {
    const parsed = parseDataUrl(part.data);
    if (parsed) return { base64: parsed.base64, mimeType: part.mimeType ?? parsed.mimeType };
    return { base64: part.data, mimeType: part.mimeType };
  }
  if (part.url) {
    const parsed = parseDataUrl(part.url);
    if (parsed) return { base64: parsed.base64, mimeType: part.mimeType ?? parsed.mimeType };
  }
  return undefined;
}

/** A `data:` URL for an inline part, or the remote URL. */
export function mediaUrl(part: MediaPart): string | undefined {
  const inline = inlineMedia(part);
  if (inline) return `data:${inline.mimeType ?? 'application/octet-stream'};base64,${inline.base64}`;
  return part.url;
}

// ---------------------------------------------------------------------------
// Error bodies
// ---------------------------------------------------------------------------

export interface ParsedErrorBody {
  message?: string;
  /** Provider-native code / type / status string. */
  providerCode?: string;
  /** Server-advised retry delay found in the body (e.g. google.rpc.RetryInfo). */
  retryAfterMs?: number;
}

/**
 * Extracts a human message and native code from the error shapes seen across
 * decision servers:
 *  - `{"error": "msg"}` (Ollama, Ollaya; optional `code`)
 *  - `{"error": {"message", "type"|"code"|"status", "details"?}}` (OpenAI, Google, llama.cpp, vLLM, OpenRouter)
 *  - `[{"error": {...}}]` (Google OpenAI-compat layer)
 *  - `{"detail": "msg" | {"message", "error_type"} | [{loc, msg}]}` (FastAPI: TypeSafe, SGLang)
 *  - `{"message": "msg"}`
 */
export function parseErrorBody(body: unknown): ParsedErrorBody {
  if (Array.isArray(body) && body.length > 0) return parseErrorBody(body[0]);
  if (typeof body === 'string') return body.trim() ? { message: body.trim().slice(0, 500) } : {};
  if (!isRecord(body)) return {};

  const out: ParsedErrorBody = {};
  const err = body['error'];
  if (typeof err === 'string') {
    out.message = err;
    if (typeof body['code'] === 'string') out.providerCode = body['code'];
  } else if (isRecord(err)) {
    if (typeof err['message'] === 'string') out.message = err['message'];
    const code = err['status'] ?? err['type'] ?? err['code'];
    if (typeof code === 'string' || typeof code === 'number') out.providerCode = String(code);
    if (typeof err['code'] === 'string' && typeof err['type'] === 'string') out.providerCode = `${err['type']}:${err['code']}`;
    const details = err['details'];
    if (Array.isArray(details)) {
      for (const d of details) {
        if (isRecord(d) && typeof d['@type'] === 'string' && d['@type'].endsWith('google.rpc.RetryInfo')) {
          const ms = parseDurationMs(d['retryDelay']);
          if (ms !== undefined) out.retryAfterMs = ms;
        }
      }
    }
  }

  const detail = body['detail'];
  if (out.message === undefined) {
    if (typeof detail === 'string') out.message = detail;
    else if (isRecord(detail)) {
      if (typeof detail['message'] === 'string') out.message = detail['message'];
      if (typeof detail['error_type'] === 'string') out.providerCode = detail['error_type'];
    } else if (Array.isArray(detail)) {
      out.message = detail
        .map((d) => {
          if (!isRecord(d)) return String(d);
          const loc = Array.isArray(d['loc']) ? d['loc'].filter((p) => p !== 'body').join('.') : '';
          return loc ? `${loc}: ${String(d['msg'])}` : String(d['msg']);
        })
        .join('; ');
      out.providerCode ??= 'validation_error';
    }
  }
  if (out.message === undefined && typeof body['message'] === 'string') out.message = body['message'];
  return out;
}

/** Turns a non-2xx response into a normalized DecisionError. */
export function errorFromResponse(
  res: HttpResponse,
  ctx: { provider: string; model: string; requestIdHeaders?: readonly string[] },
): DecisionError {
  const parsed = parseErrorBody(res.body);
  const requestId = firstHeader(res.headers, ctx.requestIdHeaders ?? ['x-request-id', 'request-id']);
  const retryAfterMs = retryAfterFromHeaders(res.headers) ?? parsed.retryAfterMs;
  return httpError(res, ctx, {
    ...(parsed.message !== undefined && { message: parsed.message }),
    ...(parsed.providerCode !== undefined && { providerCode: parsed.providerCode }),
    ...(retryAfterMs !== undefined && { retryAfterMs }),
    ...(requestId !== undefined && { requestId }),
    ...(isQuotaError(res.status, parsed) && { code: 'quota_exceeded' as const }),
  });
}

/**
 * 429s that mean "out of credit" rather than "slow down" should not be
 * retried. Only explicit signals count: OpenAI-style `insufficient_quota`.
 * (Google's ordinary per-minute 429 also mentions "billing", so free-text
 * heuristics would misclassify it; a server-advised retry delay always wins.)
 */
function isQuotaError(status: number, parsed: ParsedErrorBody): boolean {
  if (status !== 429 || parsed.retryAfterMs !== undefined) return false;
  const text = `${parsed.providerCode ?? ''} ${parsed.message ?? ''}`.toLowerCase();
  return text.includes('insufficient_quota');
}

// ---------------------------------------------------------------------------
// Response parsing helpers
// ---------------------------------------------------------------------------

export function isRecord(value: unknown): value is Record<string, unknown> {
  return typeof value === 'object' && value !== null && !Array.isArray(value);
}

export function invalidResponse(
  provider: string,
  model: string,
  message: string,
  body?: unknown,
  requestId?: string,
): DecisionError {
  return new DecisionError({
    code: 'invalid_response',
    message: `${provider}: ${message}`,
    provider,
    model,
    ...(body !== undefined && { body }),
    ...(requestId !== undefined && { requestId }),
    // A garbled answer may be transient (proxy, truncated body); allow one retry.
    retryable: true,
  });
}

/** Returns a finite number or undefined. */
export function finiteNumber(value: unknown): number | undefined {
  return typeof value === 'number' && Number.isFinite(value) ? value : undefined;
}

/** Non-negative integer token count, tolerating null/absent. */
export function tokenCount(value: unknown): number | undefined {
  return typeof value === 'number' && Number.isFinite(value) && value >= 0 ? value : undefined;
}

export function mergeLimits(base: ProviderLimits, override: Partial<ProviderLimits> | undefined): ProviderLimits {
  if (!override) return base;
  const merged: ProviderLimits = { ...base };
  for (const [k, v] of Object.entries(override)) {
    if (v !== undefined) (merged as unknown as Record<string, unknown>)[k] = v;
  }
  return merged;
}

const SAFE_ID = /^[A-Za-z0-9_-]{1,64}$/;

/**
 * Maps caller question ids to ids every wire accepts (Gemini only allows
 * `[A-Za-z0-9_-]`; hosted Ollama caps length). Safe ids are kept verbatim so
 * raw payloads stay readable; others become `q<index>` (collision-free).
 * Returns `toWire` / `fromWire` lookups.
 */
export function wireIds(ids: readonly string[]): { toWire: Map<string, string>; fromWire: Map<string, string> } {
  const toWire = new Map<string, string>();
  const fromWire = new Map<string, string>();
  const taken = new Set(ids.filter((id) => SAFE_ID.test(id)));
  let counter = 0;
  for (const id of ids) {
    let wire = id;
    if (!SAFE_ID.test(id)) {
      do wire = `q${counter++}`;
      while (taken.has(wire));
      taken.add(wire);
    }
    toWire.set(id, wire);
    fromWire.set(wire, id);
  }
  return { toWire, fromWire };
}

/** `"label: description"` when a description exists, for wires that only take strings. */
export function labelWithDescription(label: string, description: string | undefined): string {
  return description ? `${label}: ${description}` : label;
}
