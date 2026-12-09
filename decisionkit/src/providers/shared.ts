import { DecisionError, reclassify } from '../core/errors.js';
import type { HttpResponse } from '../core/http.js';
import { firstHeader, httpError, lowercaseHeaders, parseDurationMs, retryAfterFromHeaders, summarize } from '../core/http.js';
import type { MediaPart, Modality } from '../types.js';
import type { BaseProviderOptions, KeySource, ProviderLimits } from './types.js';
import { checkOptionKeys, keysOf, show, type OptionalFields } from '../core/options.js';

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

export function missingKeyError(
  provider: string,
  model: string,
  envNames: readonly string[],
  option = 'apiKey',
): DecisionError {
  return new DecisionError({
    code: 'authentication',
    message: `No API key configured for provider "${provider}". Set \`${option}\` in its config${
      envNames.length ? ` or the ${envNames.join(' / ')} environment variable` : ''
    }.`,
    provider,
    model,
  });
}

export interface AuthHeaderSpec {
  /** Header the resolved credential is sent in, e.g. `authorization` or `x-goog-api-key`. */
  header: string;
  /** Builds the header value from the key. Default: the key itself. */
  format?: (key: string) => string;
  /**
   * Caller-header names (any case) that already carry credentials. If the
   * caller sets one, its value is used as-is and the key is not resolved at
   * all (no env read, no missing-key error). Default: `[header]`.
   */
  callerAuthHeaders?: readonly string[];
  /** Explicit key (or key function); always used when given. */
  source: KeySource | undefined;
  /** Env vars read, in order, when `source` is unset. */
  envNames: readonly string[];
  /** Raise the missing-key error when no credential is available. */
  required: boolean;
  /** The config option the missing-key error tells the user to set. Default `apiKey`. */
  option?: string;
}

/**
 * Builds request headers: `base` ← resolved auth ← caller `headers`, every
 * name lower-cased so a caller value replaces ours instead of being
 * comma-joined into a duplicate (e.g. `Bearer env, Bearer custom`).
 */
export async function buildHeaders(
  ctx: { provider: string; model: string },
  base: Readonly<Record<string, string>>,
  caller: Readonly<Record<string, string | undefined>> | undefined,
  auth: AuthHeaderSpec,
): Promise<Record<string, string>> {
  const callerHeaders = lowercaseHeaders(caller);
  const authNames = (auth.callerAuthHeaders ?? [auth.header]).map((n) => n.toLowerCase());
  const headers = lowercaseHeaders(base);
  if (!authNames.some((n) => Object.hasOwn(callerHeaders, n))) {
    let key: string | undefined;
    try {
      key = await resolveKey(auth.source, auth.envNames);
    } catch (error) {
      if (error instanceof DecisionError) throw error;
      // A key function failing (a vault or token service down) is not a
      // network error of the provider: report it as what it is.
      throw new DecisionError({
        code: 'authentication',
        message: `The \`${auth.option ?? 'apiKey'}\` function of provider "${ctx.provider}" threw: ${error instanceof Error ? error.message : String(error)}`,
        provider: ctx.provider,
        model: ctx.model,
        cause: error,
      });
    }
    if (key !== undefined) headers[auth.header.toLowerCase()] = auth.format ? auth.format(key) : key;
    else if (auth.required && typeof auth.source === 'function') {
      // The environment is not consulted for a key function: don't point there.
      throw new DecisionError({
        code: 'authentication',
        message: `The \`${auth.option ?? 'apiKey'}\` function of provider "${ctx.provider}" returned no key (environment variables are not consulted when a key function is set).`,
        provider: ctx.provider,
        model: ctx.model,
      });
    } else if (auth.required) throw missingKeyError(ctx.provider, ctx.model, auth.envNames, auth.option);
  }
  return Object.assign(headers, callerHeaders);
}

// ---------------------------------------------------------------------------
// Media encoding
// ---------------------------------------------------------------------------

/** `data:<mime>[;params];base64,<payload>`; scheme, parameter and MIME type are case-insensitive. */
const DATA_URL = /^data:([^;,]+)?(?:;[^,]*)?;base64,(.*)$/is;

/** Splits a `data:<mime>;base64,<payload>` URL. The MIME type is lower-cased. */
export function parseDataUrl(url: string): { mimeType: string | undefined; base64: string } | undefined {
  const match = DATA_URL.exec(url);
  if (!match) return undefined;
  return { mimeType: match[1]?.trim().toLowerCase() || undefined, base64: match[2] ?? '' };
}

/** Detects PNG, JPEG, GIF and WebP from their magic bytes. */
export function sniffImageMime(bytes: Uint8Array): string | undefined {
  const at = (offset: number, ...sig: number[]) => sig.every((b, i) => bytes[offset + i] === b);
  if (at(0, 0x89, 0x50, 0x4e, 0x47)) return 'image/png';
  if (at(0, 0xff, 0xd8, 0xff)) return 'image/jpeg';
  if (at(0, 0x47, 0x49, 0x46, 0x38)) return 'image/gif'; // "GIF8" (GIF87a / GIF89a)
  if (at(0, 0x52, 0x49, 0x46, 0x46) && at(8, 0x57, 0x45, 0x42, 0x50)) return 'image/webp'; // "RIFF" … "WEBP"
  return undefined;
}

/** {@link sniffImageMime} on the first bytes of a base64 payload. */
function sniffBase64ImageMime(base64: string): string | undefined {
  const head = base64.replace(/\s+/g, '').slice(0, 16);
  const usable = head.slice(0, head.length - (head.length % 4));
  try {
    const binary = atob(usable.replace(/-/g, '+').replace(/_/g, '/'));
    return sniffImageMime(Uint8Array.from(binary, (c) => c.charCodeAt(0)));
  } catch {
    return undefined;
  }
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
 * The MIME type is the part's, else the data URL's, else (images only)
 * sniffed from the bytes; undefined when none of those yields one.
 */
export function inlineMedia(part: MediaPart): { base64: string; mimeType: string | undefined } | undefined {
  if (part.data instanceof Uint8Array) {
    const sniffed = part.type === 'image' ? sniffImageMime(part.data) : undefined;
    return { base64: bytesToBase64(part.data), mimeType: part.mimeType ?? sniffed };
  }
  let found: { base64: string; mimeType: string | undefined } | undefined;
  if (typeof part.data === 'string') {
    const parsed = parseDataUrl(part.data);
    found = parsed
      ? { base64: parsed.base64, mimeType: part.mimeType ?? parsed.mimeType }
      : { base64: part.data, mimeType: part.mimeType };
  } else if (part.url) {
    const parsed = parseDataUrl(part.url);
    if (parsed) found = { base64: parsed.base64, mimeType: part.mimeType ?? parsed.mimeType };
  }
  if (found && found.mimeType === undefined && part.type === 'image') found.mimeType = sniffBase64ImageMime(found.base64);
  return found;
}

/**
 * {@link inlineMedia}, but a MIME type is mandatory: throws `invalid_request`
 * when it is neither given nor detectable (rather than guessing
 * `application/octet-stream`, which servers reject or misread).
 */
export function inlineMediaWithMime(
  part: MediaPart,
  ctx: { provider: string; model: string },
): { base64: string; mimeType: string } | undefined {
  const inline = inlineMedia(part);
  if (!inline) return undefined;
  if (inline.mimeType === undefined) {
    throw invalidRequest(
      ctx.provider,
      ctx.model,
      `mimeType is required for inline media whose type cannot be detected (${part.type} part).`,
    );
  }
  return { base64: inline.base64, mimeType: inline.mimeType };
}

/** A `data:` URL for an inline part (MIME type required, see {@link inlineMediaWithMime}), or the remote URL. */
export function mediaUrl(part: MediaPart, ctx: { provider: string; model: string }): string | undefined {
  const inline = inlineMediaWithMime(part, ctx);
  if (inline) return `data:${inline.mimeType};base64,${inline.base64}`;
  return part.url;
}

export function invalidRequest(provider: string, model: string, message: string): DecisionError {
  return new DecisionError({ code: 'invalid_request', message: `${provider}: ${message}`, retryable: false, provider, model });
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
    ...(isQuotaError(res.status, parsed, retryAfterMs) && { code: 'quota_exceeded' as const }),
  });
}

/**
 * A 2xx body that carries an error object instead of answers: some gateways
 * (OpenRouter, for one) report upstream and billing failures this way. An
 * `error.code` that is an HTTP status (400-599) classifies it like that
 * response; otherwise it is a retryable `invalid_response`. Either way the
 * provider's own message is kept. Undefined when the body has no such error.
 */
export function errorInSuccessBody(
  res: HttpResponse,
  ctx: { provider: string; model: string; requestIdHeaders?: readonly string[] },
): DecisionError | undefined {
  const body = res.body;
  if (!isRecord(body)) return undefined;
  const envelope = body['error'];
  if (!isRecord(envelope) && !(typeof envelope === 'string' && envelope !== '')) return undefined;
  const code = isRecord(envelope) ? envelope['code'] : undefined;
  const status = typeof code === 'number' && Number.isInteger(code) && code >= 400 && code <= 599 ? code : undefined;
  const parsed = parseErrorBody(body);
  const error = errorFromResponse(status === undefined ? res : { ...res, status }, ctx);
  return reclassify(error, {
    message: `${ctx.provider} responded ${res.status} with an error${status === undefined ? '' : ` (code ${status})`}: ${parsed.message ?? summarize(body)}`,
    status: res.status,
    ...(status === undefined && { code: 'invalid_response' as const, retryable: true }),
  });
}

/**
 * 429s that mean "out of credit" rather than "slow down" should not be
 * retried. Only explicit signals count: OpenAI-style `insufficient_quota`.
 * (Google's ordinary per-minute 429 also mentions "billing", so free-text
 * heuristics would misclassify it; a server-advised retry delay always wins.)
 */
function isQuotaError(status: number, parsed: ParsedErrorBody, retryAfterMs: number | undefined): boolean {
  // Retry advice from the header or the body (RetryInfo) means "slow down".
  if (status !== 429 || retryAfterMs !== undefined) return false;
  const text = `${parsed.providerCode ?? ''} ${parsed.message ?? ''}`.toLowerCase();
  return text.includes('insufficient_quota');
}

// ---------------------------------------------------------------------------
// Response parsing helpers
// ---------------------------------------------------------------------------

export function isRecord(value: unknown): value is Record<string, unknown> {
  return typeof value === 'object' && value !== null && !Array.isArray(value);
}

/**
 * An answer the adapter cannot understand. `retryable` defaults to false: a
 * well-formed body with the wrong shape (unknown answer type, missing or
 * duplicate probabilities) is deterministic, so retrying the same target
 * only repeats it. Pass `retryable: true` only for transient damage, see
 * {@link isTransientBody}.
 */
export function invalidResponse(
  provider: string,
  model: string,
  message: string,
  options: { body?: unknown; requestId?: string | undefined; retryable?: boolean } = {},
): DecisionError {
  return new DecisionError({
    code: 'invalid_response',
    message: `${provider}: ${message}`,
    provider,
    model,
    ...(options.body !== undefined && { body: options.body }),
    ...(options.requestId !== undefined && { requestId: options.requestId }),
    retryable: options.retryable ?? false,
  });
}

/**
 * True when a 2xx body was empty or not parseable JSON (`sendJson` then hands
 * back the raw text): a proxy page or a truncated transfer, worth one retry.
 */
export function isTransientBody(body: unknown): boolean {
  return body === undefined || typeof body === 'string';
}

/**
 * A probability map without a prototype, so looking up an option the server
 * omitted (`"constructor"`, `"toString"`, …) yields undefined, not an
 * inherited Object member.
 */
export function probabilityMap(entries: Iterable<readonly [string, number]> = []): Record<string, number> {
  const map = Object.create(null) as Record<string, number>;
  for (const [key, value] of entries) map[key] = value;
  return map;
}

/** Returns a finite number or undefined. */
export function finiteNumber(value: unknown): number | undefined {
  return typeof value === 'number' && Number.isFinite(value) ? value : undefined;
}

/** A token count: a finite non-negative number, else (null, absent, invalid) `undefined`. */
export function tokenCount(value: unknown): number | undefined {
  return typeof value === 'number' && Number.isFinite(value) && value >= 0 ? value : undefined;
}

export function mergeLimits(base: ProviderLimits, override: OptionalFields<ProviderLimits> | undefined): ProviderLimits {
  // Always a copy: each provider owns its limits, and the defaults stay intact.
  const merged: ProviderLimits = { ...base };
  if (!override) return merged;
  for (const [k, v] of Object.entries(override)) {
    if (v !== undefined) (merged as unknown as Record<string, unknown>)[k] = v;
  }
  return merged;
}

const SAFE_ID = /^[A-Za-z0-9_-]{1,64}$/;

/**
 * Maps caller question ids to ids every wire accepts (Gemini only allows
 * `[A-Za-z0-9_-]`; hosted Ollama caps length). Safe ids are kept verbatim;
 * others are sanitised so raw payloads and server logs stay readable
 * (`topics[0]` → `topics_0`, `is.billing?` → `is_billing`), with a numeric
 * suffix against collisions, and `q<n>` only when nothing readable is left.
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
      const base = id.replace(/[^A-Za-z0-9_-]+/g, '_').replace(/^_+|_+$/g, '').slice(0, 56);
      wire = base || `q${counter++}`;
      for (let n = 2; taken.has(wire); n++) wire = base ? `${base}_${n}` : `q${counter++}`;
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

// Option keys accepted at runtime (see checkOptionKeys); keysOf keeps them in step with the types.
const BASE_OPTION_KEYS = keysOf<BaseProviderOptions>()(['baseUrl', 'apiKey', 'defaultModel', 'headers', 'limits']);
const LIMIT_KEYS = keysOf<ProviderLimits>()([
  'maxQuestions',
  'minChoiceOptions',
  'maxChoiceOptions',
  'minScoreLevels',
  'maxScoreLevels',
  'modalities',
  'mediaUrls',
  'imageMimeTypes',
]);

/** Rejects unknown keys in a provider's options (and its `limits`), naming the provider. */
export function checkProviderOptions(where: string, options: object, protocolKeys: readonly string[], ignore: readonly string[] = []): void {
  checkOptionKeys(where, options, [...BASE_OPTION_KEYS, ...protocolKeys], {
    ignore,
    advice: { model: "the provider option is `defaultModel`; a route can also name one: 'provider/model'" },
  });
  const baseUrl = (options as { baseUrl?: unknown }).baseUrl;
  if (baseUrl !== undefined && !(typeof baseUrl === 'string' && /^https?:\/\/[^/?#\s]+/i.test(baseUrl) && parses(baseUrl))) {
    throw new DecisionError({
      code: 'configuration',
      message: `${where}: baseUrl must be an http(s) URL such as "http://localhost:11434", got ${JSON.stringify(baseUrl)}`,
    });
  }
  if (typeof baseUrl === 'string' && /^[a-z]+:\/\/[^/?#]*@/i.test(baseUrl)) {
    // fetch refuses such URLs ("includes credentials"), so it could never work.
    throw new DecisionError({
      code: 'configuration',
      message: `${where}: baseUrl must not contain a user name or password (fetch refuses such URLs); send them as a header, e.g. headers: { authorization: 'Basic …' }`,
    });
  }
  checkOptionKeys(`${where}: limits`, (options as { limits?: unknown }).limits, LIMIT_KEYS);
  checkOptionValues(where, options as Record<string, unknown>);
}

/** What a protocol option must be: a primitive kind, a key source, a list of strings, or one of the listed values. */
export type OptionKind = 'string' | 'boolean' | 'key' | 'string list' | readonly string[];

/**
 * Checks protocol-specific option values (undefined means "default" and is
 * skipped): `requireApiKey: 'no'` would read as true, `compat: 'VLLM'` as the
 * default, and a numeric `path` would fail inside URL building.
 */
export function checkOptionKinds(where: string, options: object, kinds: Readonly<Record<string, OptionKind>>): void {
  const o = options as Record<string, unknown>;
  for (const [key, kind] of Object.entries(kinds)) {
    const v = o[key];
    if (v === undefined) continue;
    const ok =
      kind === 'string'
        ? typeof v === 'string'
        : kind === 'boolean'
          ? typeof v === 'boolean'
          : kind === 'key'
            ? typeof v === 'string' || typeof v === 'function'
            : kind === 'string list'
              ? Array.isArray(v) && v.every((x) => typeof x === 'string')
              : typeof v === 'string' && kind.includes(v);
    if (!ok) {
      const expected =
        kind === 'key'
          ? 'a string or a function returning one'
          : kind === 'string list'
            ? 'a list of strings'
            : kind === 'boolean'
              ? 'true or false'
              : kind === 'string'
                ? 'a string'
                : `one of ${kind.map((k) => `'${k}'`).join(', ')}`;
      throw new DecisionError({ code: 'configuration', message: `${where}: ${key} must be ${expected}, got ${show(v)}` });
    }
  }
}

const MODALITIES: readonly Modality[] = ['text', 'json', 'image', 'audio', 'video', 'document'];
const COUNT_LIMITS = ['maxQuestions', 'minChoiceOptions', 'maxChoiceOptions', 'minScoreLevels', 'maxScoreLevels'] as const;

/**
 * Values of the wrong kind would otherwise half-work through coercion (a
 * `modalities: 'text'` string passes `includes`, `maxQuestions: '5'` compares
 * as a number) or fail only at the first request.
 */
export function checkOptionValues(where: string, o: Record<string, unknown>): void {
  const bad = (what: string, value: unknown) =>
    new DecisionError({ code: 'configuration', message: `${where}: ${what}, got ${show(value)}` });
  const stringList = (v: unknown) => Array.isArray(v) && v.every((x) => typeof x === 'string');
  checkOptionKinds(where, o, { apiKey: 'key', defaultModel: 'string' });
  const headers = o['headers'];
  if (headers !== undefined && !(isRecord(headers) && Object.values(headers).every((v) => typeof v === 'string' || v === undefined))) {
    throw bad('headers must be an object of string values, e.g. { "x-tenant": "7" }', headers);
  }
  if (o['envKeys'] !== undefined && !stringList(o['envKeys'])) throw bad("envKeys must be a list of variable names, e.g. ['MY_KEY']", o['envKeys']);
  const limits = o['limits'];
  if (!isRecord(limits)) return;
  for (const key of COUNT_LIMITS) {
    const v = limits[key];
    if (v !== undefined && !(v === Infinity || (typeof v === 'number' && Number.isInteger(v) && v >= 0))) {
      throw bad(`limits.${key} must be a non-negative integer (or Infinity)`, v);
    }
  }
  const modalities = limits['modalities'];
  if (modalities !== undefined && !(stringList(modalities) && (modalities as string[]).every((m) => (MODALITIES as string[]).includes(m)))) {
    throw bad(`limits.modalities must be a list of ${MODALITIES.map((m) => `'${m}'`).join(', ')}`, modalities);
  }
  if (limits['mediaUrls'] !== undefined && typeof limits['mediaUrls'] !== 'boolean') throw bad('limits.mediaUrls must be true or false', limits['mediaUrls']);
  if (limits['imageMimeTypes'] !== undefined && !stringList(limits['imageMimeTypes'])) {
    throw bad("limits.imageMimeTypes must be a list of MIME types, e.g. ['image/png']", limits['imageMimeTypes']);
  }
}

function parses(url: string): boolean {
  try {
    new URL(url);
    return true;
  } catch {
    return false;
  }
}
