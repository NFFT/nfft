import { DecisionError, codeForStatus, isAbortError } from './errors.js';

/** Minimal fetch signature so any WHATWG-compatible fetch can be injected. */
export type FetchLike = (input: string, init: RequestInit) => Promise<Response>;

export interface HttpRequest {
  url: string;
  method: 'GET' | 'POST';
  headers: Record<string, string>;
  /** Serialized as JSON when present. */
  body?: unknown;
}

export interface HttpResponse {
  status: number;
  headers: Headers;
  /** Parsed JSON body, or the raw text when the body is not JSON. */
  body: unknown;
}

export interface HttpContext {
  fetch: FetchLike;
  signal: AbortSignal;
  provider: string;
  model: string;
}

/**
 * Sends a JSON request. Never interprets the status code: non-2xx responses
 * are returned so adapters can parse provider-specific error bodies.
 * Network failures become `network` DecisionErrors; aborts are re-thrown
 * untouched so the router can tell caller aborts from timeouts.
 */
export async function sendJson(ctx: HttpContext, req: HttpRequest): Promise<HttpResponse> {
  const headers: Record<string, string> = { accept: 'application/json', ...lowercaseHeaders(req.headers) };
  const init: RequestInit = { method: req.method, headers, signal: ctx.signal };
  if (req.body !== undefined) {
    headers['content-type'] ??= 'application/json';
    init.body = serializeJson(req.body, ctx);
  }
  checkHeaderValues(headers, ctx);
  let response: Response;
  try {
    response = await ctx.fetch(req.url, init);
  } catch (error) {
    if (isAbortError(error) || ctx.signal.aborted) throw error;
    const described = describeFetchError(error);
    throw new DecisionError({
      code: 'network',
      // The runtime's own message may quote the URL (with credentials) again.
      message: redactUrl(`Request to ${req.url} failed: ${described}`),
      provider: ctx.provider,
      model: ctx.model,
      // A logged cause is printed too: kept unless its own text holds something to redact.
      cause: redactUrl(described) === described ? error : redactedCause(error),
    });
  }
  let text: string;
  try {
    text = await response.text();
  } catch (error) {
    if (isAbortError(error) || ctx.signal.aborted) throw error;
    throw new DecisionError({
      code: 'network',
      message: redactUrl(`Reading response body failed: ${error instanceof Error ? error.message : String(error)}`),
      status: response.status,
      provider: ctx.provider,
      model: ctx.model,
      cause: error,
    });
  }
  return { status: response.status, headers: response.headers, body: parseBody(text) };
}

/**
 * `JSON.stringify` that reports unserialisable input (BigInt, circular
 * references, a throwing `toJSON`) as a non-retryable `invalid_request`:
 * the caller's data is at fault, so retrying or falling back cannot help.
 */
export function serializeJson(value: unknown, ctx: { provider: string; model: string }): string {
  let text: string | undefined;
  try {
    text = JSON.stringify(value);
  } catch (error) {
    throw new DecisionError({
      code: 'invalid_request',
      message: `${ctx.provider}: input cannot be serialised as JSON: ${error instanceof Error ? error.message : String(error)}`,
      retryable: false,
      provider: ctx.provider,
      model: ctx.model,
      cause: error,
    });
  }
  // `undefined`, functions and symbols have no JSON form; send `null` like JSON.stringify does inside arrays.
  return text ?? 'null';
}

/** Copies headers with lower-cased names (a later spelling of the same name wins). */
export function lowercaseHeaders(headers: Readonly<Record<string, string | undefined>> | undefined): Record<string, string> {
  const out: Record<string, string> = {};
  // An undefined value (an unset env var) leaves the header out rather than sending "undefined".
  for (const [name, value] of Object.entries(headers ?? {})) if (value !== undefined) out[name.toLowerCase()] = value;
  return out;
}

function parseBody(text: string): unknown {
  if (text.length === 0) return undefined;
  try {
    return JSON.parse(text) as unknown;
  } catch {
    return text;
  }
}

/** Parses `retry-after-ms` / `retry-after` (seconds or HTTP-date) headers. */
export function retryAfterFromHeaders(headers: Headers, nowMs: number = Date.now()): number | undefined {
  // Plain decimals only: Number() would also take '0x10', '1e3' or 'Infinity'.
  const DECIMAL = /^\s*\d+(?:\.\d+)?\s*$/;
  const ms = headers.get('retry-after-ms');
  if (ms !== null && DECIMAL.test(ms)) return Number(ms);
  const raw = headers.get('retry-after');
  if (raw === null || raw.trim() === '') return undefined;
  // delay-seconds (fractions tolerated), or an HTTP-date.
  if (DECIMAL.test(raw)) return Number(raw) * 1000;
  // Numeric shapes that are not plain delay-seconds ('-5', '+5', '1e3', '0x10',
  // 'Infinity'); anything else may be a date (HTTP-date, or ISO from some gateways).
  if (/^\s*[-+]?(?:\d*\.?\d+(?:e[-+]?\d+)?|\d+\.|0x[\da-f]+|infinity)\s*$/i.test(raw)) return undefined;
  const date = Date.parse(raw);
  if (Number.isNaN(date)) return undefined;
  return Math.max(0, date - nowMs);
}

/** Parses protobuf-JSON durations such as `"13s"` or `"1.5s"`. */
export function parseDurationMs(value: unknown): number | undefined {
  if (typeof value === 'number' && Number.isFinite(value)) return value * 1000;
  if (typeof value !== 'string') return undefined;
  const match = /^\s*(\d+(?:\.\d+)?)\s*(ms|s|m)?\s*$/.exec(value);
  if (!match) return undefined;
  const n = Number(match[1]);
  switch (match[2]) {
    case 'ms':
      return n;
    case 'm':
      return n * 60_000;
    default:
      return n * 1000;
  }
}

export function firstHeader(headers: Headers, names: readonly string[]): string | undefined {
  for (const name of names) {
    const value = headers.get(name);
    if (value) return value;
  }
  return undefined;
}

/** Builds a DecisionError for a non-2xx response with sensible defaults. */
export function httpError(
  res: HttpResponse,
  ctx: { provider: string; model: string },
  details: {
    message?: string;
    providerCode?: string;
    code?: DecisionError['code'];
    retryAfterMs?: number;
    requestId?: string;
  } = {},
): DecisionError {
  const code = details.code ?? codeForStatus(res.status);
  const retryAfterMs = details.retryAfterMs ?? retryAfterFromHeaders(res.headers);
  const requestId = details.requestId ?? firstHeader(res.headers, ['x-request-id', 'request-id']);
  return new DecisionError({
    code,
    message: `${ctx.provider} responded ${res.status}: ${details.message ?? summarize(res.body)}`,
    status: res.status,
    provider: ctx.provider,
    model: ctx.model,
    ...(details.providerCode !== undefined && { providerCode: details.providerCode }),
    ...(retryAfterMs !== undefined && { retryAfterMs }),
    ...(requestId !== undefined && { requestId }),
    body: res.body,
  });
}

export function summarize(body: unknown): string {
  if (body === undefined) return '(empty body)';
  const text = typeof body === 'string' ? body : JSON.stringify(body);
  return text.length > 300 ? `${text.slice(0, 300)}…` : text;
}

/**
 * Removes credentials from URLs in a text: user:password before the host,
 * and query parameters that carry a key or token (Google's `?key=`,
 * `access_token=`, `api-key=`, signatures).
 */
export function redactUrl(text: string): string {
  return text
    // User info runs to the authority's last "@" (a password may contain one).
    .replace(/(\b[a-z][a-z0-9+.-]*:\/\/)[^\s/?#]*@/gi, '$1***@')
    .replace(/([?&;#](?:(?:[\w.-]*[_.-])?(?:key|token|secret|signature|password)|apikey|accesstoken|sig|signature|secret|password|auth)=)[^&#\s]*/gi, '$1***');
}

/** A stand-in for a fetch error whose message quoted credentials: same name and code, redacted message. */
function redactedCause(error: unknown): Error {
  const source = error instanceof Error ? error : undefined;
  const copy = new Error(redactUrl(source ? `${source.message}${describeCauseChain(source)}` : String(error)));
  copy.name = source?.name ?? 'Error';
  const code = (error as { code?: unknown } | null)?.code;
  if (code !== undefined) (copy as Error & { code?: unknown }).code = code;
  return copy;
}

function describeCauseChain(error: Error): string {
  const described = describeFetchError(error);
  return described.startsWith(error.message) ? described.slice(error.message.length) : '';
}

/**
 * `fetch` rejects a header value with a line break or a character outside
 * Latin-1 (a pasted key with a newline, say) with a TypeError that quotes the
 * value. That is a configuration mistake, not a network failure: reported
 * without the value, and not retried.
 */
function checkHeaderValues(headers: Record<string, string>, ctx: HttpContext): void {
  const Ctor = (globalThis as { Headers?: new (init: Record<string, string>) => unknown }).Headers;
  if (!Ctor) return;
  for (const [name, value] of Object.entries(headers)) {
    try {
      new Ctor({ [name]: value });
    } catch {
      throw new DecisionError({
        code: 'configuration',
        message:
          `${ctx.provider}: the value of header "${name}" is not a valid HTTP header value (line breaks and characters ` +
          `outside Latin-1 are not allowed); check the API key${name === 'authorization' || name.endsWith('key') ? '' : ' and the headers option'}`,
        provider: ctx.provider,
        model: ctx.model,
      });
    }
  }
}

/**
 * Appends a default endpoint path to a base URL. Segments the base already
 * ends with are not repeated, so a `baseUrl` copied with its endpoint
 * (`http://host:11434/v1/systemone`) or its version (`http://host/v1`) works
 * like the bare host: `/v1/systemone` is never sent twice. A `path` the user
 * gave explicitly goes through `appendPath` instead.
 */
export function joinUrl(base: string, path: string): string {
  const [root, suffix] = splitQuery(base);
  const trimmed = root.replace(/\/+$/, '');
  const tail = path.replace(/^\/+/, '');
  if (!tail) return `${trimmed}/${suffix}`;
  const baseSegments = trimmed.replace(/^[a-z][a-z0-9+.-]*:\/\/[^/]*/i, '').split('/').filter(Boolean);
  const pathSegments = tail.split('/');
  for (let k = Math.min(baseSegments.length, pathSegments.length); k > 0; k--) {
    if (baseSegments.slice(-k).join('/') === pathSegments.slice(0, k).join('/')) {
      const rest = pathSegments.slice(k).join('/');
      return `${rest ? `${trimmed}/${rest}` : trimmed}${suffix}`;
    }
  }
  return `${trimmed}/${tail}${suffix}`;
}

/**
 * Appends a path verbatim (one slash between): for an explicit `path`
 * option, which must reach gateways that map `/v1/v1/...` deliberately.
 */
export function appendPath(base: string, path: string): string {
  const [root, baseQuery] = splitQuery(base);
  const [pathRoot, pathQuery] = splitQuery(path);
  // Both may carry a query (`?api-version=…` on the base, `?tenant=7` in the
  // path): merge them into one, the path's parameters first.
  const queries = [pathQuery, baseQuery].map((q) => q.replace(/#.*$/s, '').replace(/^\?/, '')).filter(Boolean);
  const query = queries.length ? `?${queries.join('&')}` : '';
  return `${root.replace(/\/+$/, '')}/${pathRoot.replace(/^\/+/, '')}${query}`;
}

/**
 * Splits a URL into everything before its query or fragment, and the rest:
 * a `baseUrl` such as `https://gw/openai?api-version=2025-01-01` keeps its
 * query after the endpoint path instead of swallowing it.
 */
function splitQuery(url: string): [string, string] {
  const at = url.search(/[?#]/);
  return at === -1 ? [url, ''] : [url.slice(0, at), url.slice(at)];
}

/**
 * A fetch failure's message plus its root cause: Node's fetch reports every
 * connection problem as "fetch failed" and keeps ECONNREFUSED, ENOTFOUND or
 * the TLS error in `cause`.
 */
export function describeFetchError(error: unknown): string {
  const message = error instanceof Error ? error.message : String(error);
  const parts: string[] = [];
  let cause = error instanceof Error ? error.cause : undefined;
  for (let depth = 0; cause !== undefined && cause !== null && depth < 4; depth++) {
    if (typeof cause !== 'object' && typeof cause !== 'function') {
      // A primitive cause (`{ cause: 'getaddrinfo ENOTFOUND …' }`) is the text itself.
      const text = String(cause);
      if (text && !message.includes(text) && !parts.includes(text)) parts.push(text);
      break;
    }
    const c = cause as { code?: unknown; message?: unknown; cause?: unknown };
    const text = typeof c.message === 'string' && c.message ? c.message : typeof c.code === 'string' ? c.code : undefined;
    if (text && !message.includes(text) && !parts.includes(text)) parts.push(text);
    cause = c.cause;
  }
  return parts.length ? `${message} (${parts.join(': ')})` : message;
}
