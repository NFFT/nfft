import type { FetchLike } from '../../src/core/http.js';

export interface RecordedRequest {
  url: string;
  method: string;
  headers: Record<string, string>;
  /** Parsed JSON body (undefined for GET). */
  body: any;
  signal: AbortSignal | undefined;
}

export type Responder =
  | { status?: number; json?: unknown; text?: string; headers?: Record<string, string> }
  | ((req: RecordedRequest) => Response | Promise<Response> | { status?: number; json?: unknown; text?: string; headers?: Record<string, string> })
  | Error;

/**
 * A scripted fetch. Each call consumes the next responder (the last one is
 * reused when the script runs out). Every request is recorded for assertions.
 */
export function fakeFetch(...script: Responder[]): FetchLike & { calls: RecordedRequest[] } {
  const calls: RecordedRequest[] = [];
  let i = 0;
  const fn = (async (url: string, init: RequestInit) => {
    const headers: Record<string, string> = {};
    new Headers(init.headers).forEach((v, k) => (headers[k] = v));
    const req: RecordedRequest = {
      url,
      method: init.method ?? 'GET',
      headers,
      body: typeof init.body === 'string' ? JSON.parse(init.body) : undefined,
      signal: init.signal ?? undefined,
    };
    calls.push(req);
    if (init.signal?.aborted) throw init.signal.reason;
    const step = script[Math.min(i++, script.length - 1)];
    if (step === undefined) throw new Error('fakeFetch: empty script');
    if (step instanceof Error) throw step;
    const out = typeof step === 'function' ? await step(req) : step;
    if (out instanceof Response) return out;
    return jsonResponse(out.json, out.status ?? 200, out.headers, out.text);
  }) as FetchLike & { calls: RecordedRequest[] };
  fn.calls = calls;
  return fn;
}

export function jsonResponse(json: unknown, status = 200, headers: Record<string, string> = {}, text?: string): Response {
  const body = text ?? (json === undefined ? '' : JSON.stringify(json));
  return new Response(status === 204 || status === 304 ? null : body, {
    status,
    headers: { 'content-type': text !== undefined ? 'text/plain' : 'application/json', ...headers },
  });
}

/** A fetch that never resolves until its signal aborts (for timeout tests). */
export function hangingFetch(): FetchLike & { calls: RecordedRequest[] } {
  return fakeFetch(
    (req) =>
      new Promise<Response>((_, reject) => {
        const signal = req.signal;
        if (!signal) return;
        if (signal.aborted) reject(signal.reason);
        signal.addEventListener('abort', () => reject(signal.reason), { once: true });
      }),
  );
}
