/**
 * Google Gemini Decisions API adapter (`gemini-decision-1`).
 *
 * Wire format (snake_case, HTTP-body passthrough RPC):
 *   POST {base}/v1beta/decisions  { model, input, questions: { [id]: Question } }
 *   → { answers?: { [id]: Answer }, prompt_feedback?, usage? }
 *
 * Note: the route only exists on `v1beta` (and `v1alpha`); `v1` 404s even
 * though the official SDKs default to it.
 */
import { DecisionError, reclassify } from '../core/errors.js';
import { firstHeader, joinUrl, sendJson, serializeJson } from '../core/http.js';
import type { HttpResponse } from '../core/http.js';
import type { InputPart, Usage } from '../types.js';
import {
  buildHeaders,
  errorFromResponse,
  errorInSuccessBody,
  finiteNumber,
  inlineMediaWithMime,
  invalidRequest,
  invalidResponse,
  isRecord,
  isTransientBody,
  labelWithDescription,
  mergeLimits,
  probabilityMap,
  tokenCount,
  wireIds,
  checkOptionKinds,
  checkProviderOptions,
} from './shared.js';
import { checkOptionKeys, keysOf, show } from '../core/options.js';
import type {
  BaseProviderOptions,
  DecisionProvider,
  KeySource,
  PreparedQuestion,
  PreparedRequest,
  ProviderAnswer,
  ProviderCallContext,
  ProviderLimits,
  ProviderResponse,
} from './types.js';

export interface GeminiProviderOptions extends BaseProviderOptions {
  /**
   * API version path segment for the Developer API. Default `'v1beta'` (`'v1'`
   * has no decisions route). Not appended when `baseUrl` already ends in a
   * version segment such as `/v1beta`.
   */
  apiVersion?: string | undefined;
  /**
   * **Experimental, unconfirmed.** Call Vertex AI instead of the Gemini
   * Developer API. The route exists (`/v1beta1/projects/{p}/locations/{l}/decisions`)
   * but Google has not confirmed that `gemini-decision-1` is served there.
   * `apiKey` and `apiVersion` are ignored in this mode; `baseUrl` overrides the host.
   */
  vertex?: {
    project: string;
    /**
     * Default `'global'` (host `aiplatform.googleapis.com`). The multi-regions
     * `'us'` / `'eu'` use `aiplatform.{us|eu}.rep.googleapis.com`; any other
     * location `{location}-aiplatform.googleapis.com` (as in `@google/genai`).
     */
    location?: string | undefined;
    /** OAuth2 access token (scope `cloud-platform`), sent as `Authorization: Bearer`. */
    accessToken: KeySource;
  } | undefined;
}

const DEFAULT_BASE_URL = 'https://generativelanguage.googleapis.com';
/** Same order as `@google/genai`: GOOGLE_API_KEY wins when both are set. */
const ENV_KEYS = ['GOOGLE_API_KEY', 'GEMINI_API_KEY'] as const;
/** Caller headers that already authenticate a Google request (API key or OAuth token). */
const AUTH_HEADERS = ['x-goog-api-key', 'authorization'] as const;
/** A trailing path segment that is an API version (`v1`, `v1beta`, `v1alpha2`, …). */
const VERSION_SEGMENT = /\/v\d+(?:(?:alpha|beta)\d*)?\/*$/i;

const BASE_LIMITS: ProviderLimits = {
  maxQuestions: 1000,
  minChoiceOptions: 2,
  maxChoiceOptions: 255,
  minScoreLevels: 2,
  maxScoreLevels: 255,
  modalities: ['text', 'json', 'image', 'audio', 'video', 'document'],
  mediaUrls: true,
};

const WIRE_TYPE = { boolean: 'noul', choice: 'choice', score: 'score' } as const;

const GEMINI_KEYS = keysOf<Omit<GeminiProviderOptions, keyof BaseProviderOptions>>()(['apiVersion', 'vertex']);
const VERTEX_KEYS = keysOf<NonNullable<GeminiProviderOptions['vertex']>>()(['project', 'location', 'accessToken']);

/** Creates a provider for Google's Gemini Decisions API. */
export function createGeminiProvider(name: string, options: GeminiProviderOptions = {}): DecisionProvider {
  checkProviderOptions(`provider "${name}" (gemini)`, options, GEMINI_KEYS);
  checkOptionKinds(`provider "${name}" (gemini)`, options, { apiVersion: 'string' });
  if (options.vertex !== undefined && !isRecord(options.vertex)) {
    throw new DecisionError({
      code: 'configuration',
      message: `provider "${name}" (gemini): vertex must be { project, location?, accessToken }, got ${show(options.vertex)}`,
    });
  }
  checkOptionKeys(`provider "${name}": vertex`, options.vertex, VERTEX_KEYS);
  if (options.vertex) {
    checkOptionKinds(`provider "${name}" (gemini): vertex`, options.vertex, { project: 'string', location: 'string', accessToken: 'key' });
    if (!options.vertex.project) {
      throw new DecisionError({ code: 'configuration', message: `provider "${name}" (gemini): vertex.project is required` });
    }
    if (options.vertex.accessToken === undefined) {
      throw new DecisionError({
        code: 'configuration',
        message: `provider "${name}" (gemini): vertex.accessToken is required (a token, or a function returning a fresh one)`,
      });
    }
  }
  const limits = mergeLimits(BASE_LIMITS, options.limits);
  const vertex = options.vertex;

  /** Joins `{version}/{path}` to the base, unless the base already ends in a version segment. */
  function versioned(base: string, version: string, path: string): string {
    // The version check ignores a query (`…/v1beta?tenant=7`), as joinUrl does.
    return VERSION_SEGMENT.test(base.replace(/[?#].*$/s, '')) ? joinUrl(base, path) : joinUrl(base, `${version}/${path}`);
  }

  function endpoint(): string {
    if (!vertex) return versioned(options.baseUrl ?? DEFAULT_BASE_URL, options.apiVersion ?? 'v1beta', 'decisions');
    const location = vertex.location ?? 'global';
    return versioned(
      options.baseUrl ?? vertexHost(location),
      'v1beta1',
      `projects/${encodeURIComponent(vertex.project)}/locations/${encodeURIComponent(location)}/decisions`,
    );
  }

  function headers(model: string): Promise<Record<string, string>> {
    const ctx = { provider: name, model };
    if (vertex) {
      return buildHeaders(ctx, {}, options.headers, {
        header: 'authorization',
        format: (token) => `Bearer ${token}`,
        callerAuthHeaders: AUTH_HEADERS,
        source: vertex.accessToken,
        envNames: [],
        required: true,
        option: 'vertex.accessToken',
      });
    }
    return buildHeaders(ctx, {}, options.headers, {
      header: 'x-goog-api-key',
      callerAuthHeaders: AUTH_HEADERS,
      source: options.apiKey,
      envNames: ENV_KEYS,
      required: true,
    });
  }

  return {
    name,
    protocol: 'gemini',
    defaultModel: options.defaultModel ?? 'gemini-decision-1',
    limits: () => limits,

    async decide(request: PreparedRequest, ctx: ProviderCallContext): Promise<ProviderResponse> {
      const model = ctx.model;
      const ids = wireIds(request.questions.map(([id]) => id));
      const questions: Record<string, unknown> = {};
      for (const [id, question] of request.questions) {
        questions[ids.toWire.get(id) ?? id] = encodeQuestion(question);
      }
      const body = { model, input: encodeInput(request.input, name, model), questions };

      const res = await sendJson(
        { fetch: ctx.fetch, signal: ctx.signal, provider: name, model },
        { url: endpoint(), method: 'POST', headers: await headers(model), body },
      );
      if (res.status < 200 || res.status >= 300) throw geminiError(res, name, model);

      const requestId = firstHeader(res.headers, ['x-request-id', 'request-id']);
      const fail = (message: string) => invalidResponse(name, model, message, { body: res.body, requestId });
      // Missing answers are retried like in the client's own completeness check:
      // usually a truncated or interrupted generation, not a deterministic shape error.
      const missing = (message: string) => invalidResponse(name, model, message, { body: res.body, requestId, retryable: true });
      const raw = res.body;
      if (!isRecord(raw)) {
        throw invalidResponse(name, model, 'response body is not a JSON object', {
          body: raw,
          requestId,
          retryable: isTransientBody(raw),
        });
      }

      const feedback = raw['prompt_feedback'];
      if (isRecord(feedback) && typeof feedback['block_reason'] === 'string' && feedback['block_reason'] !== '') {
        const detail = typeof feedback['block_reason_message'] === 'string' ? `: ${feedback['block_reason_message']}` : '';
        throw new DecisionError({
          code: 'content_blocked',
          message: `${name}: input blocked (${feedback['block_reason']})${detail}`,
          retryable: false,
          provider: name,
          model,
          providerCode: feedback['block_reason'],
          body: raw,
          ...(requestId !== undefined && { requestId }),
        });
      }

      if (!isRecord(raw['answers'])) {
        const enveloped = errorInSuccessBody(res, { provider: name, model });
        if (enveloped) throw enveloped;
      }
      const wireAnswers = isRecord(raw['answers']) ? raw['answers'] : {};
      const answers: Record<string, ProviderAnswer> = {};
      for (const [id, question] of request.questions) {
        const wireId = ids.toWire.get(id) ?? id;
        const answer = Object.hasOwn(wireAnswers, wireId) ? wireAnswers[wireId] : undefined;
        if (answer === undefined) throw missing(`missing answer for question "${id}"`);
        if (!isRecord(answer)) throw fail(`answer for question "${id}" is not an object`);
        answers[id] = decodeAnswer(answer, question, id, fail);
      }

      const usage = decodeUsage(raw['usage']);
      return {
        answers,
        raw,
        ...(usage !== undefined && { usage }),
        ...(requestId !== undefined && { requestId }),
      };
    },
  };
}

/** Vertex AI host for a location, following `@google/genai`. */
function vertexHost(location: string): string {
  if (location === 'global') return 'https://aiplatform.googleapis.com';
  if (location === 'us' || location === 'eu') return `https://aiplatform.${location}.rep.googleapis.com`;
  return `https://${location}-aiplatform.googleapis.com`;
}

// ---------------------------------------------------------------------------
// Request encoding
// ---------------------------------------------------------------------------

/** A lone text part is sent as a plain string; anything else as typed content blocks. */
function encodeInput(input: readonly InputPart[], provider: string, model: string): unknown {
  const [first] = input;
  if (input.length === 1 && first?.type === 'text') return first.text;
  return input.map((part): Record<string, unknown> => {
    switch (part.type) {
      case 'text':
        return { type: 'text', text: part.text };
      case 'json':
        return { type: 'text', text: serializeJson(part.data, { provider, model }) };
      default: {
        const inline = inlineMediaWithMime(part, { provider, model });
        if (inline) return { type: part.type, data: inline.base64, mime_type: inline.mimeType };
        if (part.url === undefined) {
          throw invalidRequest(provider, model, `${part.type} part needs either data or url`);
        }
        return { type: part.type, uri: part.url, ...(part.mimeType !== undefined && { mime_type: part.mimeType }) };
      }
    }
  });
}

function encodeQuestion(q: PreparedQuestion): Record<string, unknown> {
  switch (q.type) {
    case 'boolean': {
      const criteria = {
        ...(q.trueDescription ? { true_description: q.trueDescription } : {}),
        ...(q.falseDescription ? { false_description: q.falseDescription } : {}),
      };
      return {
        type: 'noul',
        instructions: q.instructions,
        ...(Object.keys(criteria).length > 0 && { criteria }),
      };
    }
    case 'choice':
      return {
        type: 'choice',
        instructions: q.instructions,
        criteria: Object.fromEntries(q.options.map((o) => [o.value, o.description ?? ''])),
      };
    case 'score':
      return {
        type: 'score',
        instructions: q.instructions,
        criteria: q.levels.map((l) => labelWithDescription(l.label, l.description)),
      };
  }
}

// ---------------------------------------------------------------------------
// Response decoding
// ---------------------------------------------------------------------------

function decodeAnswer(
  answer: Record<string, unknown>,
  question: PreparedQuestion,
  id: string,
  fail: (message: string) => DecisionError,
): ProviderAnswer {
  const expected = WIRE_TYPE[question.type];
  if (answer['type'] !== expected) {
    throw fail(`answer for "${id}" has type ${JSON.stringify(answer['type'])}, expected "${expected}"`);
  }
  const confidence = finiteNumber(answer['confidence']);
  const extra = confidence !== undefined ? { providerConfidence: confidence } : {};

  switch (question.type) {
    case 'boolean': {
      const probability = finiteNumber(answer['noul']);
      if (probability === undefined) throw fail(`answer for "${id}" has no finite "noul" probability`);
      return { type: 'boolean', probability, ...extra };
    }
    case 'choice': {
      const probs = answer['probabilities'];
      if (!isRecord(probs)) throw fail(`answer for "${id}" has no probabilities`);
      const probabilities = probabilityMap();
      for (const [option, value] of Object.entries(probs)) {
        const p = finiteNumber(value);
        if (p === undefined) throw fail(`answer for "${id}" has a non-finite probability for "${option}"`);
        probabilities[option] = p;
      }
      const choice = answer['choice'];
      return { type: 'choice', probabilities, ...(typeof choice === 'string' && { choice }), ...extra };
    }
    case 'score': {
      // Wire shape is `{ "0": p0, "1": p1, ... }`; place each entry by its index.
      const probs = answer['probabilities'];
      if (!isRecord(probs) && !Array.isArray(probs)) throw fail(`answer for "${id}" has no probabilities`);
      const probabilities = new Array<number>(question.levels.length).fill(0);
      for (const [key, value] of Object.entries(probs)) {
        const index = Number(key);
        if (!/^\d+$/.test(key) || index >= probabilities.length) {
          throw fail(`answer for "${id}" has an unknown score level "${key}"`);
        }
        const p = finiteNumber(value);
        if (p === undefined) throw fail(`answer for "${id}" has a non-finite probability for level ${key}`);
        probabilities[index] = p;
      }
      const score = finiteNumber(answer['score']);
      return { type: 'score', probabilities, ...(score !== undefined && { score }), ...extra };
    }
  }
}

function decodeUsage(value: unknown): Usage | undefined {
  if (!isRecord(value)) return undefined;
  const inputTokens = tokenCount(value['total_input_tokens']);
  const outputTokens = tokenCount(value['total_output_tokens']);
  const totalTokens = tokenCount(value['total_tokens']);
  const usage: Usage = {
    ...(inputTokens !== undefined && { inputTokens }),
    ...(outputTokens !== undefined && { outputTokens }),
    ...(totalTokens !== undefined && { totalTokens }),
  };
  return Object.keys(usage).length > 0 ? usage : undefined;
}

// ---------------------------------------------------------------------------
// Errors
// ---------------------------------------------------------------------------

/**
 * Normalizes a Google `google.rpc.Status` error, refining the status-based
 * code where Google's choice of HTTP status is misleading:
 *  - 400 with ErrorInfo reason `API_KEY_INVALID` → `authentication` (Google
 *    reports bad keys as INVALID_ARGUMENT).
 *  - 400 `FAILED_PRECONDITION` → `permission` (unsupported user location, or
 *    free tier unavailable without billing: an account/region problem that
 *    no change to the request fixes, but another provider might).
 *  - 400 naming a safety block → `content_blocked` (see {@link SAFETY_BLOCK}).
 */
function geminiError(res: HttpResponse, provider: string, model: string): DecisionError {
  const error = errorFromResponse(res, { provider, model });
  let code: DecisionError['code'] | undefined;
  if (res.status === 400 && errorInfoReasons(res.body).includes('API_KEY_INVALID')) code = 'authentication';
  else if (res.status === 400 && error.providerCode === 'FAILED_PRECONDITION') code = 'permission';
  else if (res.status === 400 && namesSafetyBlock(error, res.body)) code = 'content_blocked';
  return code === undefined || code === error.code ? error : reclassify(error, { code });
}

/**
 * HEURISTIC. Whether a block surfaces as a 200 with `prompt_feedback` or as an
 * HTTP 400 is unsettled (gateway docs report 400s with codes such as
 * `prohibited_content`), and Google documents no error reason for it. So a 400
 * counts as a safety block when its message, status or ErrorInfo reason
 * contains a BlockReason name or "block_reason"/"BlockReason". Whole words
 * only, so field names like `safety_settings` do not match.
 */
const SAFETY_BLOCK = /\b(?:prohibited_content|image_safety|safety|blocklist|block_?reason)\b/i;

function namesSafetyBlock(error: DecisionError, body: unknown): boolean {
  const text = [error.providerCode ?? '', ...errorInfoReasons(body), errorMessage(body)].join(' ');
  return SAFETY_BLOCK.test(text);
}

/** The raw `error.message` (the normalized DecisionError message also holds a prefix). */
function errorMessage(body: unknown): string {
  const root = Array.isArray(body) ? body[0] : body;
  const error = isRecord(root) ? root['error'] : undefined;
  return isRecord(error) && typeof error['message'] === 'string' ? error['message'] : '';
}

/** `reason`s of every `google.rpc.ErrorInfo` detail (tolerating array-wrapped bodies). */
function errorInfoReasons(body: unknown): string[] {
  const root = Array.isArray(body) ? body[0] : body;
  const error = isRecord(root) ? root['error'] : undefined;
  const details = isRecord(error) && Array.isArray(error['details']) ? error['details'] : [];
  return details.flatMap((d) =>
    isRecord(d) &&
    typeof d['@type'] === 'string' &&
    d['@type'].endsWith('google.rpc.ErrorInfo') &&
    typeof d['reason'] === 'string'
      ? [d['reason']]
      : [],
  );
}
