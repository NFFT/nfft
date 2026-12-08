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
import { DecisionError } from '../core/errors.js';
import { firstHeader, joinUrl, sendJson } from '../core/http.js';
import type { HttpResponse } from '../core/http.js';
import type { InputPart, Usage } from '../types.js';
import {
  errorFromResponse,
  finiteNumber,
  inlineMedia,
  invalidResponse,
  isRecord,
  labelWithDescription,
  mergeLimits,
  missingKeyError,
  resolveKey,
  tokenCount,
  wireIds,
} from './shared.js';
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
  /** API version path segment for the Developer API. Default `'v1beta'` (`'v1'` has no decisions route). */
  apiVersion?: string;
  /**
   * **Experimental, unconfirmed.** Call Vertex AI instead of the Gemini
   * Developer API. The route exists (`/v1beta1/projects/{p}/locations/{l}/decisions`)
   * but Google has not confirmed that `gemini-decision-1` is served there.
   * `apiKey` and `apiVersion` are ignored in this mode; `baseUrl` overrides the host.
   */
  vertex?: {
    project: string;
    /** Default `'global'` (host `aiplatform.googleapis.com`); otherwise `{location}-aiplatform.googleapis.com`. */
    location?: string;
    /** OAuth2 access token (scope `cloud-platform`), sent as `Authorization: Bearer`. */
    accessToken: KeySource;
  };
}

const DEFAULT_BASE_URL = 'https://generativelanguage.googleapis.com';
const ENV_KEYS = ['GEMINI_API_KEY', 'GOOGLE_API_KEY'] as const;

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

/** Creates a provider for Google's Gemini Decisions API. */
export function createGeminiProvider(name: string, options: GeminiProviderOptions = {}): DecisionProvider {
  const limits = mergeLimits(BASE_LIMITS, options.limits);
  const vertex = options.vertex;

  function endpoint(): string {
    if (!vertex) {
      return joinUrl(options.baseUrl ?? DEFAULT_BASE_URL, `${options.apiVersion ?? 'v1beta'}/decisions`);
    }
    const location = vertex.location ?? 'global';
    const base =
      options.baseUrl ??
      (location === 'global' ? 'https://aiplatform.googleapis.com' : `https://${location}-aiplatform.googleapis.com`);
    return joinUrl(
      base,
      `v1beta1/projects/${encodeURIComponent(vertex.project)}/locations/${encodeURIComponent(location)}/decisions`,
    );
  }

  async function authHeaders(model: string): Promise<Record<string, string>> {
    if (vertex) {
      const token = await resolveKey(vertex.accessToken, []);
      if (token === undefined) throw missingKeyError(name, model, []);
      return { authorization: `Bearer ${token}` };
    }
    const key = await resolveKey(options.apiKey, ENV_KEYS);
    if (key === undefined) throw missingKeyError(name, model, ENV_KEYS);
    return { 'x-goog-api-key': key };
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

      const auth = await authHeaders(model);
      const res = await sendJson(
        { fetch: ctx.fetch, signal: ctx.signal, provider: name, model },
        { url: endpoint(), method: 'POST', headers: { ...options.headers, ...auth }, body },
      );
      if (res.status < 200 || res.status >= 300) throw geminiError(res, name, model);

      const requestId = firstHeader(res.headers, ['x-request-id', 'request-id']);
      const fail = (message: string) => invalidResponse(name, model, message, res.body, requestId);
      const raw = res.body;
      if (!isRecord(raw)) throw fail('response body is not a JSON object');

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

      const wireAnswers = isRecord(raw['answers']) ? raw['answers'] : {};
      const answers: Record<string, ProviderAnswer> = {};
      for (const [id, question] of request.questions) {
        const answer = wireAnswers[ids.toWire.get(id) ?? id];
        if (!isRecord(answer)) throw fail(`missing answer for question "${id}"`);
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
        return { type: 'text', text: JSON.stringify(part.data) };
      default: {
        const inline = inlineMedia(part);
        if (inline) {
          if (inline.mimeType === undefined) {
            throw invalidRequest(provider, model, `inline ${part.type} data requires a mimeType`);
          }
          return { type: part.type, data: inline.base64, mime_type: inline.mimeType };
        }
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

function invalidRequest(provider: string, model: string, message: string): DecisionError {
  return new DecisionError({ code: 'invalid_request', message: `${provider}: ${message}`, provider, model });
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
      const probabilities: Record<string, number> = {};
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
 *  - 429 carrying RetryInfo → `rate_limited`, even though Gemini's standard
 *    429 text ("…check your plan and billing details") would otherwise look
 *    like a non-retryable quota error. The server's own retry advice wins.
 */
function geminiError(res: HttpResponse, provider: string, model: string): DecisionError {
  const error = errorFromResponse(res, { provider, model });
  let code: DecisionError['code'] | undefined;
  if (res.status === 400 && errorInfoReasons(res.body).includes('API_KEY_INVALID')) code = 'authentication';
  else if (res.status === 400 && error.providerCode === 'FAILED_PRECONDITION') code = 'permission';
  else if (res.status === 429 && error.retryAfterMs !== undefined) code = 'rate_limited';
  if (code === undefined || code === error.code) return error;
  return new DecisionError({
    code,
    message: error.message,
    provider,
    model,
    body: error.body,
    ...(error.status !== undefined && { status: error.status }),
    ...(error.providerCode !== undefined && { providerCode: error.providerCode }),
    ...(error.retryAfterMs !== undefined && { retryAfterMs: error.retryAfterMs }),
    ...(error.requestId !== undefined && { requestId: error.requestId }),
  });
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
