/**
 * OpenAI Decisions API adapter (`POST /v1/decisions`).
 *
 * Also serves OpenAI-compatible servers (vLLM, LM Studio, gateways) via
 * `baseUrl` + `requireApiKey: false`. The request schema is closed
 * (`additionalProperties: false`; vLLM forbids extras too), so only fields
 * the spec defines are ever sent, and optional ones only when configured.
 */
import { DecisionError } from '../core/errors.js';
import { firstHeader, joinUrl, sendJson } from '../core/http.js';
import type { InputPart, LevelSpec, Usage } from '../types.js';
import {
  errorFromResponse,
  finiteNumber,
  invalidResponse,
  isRecord,
  mediaUrl,
  mergeLimits,
  missingKeyError,
  resolveKey,
  tokenCount,
} from './shared.js';
import type {
  BaseProviderOptions,
  DecisionProvider,
  PreparedQuestion,
  PreparedRequest,
  ProviderAnswer,
  ProviderCallContext,
  ProviderLimits,
  ProviderResponse,
} from './types.js';

export interface OpenAIProviderOptions extends BaseProviderOptions {
  /** Sent as `OpenAI-Organization`. */
  organization?: string;
  /** Sent as `OpenAI-Project`. */
  project?: string;
  /** Endpoint path joined to `baseUrl`. Default `/decisions`. */
  path?: string;
  /**
   * Whether a key is mandatory (default true). Set false for keyless local
   * OpenAI-compatible servers: no `Authorization` header is sent unless
   * `apiKey` is given, and `OPENAI_API_KEY` is *not* read, so a real OpenAI
   * key never leaks to a third-party endpoint.
   */
  requireApiKey?: boolean;
  /** Opaque end-user id (`safety_identifier`, ≤128 chars). */
  safetyIdentifier?: string;
  /** Prompt-cache partition key (`prompt_cache_key`, ≤64 chars). */
  promptCacheKey?: string;
}

const DEFAULT_BASE_URL = 'https://api.openai.com/v1';
const DEFAULT_PATH = '/decisions';
const DEFAULT_MODEL = 'gpt-6-luna';
const ENV_KEYS = ['OPENAI_API_KEY'] as const;

const DEFAULT_LIMITS: ProviderLimits = {
  maxQuestions: 400,
  minChoiceOptions: 2,
  maxChoiceOptions: 255,
  minScoreLevels: 2,
  maxScoreLevels: 10,
  modalities: ['text', 'json', 'image'],
  mediaUrls: true,
};

/** Creates a provider speaking the OpenAI Decisions wire protocol. */
export function createOpenAIProvider(name: string, options: OpenAIProviderOptions = {}): DecisionProvider {
  const limits = mergeLimits(DEFAULT_LIMITS, options.limits);
  const url = joinUrl(options.baseUrl ?? DEFAULT_BASE_URL, options.path ?? DEFAULT_PATH);
  const requireApiKey = options.requireApiKey ?? true;

  return {
    name,
    protocol: 'openai',
    defaultModel: options.defaultModel ?? DEFAULT_MODEL,
    limits: () => limits,

    async decide(request: PreparedRequest, ctx: ProviderCallContext): Promise<ProviderResponse> {
      const model = ctx.model;
      const apiKey = await resolveKey(options.apiKey, requireApiKey ? ENV_KEYS : []);
      if (apiKey === undefined && requireApiKey) throw missingKeyError(name, model, ENV_KEYS);

      const warnings: string[] = [];
      const body: Record<string, unknown> = {
        model,
        input: encodeInput(request.input, warnings, name, model),
        questions: request.questions.map(([id, q]) => encodeQuestion(id, q)),
      };
      if (options.safetyIdentifier !== undefined) body['safety_identifier'] = options.safetyIdentifier;
      if (options.promptCacheKey !== undefined) body['prompt_cache_key'] = options.promptCacheKey;

      const headers: Record<string, string> = {};
      if (apiKey !== undefined) headers['authorization'] = `Bearer ${apiKey}`;
      if (options.organization !== undefined) headers['openai-organization'] = options.organization;
      if (options.project !== undefined) headers['openai-project'] = options.project;
      // Caller headers win (lower-cased so they replace ours instead of being comma-joined).
      for (const [key, value] of Object.entries(options.headers ?? {})) headers[key.toLowerCase()] = value;

      const res = await sendJson(
        { fetch: ctx.fetch, signal: ctx.signal, provider: name, model },
        { url, method: 'POST', headers, body },
      );
      const requestId = firstHeader(res.headers, ['x-request-id']);
      if (res.status < 200 || res.status >= 300) {
        throw applyShouldRetry(errorFromResponse(res, { provider: name, model }), res.headers.get('x-should-retry'));
      }

      const fail = (message: string) => invalidResponse(name, model, message, res.body, requestId);
      if (!isRecord(res.body)) throw fail('response body is not a JSON object');
      const answers = res.body['answers'];
      if (!Array.isArray(answers)) throw fail('response has no `answers` array');

      const ids = request.questions.map(([id]) => id);
      const matched = matchAnswers(ids, answers);
      const out: Record<string, ProviderAnswer> = {};
      for (const [i, [id, question]] of request.questions.entries()) {
        const answer = matched[i];
        if (answer === undefined) throw fail(`no answer for question "${id}"`);
        out[id] = decodeAnswer(answer, question, (msg) => fail(`question "${id}": ${msg}`));
      }

      const response: ProviderResponse = { answers: out, raw: res.body };
      const reportedModel = res.body['model'];
      if (typeof reportedModel === 'string' && reportedModel !== '') response.model = reportedModel;
      const usage = decodeUsage(res.body['usage']);
      if (usage) response.usage = usage;
      if (requestId !== undefined) response.requestId = requestId;
      if (warnings.length > 0) response.warnings = warnings;
      return response;
    },
  };
}

// ---------------------------------------------------------------------------
// Request encoding
// ---------------------------------------------------------------------------

/** A single text part becomes the plain-string shorthand; anything else one user message. */
function encodeInput(input: readonly InputPart[], warnings: string[], provider: string, model: string): unknown {
  const [only] = input;
  if (input.length === 1 && only?.type === 'text') return only.text;
  return [{ type: 'message', role: 'user', content: input.map((part) => encodePart(part, warnings, provider, model)) }];
}

function encodePart(part: InputPart, warnings: string[], provider: string, model: string): Record<string, unknown> {
  switch (part.type) {
    case 'text':
      return { type: 'input_text', text: part.text };
    case 'json':
      if (isJsonObject(part.data) || (Array.isArray(part.data) && part.data.every(isJsonObject))) {
        return { type: 'input_json', data: part.data };
      }
      warnings.push('input_json only accepts an object or an array of objects; sent JSON input as text.');
      return { type: 'input_text', text: JSON.stringify(part.data) ?? 'null' };
    case 'image': {
      const url = mediaUrl(part);
      if (url === undefined || !/^(data:|https?:\/\/)/i.test(url)) {
        throw new DecisionError({
          code: 'unsupported',
          message: `${provider}: images must be inline data or an http(s) URL.`,
          provider,
          model,
        });
      }
      return { type: 'input_image', image_url: url };
    }
    default:
      throw new DecisionError({
        code: 'unsupported',
        message: `${provider}: ${part.type} input is not supported.`,
        provider,
        model,
      });
  }
}

/** True for `{...}` literals (not Dates, Maps, class instances). */
function isJsonObject(value: unknown): value is Record<string, unknown> {
  if (!isRecord(value)) return false;
  const proto = Object.getPrototypeOf(value) as unknown;
  return proto === Object.prototype || proto === null;
}

/** A boolean with a true/false rubric is asked as a typed true/false choice so the rubric reaches the model. */
function isRubricBoolean(q: PreparedQuestion): boolean {
  return q.type === 'boolean' && (q.trueDescription !== undefined || q.falseDescription !== undefined);
}

function encodeQuestion(name: string, q: PreparedQuestion): Record<string, unknown> {
  switch (q.type) {
    case 'boolean':
      if (!isRubricBoolean(q)) return { type: 'predicate', name, instructions: q.instructions };
      return {
        type: 'choice',
        name,
        instructions: q.instructions,
        choices: [withDescription({ value: true }, q.trueDescription), withDescription({ value: false }, q.falseDescription)],
      };
    case 'choice':
      return {
        type: 'choice',
        name,
        instructions: q.instructions,
        choices: q.options.map((o) => withDescription({ value: o.value }, o.description)),
      };
    case 'score':
      return {
        type: 'score',
        name,
        instructions: q.instructions,
        levels: q.levels.map((l: LevelSpec) => withDescription({ label: l.label }, l.description)),
      };
  }
}

function withDescription<T extends object>(base: T, description: string | undefined): T | (T & { description: string }) {
  return description === undefined ? base : { ...base, description };
}

// ---------------------------------------------------------------------------
// Response decoding
// ---------------------------------------------------------------------------

/**
 * Pairs answers with question ids. Answers come back in question order, and
 * names may be null, so index is authoritative. Since we always send the id
 * as `name`, a count mismatch or a conflicting name means the order cannot be
 * trusted; then answers are matched by `name` instead.
 */
function matchAnswers(ids: readonly string[], answers: readonly unknown[]): (unknown | undefined)[] {
  const aligned =
    answers.length === ids.length &&
    answers.every((a, i) => !isRecord(a) || typeof a['name'] !== 'string' || a['name'] === ids[i]);
  if (aligned) return [...answers];
  const byName = new Map<string, unknown>();
  for (const a of answers) {
    if (isRecord(a) && typeof a['name'] === 'string' && !byName.has(a['name'])) byName.set(a['name'], a);
  }
  return ids.map((id) => byName.get(id));
}

function decodeAnswer(raw: unknown, q: PreparedQuestion, fail: (msg: string) => DecisionError): ProviderAnswer {
  if (!isRecord(raw)) throw fail('answer is not an object');
  const type = raw['type'];
  if (type === 'refusal') return { type: 'refusal' };

  const expected = q.type === 'boolean' ? (isRubricBoolean(q) ? 'choice' : 'predicate') : q.type;
  if (type !== expected) throw fail(`expected a ${expected} answer, got ${JSON.stringify(type)}`);

  switch (q.type) {
    case 'boolean':
      return type === 'predicate' ? decodePredicate(raw, fail) : decodeBooleanChoice(raw, fail);
    case 'choice':
      return decodeChoice(raw, fail);
    case 'score':
      return decodeScore(raw, q.levels, fail);
  }
}

function decodePredicate(raw: Record<string, unknown>, fail: (msg: string) => DecisionError): ProviderAnswer {
  const probability = finiteNumber(raw['probability']);
  if (probability === undefined) throw fail('predicate answer has no finite `probability`');
  return { type: 'boolean', probability };
}

/** Reads `[{value, probability}]`, validating every entry. */
function probabilityEntries(
  raw: Record<string, unknown>,
  fail: (msg: string) => DecisionError,
): Array<Record<string, unknown> & { probability: number }> {
  const list = raw['probabilities'];
  if (!Array.isArray(list)) throw fail('answer has no `probabilities` array');
  return list.map((entry) => {
    if (!isRecord(entry)) throw fail('probability entry is not an object');
    const probability = finiteNumber(entry['probability']);
    if (probability === undefined) throw fail('probability entry has no finite `probability`');
    return { ...entry, probability };
  });
}

function withConfidence<T extends ProviderAnswer>(answer: T, raw: Record<string, unknown>): T {
  const confidence = finiteNumber(raw['confidence']);
  return confidence === undefined ? answer : { ...answer, providerConfidence: confidence };
}

/**
 * P(true) of a boolean asked as a typed true/false choice. Uses the `true`
 * entry, else 1 − P(false). With neither, the answer carries no calibrated
 * probability and is rejected rather than fabricating 0/1 from `choice`.
 */
function decodeBooleanChoice(raw: Record<string, unknown>, fail: (msg: string) => DecisionError): ProviderAnswer {
  const entries = probabilityEntries(raw, fail);
  const pTrue = entries.find((e) => e['value'] === true)?.probability;
  const pFalse = entries.find((e) => e['value'] === false)?.probability;
  const probability = pTrue ?? (pFalse === undefined ? undefined : 1 - pFalse);
  if (probability === undefined) throw fail('boolean choice answer has no probability for true or false');
  return withConfidence({ type: 'boolean', probability }, raw);
}

function decodeChoice(raw: Record<string, unknown>, fail: (msg: string) => DecisionError): ProviderAnswer {
  const probabilities: Record<string, number> = {};
  for (const entry of probabilityEntries(raw, fail)) {
    const value = entry['value'];
    // Values are typed on the wire; we only send strings, so a boolean here is foreign.
    if (typeof value !== 'string') throw fail(`unexpected choice value ${JSON.stringify(value)}`);
    probabilities[value] = entry.probability;
  }
  const answer: ProviderAnswer = { type: 'choice', probabilities };
  if (typeof raw['choice'] === 'string') answer.choice = raw['choice'];
  return withConfidence(answer, raw);
}

/**
 * Places each entry at its level index. `value` is used when it is an
 * in-range index consistent with the entry's `label`; otherwise the label is
 * looked up. That also copes with a server using 1-based indices (the spec
 * does not pin the base).
 */
function decodeScore(
  raw: Record<string, unknown>,
  levels: readonly LevelSpec[],
  fail: (msg: string) => DecisionError,
): ProviderAnswer {
  const probabilities: number[] = new Array<number>(levels.length).fill(0);
  const seen = new Set<number>();
  for (const entry of probabilityEntries(raw, fail)) {
    const value = entry['value'];
    const label = typeof entry['label'] === 'string' ? entry['label'] : undefined;
    const byValue =
      typeof value === 'number' && Number.isInteger(value) && value >= 0 && value < levels.length ? value : undefined;
    const byLabel = label === undefined ? -1 : levels.findIndex((l) => l.label === label);
    const index =
      byValue !== undefined && (label === undefined || levels[byValue]?.label === label)
        ? byValue
        : byLabel >= 0
          ? byLabel
          : byValue;
    if (index === undefined) throw fail(`score entry matches no level (value ${String(value)}, label ${String(label)})`);
    if (seen.has(index)) throw fail(`duplicate probability for level ${index}`);
    seen.add(index);
    probabilities[index] = entry.probability;
  }
  const answer: ProviderAnswer = { type: 'score', probabilities };
  const score = finiteNumber(raw['score']);
  if (score !== undefined) answer.score = score;
  return withConfidence(answer, raw);
}

function decodeUsage(raw: unknown): Usage | undefined {
  if (!isRecord(raw)) return undefined;
  const usage: Usage = {};
  const input = tokenCount(raw['input_tokens']);
  const output = tokenCount(raw['output_tokens']);
  const total = tokenCount(raw['total_tokens']);
  if (input !== undefined) usage.inputTokens = input;
  if (output !== undefined) usage.outputTokens = output;
  if (total !== undefined) usage.totalTokens = total;
  return usage;
}

// ---------------------------------------------------------------------------
// Errors
// ---------------------------------------------------------------------------

/** Honours OpenAI's `x-should-retry` header, which overrides status-based retryability. */
function applyShouldRetry(error: DecisionError, header: string | null): DecisionError {
  const advice = header?.trim().toLowerCase();
  const retryable = advice === 'true' ? true : advice === 'false' ? false : undefined;
  if (retryable === undefined || retryable === error.retryable) return error;
  return new DecisionError({
    code: error.code,
    message: error.message,
    retryable,
    ...(error.status !== undefined && { status: error.status }),
    ...(error.provider !== undefined && { provider: error.provider }),
    ...(error.model !== undefined && { model: error.model }),
    ...(error.retryAfterMs !== undefined && { retryAfterMs: error.retryAfterMs }),
    ...(error.requestId !== undefined && { requestId: error.requestId }),
    ...(error.providerCode !== undefined && { providerCode: error.providerCode }),
    ...(error.body !== undefined && { body: error.body }),
    ...(error.cause !== undefined && { cause: error.cause }),
  });
}
