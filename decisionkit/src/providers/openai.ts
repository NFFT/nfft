/**
 * OpenAI Decisions API adapter (`POST /v1/decisions`).
 *
 * Also serves OpenAI-compatible servers (vLLM, LM Studio, gateways) via
 * `baseUrl` + `requireApiKey: false`. The request schema is closed
 * (`additionalProperties: false`; vLLM forbids extras too), so only fields
 * the spec defines are ever sent, and optional ones only when configured.
 *
 * `compat: 'vllm'` targets the text-only `/v1/decisions` of vLLM and
 * LM Studio: JSON parts go as `input_text`, limits default to text + JSON
 * and 64 questions, OpenAI-only fields are dropped, no key is required and
 * there is no default model.
 */
import { DecisionError, reclassify } from '../core/errors.js';
import { appendPath, firstHeader, joinUrl, sendJson, serializeJson } from '../core/http.js';
import type { InputPart, LevelSpec, Usage } from '../types.js';
import {
  buildHeaders,
  errorFromResponse,
  errorInSuccessBody,
  finiteNumber,
  invalidResponse,
  isRecord,
  isTransientBody,
  mediaUrl,
  mergeLimits,
  probabilityMap,
  tokenCount,
  checkOptionKinds,
  checkProviderOptions,
} from './shared.js';
import { keysOf } from '../core/options.js';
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
  organization?: string | undefined;
  /** Sent as `OpenAI-Project`. */
  project?: string | undefined;
  /**
   * Endpoint path appended to `baseUrl` verbatim. Default `/decisions`,
   * which is not repeated if `baseUrl` already ends with it.
   */
  path?: string | undefined;
  /**
   * Whether a key is mandatory (default true, or false with `compat: 'vllm'`).
   * Set false for keyless local OpenAI-compatible servers: no `Authorization`
   * header is sent unless `apiKey` is given, and `OPENAI_API_KEY` is *not*
   * read, so a real OpenAI key never leaks to a third-party endpoint.
   */
  requireApiKey?: boolean | undefined;
  /** Opaque end-user id (`safety_identifier`, ≤128 chars). Not sent with `compat: 'vllm'`. */
  safetyIdentifier?: string | undefined;
  /** Prompt-cache partition key (`prompt_cache_key`, ≤64 chars). Not sent with `compat: 'vllm'`. */
  promptCacheKey?: string | undefined;
  /**
   * Which implementation of `/v1/decisions` is on the other end.
   *
   * - `'openai'` (default): OpenAI's hosted API.
   * - `'vllm'`: the text-only OpenAI-shaped `/v1/decisions` of vLLM and
   *   LM Studio (their request models forbid unknown fields). JSON parts are
   *   sent as `input_text` (their `JSON.stringify` form) because `input_json`
   *   is not accepted; limits default to `modalities: ['text', 'json']` (no
   *   images) and `maxQuestions: 64`; OpenAI-only optional fields
   *   (`safety_identifier`, `prompt_cache_key`) are never sent; and
   *   `requireApiKey` defaults to false, so `OPENAI_API_KEY` is not read.
   *   Explicit `limits` still override these defaults.
   *
   * For the Jev-shaped `/v1/systemone` endpoint of the same servers use the
   * System One provider instead.
   */
  compat?: 'openai' | 'vllm' | undefined;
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

/** vLLM / LM Studio `/v1/decisions`: text-only MVP, 1–64 questions. */
const VLLM_LIMITS: ProviderLimits = {
  ...DEFAULT_LIMITS,
  maxQuestions: 64,
  modalities: ['text', 'json'],
  mediaUrls: false,
};

const OPENAI_KEYS = keysOf<Omit<OpenAIProviderOptions, keyof BaseProviderOptions>>()([
  'organization',
  'project',
  'path',
  'requireApiKey',
  'safetyIdentifier',
  'promptCacheKey',
  'compat',
]);

/** Creates a provider speaking the OpenAI Decisions wire protocol. */
export function createOpenAIProvider(name: string, options: OpenAIProviderOptions = {}): DecisionProvider {
  checkProviderOptions(`provider "${name}" (openai)`, options, OPENAI_KEYS);
  checkOptionKinds(`provider "${name}" (openai)`, options, {
    organization: 'string',
    project: 'string',
    safetyIdentifier: 'string',
    promptCacheKey: 'string',
    path: 'string',
    requireApiKey: 'boolean',
    compat: ['openai', 'vllm'],
  });
  // Longer values make every request a 400 (the schema's maxLength).
  for (const [key, max] of [['safetyIdentifier', 128], ['promptCacheKey', 64]] as const) {
    const value = options[key];
    if (value !== undefined && value.length > max) {
      throw new DecisionError({
        code: 'configuration',
        message: `provider "${name}" (openai): ${key} must be at most ${max} characters, got ${value.length}`,
      });
    }
  }
  const compat = options.compat ?? 'openai';
  const limits = mergeLimits(compat === 'vllm' ? VLLM_LIMITS : DEFAULT_LIMITS, options.limits);
  // An explicit path is taken as given; the default is merged with a base that already ends with it.
  const base = options.baseUrl ?? DEFAULT_BASE_URL;
  const url = options.path !== undefined ? appendPath(base, options.path) : joinUrl(base, DEFAULT_PATH);
  const requireApiKey = options.requireApiKey ?? compat === 'openai';
  const encoding: Encoding = { compat, images: limits.modalities.includes('image') };

  return {
    name,
    protocol: 'openai',
    // A vLLM / LM Studio server will not serve OpenAI's model: name one.
    defaultModel: options.defaultModel ?? (compat === 'openai' ? DEFAULT_MODEL : undefined),
    limits: () => limits,

    async decide(request: PreparedRequest, ctx: ProviderCallContext): Promise<ProviderResponse> {
      const model = ctx.model;
      const base: Record<string, string> = {};
      if (options.organization !== undefined) base['openai-organization'] = options.organization;
      if (options.project !== undefined) base['openai-project'] = options.project;
      const headers = await buildHeaders({ provider: name, model }, base, options.headers, {
        header: 'authorization',
        format: (key) => `Bearer ${key}`,
        source: options.apiKey,
        envNames: requireApiKey ? ENV_KEYS : [],
        required: requireApiKey,
      });

      const warnings: string[] = [];
      const body: Record<string, unknown> = {
        model,
        input: encodeInput(request.input, warnings, { provider: name, model, ...encoding }),
        questions: request.questions.map(([id, q]) => encodeQuestion(id, q)),
      };
      if (compat === 'openai') {
        if (options.safetyIdentifier !== undefined) body['safety_identifier'] = options.safetyIdentifier;
        if (options.promptCacheKey !== undefined) body['prompt_cache_key'] = options.promptCacheKey;
      }

      const res = await sendJson(
        { fetch: ctx.fetch, signal: ctx.signal, provider: name, model },
        { url, method: 'POST', headers, body },
      );
      const requestId = firstHeader(res.headers, ['x-request-id']);
      if (res.status < 200 || res.status >= 300) {
        throw applyShouldRetry(errorFromResponse(res, { provider: name, model }), res.headers.get('x-should-retry'));
      }

      const fail = (message: string) => invalidResponse(name, model, message, { body: res.body, requestId });
      // Missing answers are retried like in the client's own completeness check:
      // usually a truncated or interrupted generation, not a deterministic shape error.
      const missing = (message: string) => invalidResponse(name, model, message, { body: res.body, requestId, retryable: true });
      if (!isRecord(res.body)) {
        throw invalidResponse(name, model, 'response body is not a JSON object', {
          body: res.body,
          requestId,
          retryable: isTransientBody(res.body),
        });
      }
      const answers = res.body['answers'];
      if (!Array.isArray(answers)) {
        throw errorInSuccessBody(res, { provider: name, model }) ?? missing('response has no `answers` array');
      }

      const ids = request.questions.map(([id]) => id);
      const matched = matchAnswers(ids, answers);
      const out: Record<string, ProviderAnswer> = {};
      for (const [i, [id, question]] of request.questions.entries()) {
        const answer = matched[i];
        if (answer === undefined) {
          // Fewer answers than questions: some are missing. As many or more that still
          // cannot be paired: unnamed or misnamed, which a retry would only repeat.
          if (answers.length < ids.length) throw missing(`no answer for question "${id}"`);
          throw fail(`no answer for question "${id}" (${answers.length} answers could not be paired with the questions)`);
        }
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

interface Encoding {
  compat: 'openai' | 'vllm';
  /** Whether image parts may be sent (the effective limits allow them). */
  images: boolean;
}

interface EncodeCtx extends Encoding {
  provider: string;
  model: string;
}

/** A single text part becomes the plain-string shorthand; anything else one user message. */
function encodeInput(input: readonly InputPart[], warnings: string[], ctx: EncodeCtx): unknown {
  const [only] = input;
  if (input.length === 1 && only?.type === 'text') return only.text;
  return [{ type: 'message', role: 'user', content: input.map((part) => encodePart(part, warnings, ctx)) }];
}

function encodePart(part: InputPart, warnings: string[], ctx: EncodeCtx): Record<string, unknown> {
  const { provider, model } = ctx;
  switch (part.type) {
    case 'text':
      return { type: 'input_text', text: part.text };
    case 'json':
      // vLLM / LM Studio accept only input_text content parts.
      if (ctx.compat === 'vllm') return { type: 'input_text', text: serializeJson(part.data, ctx) };
      if (isJsonObject(part.data) || (Array.isArray(part.data) && part.data.every(isJsonObject))) {
        const text = serializeJson(part.data, ctx);
        const tooBig = exceedsJsonLimits(part.data, text);
        if (!tooBig) return { type: 'input_json', data: part.data };
        warnings.push(`input_json is limited to ${tooBig}; sent JSON input as text.`);
        return { type: 'input_text', text };
      }
      warnings.push('input_json only accepts an object or an array of objects; sent JSON input as text.');
      return { type: 'input_text', text: serializeJson(part.data, ctx) };
    case 'image': {
      if (!ctx.images) {
        throw new DecisionError({
          code: 'unsupported',
          message: `${provider}: image input is not supported by this server (compat '${ctx.compat}').`,
          provider,
          model,
        });
      }
      const url = mediaUrl(part, ctx);
      if (url === undefined || !/^(data:|https?:\/\/)/i.test(url)) {
        throw new DecisionError({
          code: 'unsupported',
          message: `${provider}: images must be inline data or an http(s) URL.`,
          provider,
          model,
        });
      }
      // The schema's pattern is case-sensitive: `HTTPS://…` would be a 400.
      return { type: 'input_image', image_url: url.replace(/^[a-z]+:/i, (scheme) => scheme.toLowerCase()) };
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

const JSON_MAX_DEPTH = 32;
const JSON_MAX_VALUES = 10_000;
const JSON_MAX_BYTES = 256 * 1024;

/**
 * `input_json` takes at most 32 container levels, 10,000 values and 256 KiB
 * of compact UTF-8 JSON; beyond that the request is a 400, while the same data
 * as `input_text` is accepted. Returns the limit exceeded, if any.
 */
function exceedsJsonLimits(data: unknown, compact: string): string | undefined {
  if (compact.length > JSON_MAX_BYTES || new TextEncoder().encode(compact).length > JSON_MAX_BYTES) return '256 KiB';
  let values = 0;
  let tooDeep = false;
  const walk = (value: unknown, depth: number): void => {
    if (tooDeep || values > JSON_MAX_VALUES) return;
    values++;
    if (typeof value !== 'object' || value === null) return;
    if (depth > JSON_MAX_DEPTH) {
      tooDeep = true;
      return;
    }
    for (const child of Array.isArray(value) ? value : Object.values(value)) walk(child, depth + 1);
  };
  walk(data, 1);
  if (tooDeep) return `${JSON_MAX_DEPTH} levels of nesting`;
  return values > JSON_MAX_VALUES ? `${JSON_MAX_VALUES.toLocaleString('en-US')} values` : undefined;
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
  let pTrue: number | undefined;
  let pFalse: number | undefined;
  for (const entry of probabilityEntries(raw, fail)) {
    const value = entry['value'];
    // We send the choices as typed booleans; anything else is foreign.
    if (typeof value !== 'boolean') throw fail(`unexpected boolean choice value ${JSON.stringify(value)}`);
    if ((value ? pTrue : pFalse) !== undefined) throw fail(`duplicate probability for ${String(value)}`);
    if (value) pTrue = entry.probability;
    else pFalse = entry.probability;
  }
  const probability = pTrue ?? (pFalse === undefined ? undefined : 1 - pFalse);
  if (probability === undefined) throw fail('boolean choice answer has no probability for true or false');
  return withConfidence({ type: 'boolean', probability }, raw);
}

function decodeChoice(raw: Record<string, unknown>, fail: (msg: string) => DecisionError): ProviderAnswer {
  const probabilities = probabilityMap();
  for (const entry of probabilityEntries(raw, fail)) {
    const value = entry['value'];
    // Values are typed on the wire; we only send strings, so a boolean here is foreign.
    if (typeof value !== 'string') throw fail(`unexpected choice value ${JSON.stringify(value)}`);
    if (Object.hasOwn(probabilities, value)) throw fail(`duplicate probability for choice ${JSON.stringify(value)}`);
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
  // Whether every entry that has a `value` sits at the index it names. A
  // server that numbers levels differently (1-based) is re-indexed by label,
  // and then its own `score` is on that other scale: drop it and let finalize
  // compute one. Entries with only a label say nothing about the scale.
  let valuesAreIndices = true;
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
    if (value !== undefined && value !== index) valuesAreIndices = false;
    probabilities[index] = entry.probability;
  }
  const answer: ProviderAnswer = { type: 'score', probabilities };
  const score = finiteNumber(raw['score']);
  if (score !== undefined && valuesAreIndices) answer.score = score;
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
  return Object.keys(usage).length > 0 ? usage : undefined;
}

// ---------------------------------------------------------------------------
// Errors
// ---------------------------------------------------------------------------

/** Honours OpenAI's `x-should-retry` header, which overrides status-based retryability. */
function applyShouldRetry(error: DecisionError, header: string | null): DecisionError {
  const advice = header?.trim().toLowerCase();
  const retryable = advice === 'true' ? true : advice === 'false' ? false : undefined;
  if (retryable === undefined || retryable === error.retryable) return error;
  return reclassify(error, { retryable });
}
