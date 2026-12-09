/**
 * "System One" adapter: TypeSafe's Jev API and every server that copies it.
 *
 * Wire format (snake_case, JSON only):
 *   POST {base}{path}  { model, state, questions: { [id]: Question }, assets? | images? }
 *   → { model, answers: { [id]: Answer }, usage: { input_tokens, output_tokens } }
 *
 * One adapter serves hosted Jev, OpenRouter, Perplexity and the local servers
 * (Ollama, Ollaya, llama.cpp, LM Studio, vLLM, SGLang); the per-server
 * differences live in {@link SYSTEM_ONE_PRESETS}. The request is kept to the
 * portable core (`model`, `state`, `questions` with `type`/`instructions`/
 * `criteria`, plus one image field) because vLLM rejects unknown fields and
 * Ollama requires `instructions`. Responses are parsed permissively: vendor
 * extras (`id`, `object`, `diagnostics`, `x_label_mass`, noul
 * `probabilities`/`confidence`, …) are ignored or used when helpful.
 *
 * Sources: docs/protocols/jev.md (official TypeSafe SDKs + OpenAPI-derived
 * schema, OpenRouter SDK) and docs/protocols/local.md (each server's own
 * repo/docs).
 */
import { DecisionError, reclassify } from '../core/errors.js';
import { appendPath, firstHeader, joinUrl, sendJson, serializeJson } from '../core/http.js';
import type { HttpResponse } from '../core/http.js';
import type { InputPart, MediaPart, Modality, Usage } from '../types.js';
import {
  buildHeaders,
  errorFromResponse,
  errorInSuccessBody,
  finiteNumber,
  inlineMedia,
  inlineMediaWithMime,
  invalidResponse,
  isRecord,
  isTransientBody,
  labelWithDescription,
  mediaUrl,
  mergeLimits,
  probabilityMap,
  tokenCount,
  wireIds,
  checkOptionKinds,
  checkProviderOptions,
} from './shared.js';
import { keysOf } from '../core/options.js';
import type { OptionalFields } from '../core/options.js';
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

/** How images are put on the wire. */
export type SystemOneImageMode =
  /** Jev/OpenRouter: placeholder string in `state` + top-level `assets: {ref: {type, format, data_base64}}`. */
  | 'assets'
  /** Ollama/SGLang: top-level `images: [base64, …]` (no URLs, no data: prefix). */
  | 'images-base64'
  /** llama.cpp/LM Studio/vLLM: top-level `images: ["data:…;base64,…" | url, …]`. */
  | 'images-data-url'
  /** Images unsupported: `limits().modalities` excludes `'image'`. */
  | 'none';

export interface SystemOneProviderOptions extends BaseProviderOptions {
  /** Defaults to the preset's base URL; required without a preset. */
  baseUrl?: string | undefined;
  /** Model used when a route target omits the model. Defaults to the preset's, if it has one. */
  defaultModel?: string | undefined;
  /**
   * Endpoint path appended to `baseUrl` verbatim. Defaults to the preset's
   * path (`'/v1/systemone'` without a preset), which is not repeated if
   * `baseUrl` already ends with it (or with `/v1`).
   */
  path?: string | undefined;
  /** Defaults to the preset's mode (`'assets'`, the Jev convention, without a preset). */
  imageMode?: SystemOneImageMode | undefined;
  /**
   * Fail before sending when no key is configured (hosted APIs). When false,
   * `Authorization` is sent only if a key exists. Defaults to the preset's
   * setting (false without a preset).
   */
  requireApiKey?: boolean | undefined;
  /**
   * Environment variables checked, in order, when `apiKey` is not set.
   * Defaults to the preset's (none without a preset). Giving this explicitly
   * always enables the env lookup; a preset's own env vars are only read as
   * described in {@link SystemOnePresetConfig.envKeyHosts}.
   */
  envKeys?: readonly string[] | undefined;
  /** Jev: send `TypeSafe-Danger-Zone-Long-Context: true` (64k/32k → 262k tokens; slower, less accurate). */
  longContext?: boolean | undefined;
  /**
   * Response headers holding the request id, checked in order before
   * `x-request-id` and `request-id`. Defaults to the preset's.
   */
  requestIdHeaders?: readonly string[] | undefined;
}

/** A preset's settings; anything given explicitly in the options wins. */
export interface SystemOnePresetConfig {
  readonly baseUrl: string;
  readonly path: string;
  readonly defaultModel?: string;
  readonly imageMode: SystemOneImageMode;
  readonly requireApiKey: boolean;
  readonly envKeys: readonly string[];
  /**
   * The vendor's own cloud hosts (subdomains included, HTTPS only). For a
   * preset that does not require a key, `envKeys` are read only when the
   * request goes to one of these, so e.g. an `OLLAMA_API_KEY` meant for
   * Ollama Cloud never reaches a local or third-party server. Without
   * `envKeyHosts` a keyless preset reads no env var unless `requireApiKey`
   * is set. An explicit `apiKey` is always sent.
   */
  readonly envKeyHosts?: readonly string[];
  readonly requestIdHeaders: readonly string[];
  /** Merged over the defaults derived from `imageMode`. */
  readonly limits: Readonly<Partial<ProviderLimits>>;
}

const PNG_JPEG = ['image/png', 'image/jpeg'] as const;

/**
 * Known System One servers. Limits use 2 as the minimum for choice options and
 * score levels everywhere (the core requires ≥2); where a server documents no
 * question cap, 64 is used (the cap of Ollama and vLLM) — raise it via `limits`.
 */
export const SYSTEM_ONE_PRESETS: Readonly<
  Record<'jev' | 'openrouter' | 'ollama' | 'ollaya' | 'llamacpp' | 'lmstudio' | 'vllm' | 'sglang' | 'perplexity', SystemOnePresetConfig>
> = deepFreeze({
  /**
   * Hosted TypeSafe Jev. 1–32 questions (docs), choice ≤255, score 2–10;
   * images PNG/JPEG only, inline only, behind the Danger-Zone header.
   * Request id in `x-typesafe-request-id`. Validation errors are FastAPI 422.
   */
  jev: {
    baseUrl: 'https://api.typesafe.ai',
    path: '/v1/systemone',
    defaultModel: 'jev-latest',
    imageMode: 'assets',
    requireApiKey: true,
    envKeys: ['TYPESAFE_API_KEY'],
    requestIdHeaders: ['x-typesafe-request-id'],
    limits: { maxQuestions: 32, maxChoiceOptions: 255, maxScoreLevels: 10, imageMimeTypes: PNG_JPEG },
  },
  /**
   * OpenRouter's "System One API" (same schema as its alpha Decisions API).
   * `assets` accept only `data_base64` + `format`; answers may be `refusal`
   * (non-TypeSafe upstreams). The generation id is in the body `id`.
   */
  openrouter: {
    baseUrl: 'https://openrouter.ai/api',
    path: '/v1/systemone',
    defaultModel: 'typesafe/jev-1.14',
    imageMode: 'assets',
    requireApiKey: true,
    envKeys: ['OPENROUTER_API_KEY'],
    requestIdHeaders: [],
    limits: { maxQuestions: 32, maxChoiceOptions: 255, maxScoreLevels: 10, imageMimeTypes: PNG_JPEG },
  },
  /**
   * Ollama ≥0.35 (`:11434`). `instructions` required; 1–64 questions; base64
   * `images`. Choice allows 2–255 in the schema but the generic compiler most
   * models use enforces 2–26 (kev: 255) — raise `maxChoiceOptions` per model.
   * No key locally; Ollama Cloud (`https://ollama.com`) needs OLLAMA_API_KEY,
   * which is read only when `baseUrl` points there.
   * Errors are `{"error": "msg"}`; validation is 400, not 422.
   */
  ollama: {
    baseUrl: 'http://localhost:11434',
    path: '/v1/systemone',
    imageMode: 'images-base64',
    requireApiKey: false,
    envKeys: ['OLLAMA_API_KEY'],
    envKeyHosts: ['ollama.com'],
    requestIdHeaders: [],
    limits: { maxQuestions: 64, maxChoiceOptions: 26, maxScoreLevels: 10 },
  },
  /**
   * Ollaya (`:11435`). 1–256 questions, choice ≤255 (model budgets apply),
   * score 2–10. No images on `/v1` (only on its native `/api/decide`).
   * Key only if the daemon sets OLLAYA_API_KEY (read from env only with
   * `requireApiKey: true`). 503 `QUEUE_FULL` + Retry-After.
   */
  ollaya: {
    baseUrl: 'http://127.0.0.1:11435',
    path: '/v1/systemone',
    imageMode: 'none',
    requireApiKey: false,
    envKeys: ['OLLAYA_API_KEY'],
    requestIdHeaders: ['x-typesafe-request-id'],
    limits: { maxQuestions: 256, maxChoiceOptions: 255, maxScoreLevels: 10 },
  },
  /**
   * llama.cpp `llama-server`. Port 9931 is the default in the server README's
   * flag table (`--port`, docs/protocols/local.md); 8080, used by older Docker
   * examples, collides with many other dev tools (and Perplexity's local
   * Decider) — set `baseUrl` if your server listens there.
   * Images as data URLs; choice cap is per model (52 openjev, 255 others).
   * 501 when the loaded model is not a decision model or lacks vision.
   * LLAMA_API_KEY is read from env only with `requireApiKey: true`.
   */
  llamacpp: {
    baseUrl: 'http://127.0.0.1:9931',
    path: '/v1/systemone',
    imageMode: 'images-data-url',
    requireApiKey: false,
    envKeys: ['LLAMA_API_KEY'],
    requestIdHeaders: [],
    limits: { maxQuestions: 64, maxChoiceOptions: 255, maxScoreLevels: 10 },
  },
  /** LM Studio (`:1234`), llama.cpp-backed: inline base64 data-URL images; model must be loaded. */
  lmstudio: {
    baseUrl: 'http://localhost:1234',
    path: '/v1/systemone',
    imageMode: 'images-data-url',
    requireApiKey: false,
    envKeys: [],
    requestIdHeaders: [],
    limits: { maxQuestions: 64, maxChoiceOptions: 255, maxScoreLevels: 10 },
  },
  /**
   * vLLM (`:8000`). Unknown fields → 400 (`extra="forbid"`). 64 questions,
   * 26 options (labels A–Z; some checkpoints 255), 10 levels. `images` take
   * URLs or data URLs. Noul answers add `probabilities`/`confidence`.
   * 501 for models without a read strategy.
   */
  vllm: {
    baseUrl: 'http://localhost:8000',
    path: '/v1/systemone',
    imageMode: 'images-data-url',
    requireApiKey: false,
    envKeys: ['VLLM_API_KEY'],
    requestIdHeaders: [],
    limits: { maxQuestions: 64, maxChoiceOptions: 26, maxScoreLevels: 10, mediaUrls: true },
  },
  /**
   * SGLang (`:30000`). Choice 1–255, score 1–10, base64 `images`; unknown
   * question keys refused. No request-id header. 422 (FastAPI) / 400.
   */
  sglang: {
    baseUrl: 'http://127.0.0.1:30000',
    path: '/v1/systemone',
    imageMode: 'images-base64',
    requireApiKey: false,
    envKeys: [],
    requestIdHeaders: [],
    limits: { maxQuestions: 64, maxChoiceOptions: 255, maxScoreLevels: 10 },
  },
  /**
   * Perplexity hosted decisions: the Jev body at `/v1/decisions` (secondary
   * sources: Bifrost PR #8354). Images go into `state` as `image_url` parts,
   * which no mode here produces, so images are off. The local "Decider for
   * Mac" serves the same API at `http://127.0.0.1:8080` without a key.
   */
  perplexity: {
    baseUrl: 'https://api.perplexity.ai',
    path: '/v1/decisions',
    defaultModel: 'pplx-decider-latest',
    imageMode: 'none',
    requireApiKey: true,
    envKeys: ['PERPLEXITY_API_KEY'],
    requestIdHeaders: ['x-request-id'],
    limits: { maxQuestions: 32, maxChoiceOptions: 255, maxScoreLevels: 10 },
  },
});

export type SystemOnePreset = keyof typeof SYSTEM_ONE_PRESETS;

/** Sent as `state` when the input holds only images that travel outside `state`. */
export const IMAGE_ONLY_STATE = '(see attached images)';

const DEFAULT_PATH = '/v1/systemone';
const BASE_LIMITS: ProviderLimits = {
  maxQuestions: 32,
  minChoiceOptions: 2,
  maxChoiceOptions: 255,
  minScoreLevels: 2,
  maxScoreLevels: 10,
  modalities: ['text', 'json', 'image'],
  mediaUrls: false,
};

const SYSTEM_ONE_KEYS = [
  ...keysOf<Omit<SystemOneProviderOptions, keyof BaseProviderOptions>>()([
    'path',
    'imageMode',
    'requireApiKey',
    'envKeys',
    'longContext',
    'requestIdHeaders',
  ]),
  'preset',
];

/**
 * Creates a provider for any server speaking TypeSafe's System One protocol.
 * `preset` names an entry of {@link SYSTEM_ONE_PRESETS} whose settings fill
 * every option not given; without one, `baseUrl` is required.
 */
export function createSystemOneProvider(
  name: string,
  options: SystemOneProviderOptions & { preset?: SystemOnePreset },
): DecisionProvider {
  // A preset's own settings may be spread into the options (`...SYSTEM_ONE_PRESETS.ollama`):
  // those it does not take as options (`envKeyHosts`) are accepted and, as before, ignored.
  checkProviderOptions(`provider "${name}" (${options.preset ?? 'systemone'})`, options, SYSTEM_ONE_KEYS, ['envKeyHosts']);
  checkOptionKinds(`provider "${name}" (${options.preset ?? 'systemone'})`, options, {
    path: 'string',
    imageMode: ['assets', 'images-base64', 'images-data-url', 'none'],
    requireApiKey: 'boolean',
    longContext: 'boolean',
    requestIdHeaders: 'string list',
  });
  let preset: SystemOnePresetConfig | undefined;
  if (options.preset !== undefined) {
    preset = Object.hasOwn(SYSTEM_ONE_PRESETS, options.preset) ? SYSTEM_ONE_PRESETS[options.preset] : undefined;
    if (!preset) {
      throw new DecisionError({
        code: 'configuration',
        message: `Unknown System One preset "${String(options.preset)}" for provider "${name}". Known: ${Object.keys(SYSTEM_ONE_PRESETS).join(', ')}.`,
        provider: name,
      });
    }
  }

  const baseUrl = options.baseUrl ?? preset?.baseUrl;
  if (!baseUrl) {
    throw new DecisionError({
      code: 'configuration',
      message: `Provider "${name}" (System One) needs a \`baseUrl\` or a \`preset\`.`,
      provider: name,
    });
  }
  // An explicit path is taken as given; the default is merged with a base that already ends with it.
  const url = options.path !== undefined ? appendPath(baseUrl, options.path) : joinUrl(baseUrl, preset?.path ?? DEFAULT_PATH);
  const imageMode = options.imageMode ?? preset?.imageMode ?? 'assets';
  const requireApiKey = options.requireApiKey ?? preset?.requireApiKey ?? false;
  const envKeys = options.envKeys ?? preset?.envKeys ?? [];
  const readEnv = options.envKeys !== undefined || requireApiKey || isVendorHost(url, preset?.envKeyHosts ?? []);
  // The same headers on success and error (httpError's fallbacks are x-request-id, request-id).
  const requestIdHeaders = [...(options.requestIdHeaders ?? preset?.requestIdHeaders ?? []), 'x-request-id', 'request-id'];
  const limits = resolveLimits(imageMode, preset?.limits, options.limits);

  async function decide(request: PreparedRequest, ctx: ProviderCallContext): Promise<ProviderResponse> {
    const model = ctx.model;
    const ids = wireIds(request.questions.map(([id]) => id));

    const questions = Object.fromEntries(
      request.questions.map(([id, q]) => [ids.toWire.get(id) ?? id, toWireQuestion(q)]),
    );
    const input = buildInput(request, imageMode, { provider: name, model });
    const body: Record<string, unknown> = { model, state: input.state, questions, ...input.media };

    const base: Record<string, string> = {};
    if (input.media.assets) base['typesafe-danger-zone-images'] = 'true';
    if (options.longContext) base['typesafe-danger-zone-long-context'] = 'true';
    const headers = await buildHeaders({ provider: name, model }, base, options.headers, {
      header: 'authorization',
      format: (key) => `Bearer ${key}`,
      source: options.apiKey,
      envNames: readEnv ? envKeys : [],
      required: requireApiKey,
    });

    const res = await sendJson(
      { fetch: ctx.fetch, signal: ctx.signal, provider: name, model },
      { url, method: 'POST', headers, body },
    );
    if (res.status < 200 || res.status >= 300) throw toError(res, name, model, requestIdHeaders);
    return parseResponse(res, request, ids.toWire, { provider: name, model, requestIdHeaders });
  }

  return {
    name,
    protocol: 'systemone',
    defaultModel: options.defaultModel ?? preset?.defaultModel,
    limits: () => limits,
    decide,
  };
}

/** Whether `url` is HTTPS to one of `hosts` or a subdomain of one. */
function isVendorHost(url: string, hosts: readonly string[]): boolean {
  if (hosts.length === 0) return false;
  let parsed: URL;
  try {
    parsed = new URL(url);
  } catch {
    return false;
  }
  if (parsed.protocol !== 'https:') return false;
  const host = parsed.hostname.toLowerCase().replace(/\.$/, '');
  return hosts.some((h) => host === h || host.endsWith(`.${h}`));
}

// ---------------------------------------------------------------------------
// Limits
// ---------------------------------------------------------------------------

/**
 * Defaults ← preset ← explicit options, then made consistent with the image
 * mode: no `'image'` modality without an image field, URLs only where the wire
 * takes them, and PNG/JPEG only for Jev-style assets (their `format` enum).
 */
function resolveLimits(
  mode: SystemOneImageMode,
  presetLimits: Partial<ProviderLimits> | undefined,
  override: OptionalFields<ProviderLimits> | undefined,
): ProviderLimits {
  const base: ProviderLimits = {
    ...BASE_LIMITS,
    ...(mode === 'none' && { modalities: ['text', 'json'] satisfies Modality[] }),
    ...(mode === 'assets' && { imageMimeTypes: PNG_JPEG }),
  };
  const merged = mergeLimits(mergeLimits(base, presetLimits), override);
  if (mode === 'none') merged.modalities = merged.modalities.filter((m) => m !== 'image');
  if (mode !== 'images-data-url') merged.mediaUrls = false;
  return merged;
}

// ---------------------------------------------------------------------------
// Request
// ---------------------------------------------------------------------------

function toWireQuestion(q: PreparedQuestion): Record<string, unknown> {
  switch (q.type) {
    case 'boolean': {
      const criteria = {
        ...(q.trueDescription !== undefined && { true: q.trueDescription }),
        ...(q.falseDescription !== undefined && { false: q.falseDescription }),
      };
      return { type: 'noul', instructions: q.instructions, ...(Object.keys(criteria).length > 0 && { criteria }) };
    }
    case 'choice':
      return {
        type: 'choice',
        instructions: q.instructions,
        criteria: Object.fromEntries(q.options.map((o) => [o.value, o.description ?? null])),
      };
    case 'score':
      return {
        type: 'score',
        instructions: q.instructions,
        criteria: q.levels.map((l) => labelWithDescription(l.label, l.description)),
      };
  }
}

interface WireMedia {
  assets?: Record<string, { type: 'image'; format: 'png' | 'jpeg'; data_base64: string }>;
  images?: string[];
}

/**
 * Builds `state` plus the image field. A lone text part becomes a string and
 * a lone JSON part its value; anything else an array of strings/values. In
 * `assets` mode each image is an `<image-N>` placeholder element (made unique
 * against the request's text); in `images-*` modes images leave `state`, and
 * an image-only input gets {@link IMAGE_ONLY_STATE} since servers reject an
 * empty state.
 */
function buildInput(
  request: PreparedRequest,
  mode: SystemOneImageMode,
  ctx: { provider: string; model: string },
): { state: unknown; media: WireMedia } {
  const elements: unknown[] = [];
  const media: WireMedia = {};
  const placeholder = placeholderFactory(request, ctx);

  for (const part of request.input) {
    // A blank text part adds nothing, and as the whole state it would be rejected.
    if (part.type === 'text') {
      if (part.text.trim() !== '') elements.push(part.text);
    }
    else if (part.type === 'json') elements.push(part.data === undefined ? null : part.data);
    else if (part.type === 'image' && mode !== 'none') {
      if (mode === 'assets') {
        const ref = placeholder();
        (media.assets ??= {})[ref] = { type: 'image', ...assetImage(part, ctx) };
        elements.push(ref);
      } else {
        (media.images ??= []).push(mode === 'images-base64' ? base64Image(part, ctx) : dataUrlImage(part, ctx));
      }
    } else {
      throw unsupported(ctx, `${part.type} input is not supported by this System One server.`);
    }
  }

  let state: unknown;
  if (elements.length === 0) state = IMAGE_ONLY_STATE;
  // `state` is a non-empty string, an object or an array: a lone JSON scalar
  // (null, 42, true, "") is sent as its JSON text.
  else if (elements.length === 1) state = isStateValue(elements[0]) ? elements[0] : JSON.stringify(elements[0]);
  else state = elements;
  return { state, media };
}

function isStateValue(value: unknown): boolean {
  return (typeof value === 'string' && value !== '') || (typeof value === 'object' && value !== null);
}

/** Yields `<image-1>`, `<image-2>`, …, switching the stem if the request text already contains it. */
function placeholderFactory(request: PreparedRequest, ctx: { provider: string; model: string }): () => string {
  // Also validates JSON parts up front: unserialisable data is an invalid_request.
  const haystack = serializeJson(
    [request.input.map((p: InputPart) => (p.type === 'text' ? p.text : p.type === 'json' ? p.data : null)), request.questions],
    ctx,
  );
  let stem = 'image';
  while (haystack.includes(`<${stem}-`)) stem += '_';
  let n = 0;
  return () => `<${stem}-${++n}>`;
}

function assetImage(part: MediaPart, ctx: { provider: string; model: string }): { format: 'png' | 'jpeg'; data_base64: string } {
  const inline = inlineMediaWithMime(part, ctx);
  if (!inline) throw unsupported(ctx, 'images must be sent inline (bytes, base64 or data URL), not by URL.');
  const mime = inline.mimeType.toLowerCase();
  // The server sniffs the bytes; `format` is a required hint (png | jpg | jpeg).
  const format = mime === 'image/png' ? 'png' : mime === 'image/jpeg' || mime === 'image/jpg' ? 'jpeg' : undefined;
  if (!format) throw unsupported(ctx, `image type ${mime} is not supported; use PNG or JPEG.`);
  return { format, data_base64: inline.base64 };
}

function base64Image(part: MediaPart, ctx: { provider: string; model: string }): string {
  const inline = inlineMedia(part);
  if (!inline) throw unsupported(ctx, 'images must be sent inline (bytes, base64 or data URL), not by URL.');
  return inline.base64;
}

function dataUrlImage(part: MediaPart, ctx: { provider: string; model: string }): string {
  const url = mediaUrl(part, ctx);
  if (!url) throw unsupported(ctx, 'image part has neither data nor url.');
  return url;
}

function unsupported(ctx: { provider: string; model: string }, message: string): DecisionError {
  return new DecisionError({ code: 'unsupported', message: `${ctx.provider}: ${message}`, ...ctx });
}

// ---------------------------------------------------------------------------
// Response
// ---------------------------------------------------------------------------

/**
 * Normalizes non-2xx responses with the shared mapping, where 501 is
 * `unsupported` and not retried (llama.cpp/vLLM "not a decision model" or no
 * vision; Ollaya `UNSUPPORTED_MODEL`). Ollama reports the same "not a
 * decision model" case as a 400, which is classified `unsupported` as well.
 * Ollaya's 503 `QUEUE_FULL` stays `overloaded`.
 */
function toError(res: HttpResponse, provider: string, model: string, requestIdHeaders: readonly string[]): DecisionError {
  const error = errorFromResponse(res, { provider, model, requestIdHeaders });
  if (res.status === 400 && /requires a (?:local )?decision model/i.test(error.message)) {
    return reclassify(error, { code: 'unsupported', retryable: false });
  }
  return error;
}

interface ParseCtx {
  provider: string;
  model: string;
  requestIdHeaders: readonly string[];
}

function parseResponse(
  res: HttpResponse,
  request: PreparedRequest,
  toWire: ReadonlyMap<string, string>,
  ctx: ParseCtx,
): ProviderResponse {
  const body = res.body;
  // Header first (Jev, Ollaya, Perplexity); OpenRouter and vLLM put an id in the body.
  const requestId =
    firstHeader(res.headers, ctx.requestIdHeaders) ??
    (isRecord(body) && typeof body['id'] === 'string' && body['id'] ? body['id'] : undefined);
  const fail = (message: string) => invalidResponse(ctx.provider, ctx.model, message, { body, requestId });
  // Missing answers are retried like in the client's own completeness check:
  // usually a truncated or interrupted generation, not a deterministic shape error.
  const missing = (message: string) => invalidResponse(ctx.provider, ctx.model, message, { body, requestId, retryable: true });

  if (!isRecord(body)) {
    throw invalidResponse(ctx.provider, ctx.model, 'response body is not a JSON object.', {
      body,
      requestId,
      retryable: isTransientBody(body),
    });
  }
  if (!isRecord(body['answers'])) {
    throw errorInSuccessBody(res, ctx) ?? missing('response has no `answers` object.');
  }
  const wireAnswers = body['answers'];
  const answers: Record<string, ProviderAnswer> = {};

  for (const [id, question] of request.questions) {
    const wireId = toWire.get(id) ?? id;
    const raw = Object.hasOwn(wireAnswers, wireId) ? wireAnswers[wireId] : undefined;
    if (raw === undefined) throw missing(`missing answer for question "${id}".`);
    if (!isRecord(raw)) throw fail(`answer for question "${id}" is not an object.`);
    answers[id] = parseAnswer(raw, question, id, fail);
  }

  const usage = parseUsage(body['usage']);
  return {
    answers,
    raw: body,
    ...(typeof body['model'] === 'string' && body['model'] && { model: body['model'] }),
    ...(usage && { usage }),
    ...(requestId !== undefined && { requestId }),
  };
}

const EXPECTED_TYPE = { boolean: 'noul', choice: 'choice', score: 'score' } as const;

function parseAnswer(
  raw: Record<string, unknown>,
  question: PreparedQuestion,
  id: string,
  fail: (message: string) => DecisionError,
): ProviderAnswer {
  const type = raw['type'];
  // OpenRouter relays refusals from non-TypeSafe upstreams; native Jev never refuses.
  if (type === 'refusal') {
    const reason = [raw['reason'], raw['refusal'], raw['message']].find((r) => typeof r === 'string' && r);
    return { type: 'refusal', ...(typeof reason === 'string' && { reason }) };
  }
  if (type !== EXPECTED_TYPE[question.type]) {
    throw fail(`answer for "${id}" has type ${JSON.stringify(type)}, expected "${EXPECTED_TYPE[question.type]}".`);
  }
  const providerConfidence = finiteNumber(raw['confidence']);
  const conf = providerConfidence === undefined ? {} : { providerConfidence };

  switch (question.type) {
    case 'boolean': {
      // vLLM also sends `probabilities: {yes, no}`; use it only as a fallback.
      const probs = raw['probabilities'];
      const probability = finiteNumber(raw['noul']) ?? (isRecord(probs) ? finiteNumber(probs['yes']) : undefined);
      if (probability === undefined) {
        throw fail(`noul answer for "${id}" has no probability (expected "noul": a number, or "probabilities": { "yes": p }).`);
      }
      return { type: 'boolean', probability, ...conf };
    }
    // OpenRouter marks probabilities optional, but a bare argmax is not a
    // distribution: rather than fabricate 100% certainty (which would defeat
    // confidence thresholds), reject it, as the OpenAI adapter does.
    case 'choice': {
      const choice = typeof raw['choice'] === 'string' ? raw['choice'] : undefined;
      const probs = raw['probabilities'];
      if (!isRecord(probs)) throw fail(`choice answer for "${id}" has no probabilities (expected "probabilities": { option: p }).`);
      const probabilities = probabilityMap();
      for (const [option, value] of Object.entries(probs)) {
        const p = finiteNumber(value);
        if (p === undefined) throw fail(`choice answer for "${id}" has a non-finite probability for "${option}".`);
        probabilities[option] = p;
      }
      return { type: 'choice', probabilities, ...(choice !== undefined && { choice }), ...conf };
    }
    case 'score': {
      const levels = question.levels.length;
      const score = finiteNumber(raw['score']);
      const probs = raw['probabilities'];
      // `{ "0": p0, "1": p1, … }` by index (the protocol), or keyed by the
      // criterion as sent ("label" or "label: description"), or a plain array
      // from some servers. A numeric key is always an index.
      const entries: Array<[string, unknown]> | undefined = Array.isArray(probs)
        ? probs.map((p, i) => [String(i), p])
        : isRecord(probs)
          ? Object.entries(probs)
          : undefined;
      if (entries === undefined || entries.length === 0) {
        throw fail(`score answer for "${id}" has no probabilities (expected "probabilities": a list, or { level: p } by index or label).`);
      }
      const probabilities = new Array<number>(levels).fill(0);
      const seen = new Set<number>();
      for (const [key, value] of entries) {
        const index = /^\d+$/.test(key)
          ? Number(key)
          : question.levels.findIndex((l) => l.label === key || labelWithDescription(l.label, l.description) === key);
        if (index < 0 || index >= levels) throw fail(`score answer for "${id}" has an unknown level "${key}".`);
        if (seen.has(index)) throw fail(`score answer for "${id}" gives level ${index} twice.`);
        seen.add(index);
        const p = finiteNumber(value);
        if (p === undefined) throw fail(`score answer for "${id}" has a non-finite probability for level ${key}.`);
        probabilities[index] = p;
      }
      return { type: 'score', probabilities, ...(score !== undefined && { score }), ...conf };
    }
  }
}

function parseUsage(raw: unknown): Usage | undefined {
  if (!isRecord(raw)) return undefined;
  const inputTokens = tokenCount(raw['input_tokens']);
  const outputTokens = tokenCount(raw['output_tokens']);
  if (inputTokens === undefined && outputTokens === undefined) return undefined;
  return {
    ...(inputTokens !== undefined && { inputTokens }),
    ...(outputTokens !== undefined && { outputTokens }),
    ...(inputTokens !== undefined && outputTokens !== undefined && { totalTokens: inputTokens + outputTokens }),
  };
}

/** Presets are shared by every client: frozen, so a caller cannot change them for all. */
function deepFreeze<T>(value: T): T {
  if (typeof value === 'object' && value !== null && !Object.isFrozen(value)) {
    for (const v of Object.values(value)) deepFreeze(v);
    Object.freeze(value);
  }
  return value;
}
