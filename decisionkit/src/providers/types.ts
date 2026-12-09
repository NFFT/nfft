import type { OptionalFields } from '../core/options.js';
import type { FetchLike } from '../core/http.js';
import type { InputPart, LevelSpec, Modality, OptionSpec, Usage } from '../types.js';

/**
 * Questions as adapters receive them: `multi` questions are already expanded
 * into `boolean` ones and every option/level is in its object form.
 */
export type PreparedQuestion =
  | {
      type: 'boolean';
      instructions: string;
      trueDescription?: string;
      falseDescription?: string;
    }
  | { type: 'choice'; instructions: string; options: readonly OptionSpec[] }
  | { type: 'score'; instructions: string; levels: readonly LevelSpec[] };

export interface PreparedRequest {
  /** Never empty; a string input arrives as a single text part. */
  input: readonly InputPart[];
  /** Ordered entries; ids are unique and non-empty. */
  questions: ReadonlyArray<readonly [id: string, question: PreparedQuestion]>;
}

/**
 * The adapter's job is only to translate wire formats. It reports raw
 * distributions; the core fills in argmax, confidence, labels and validation
 * uniformly so every provider behaves the same to callers.
 */
export type ProviderAnswer =
  | { type: 'boolean'; probability: number; providerConfidence?: number }
  | {
      type: 'choice';
      /** Probability per option value. Missing options are treated as 0. */
      probabilities: Record<string, number>;
      /** The provider's argmax, if reported (used to break ties). */
      choice?: string;
      providerConfidence?: number;
    }
  | {
      type: 'score';
      /** Probability per level index; missing trailing entries are treated as 0. */
      probabilities: number[];
      /** The provider's expected score, if reported. */
      score?: number;
      providerConfidence?: number;
    }
  | { type: 'refusal'; reason?: string };

export interface ProviderResponse {
  /** Keyed by question id. */
  answers: Record<string, ProviderAnswer>;
  /** Model reported by the provider (resolved alias), if any. */
  model?: string;
  usage?: Usage;
  requestId?: string;
  /** Raw response body for debugging. */
  raw: unknown;
  warnings?: string[];
}

export interface ProviderLimits {
  maxQuestions: number;
  minChoiceOptions: number;
  maxChoiceOptions: number;
  minScoreLevels: number;
  maxScoreLevels: number;
  /** Input part types this provider/model accepts. */
  modalities: readonly Modality[];
  /** Whether media parts may be given by URL (otherwise inline data is required). */
  mediaUrls: boolean;
  /** Restricts accepted image MIME types (e.g. Jev: PNG/JPEG only). Undefined = any. */
  imageMimeTypes?: readonly string[];
}

export interface ProviderCallContext {
  /** Model id to use (already resolved from the target / provider default). */
  model: string;
  /** Aborts on caller abort, attempt timeout or overall deadline. */
  signal: AbortSignal;
  fetch: FetchLike;
  /** 1-based attempt number against this target. */
  attempt: number;
  /**
   * Set when the client split the request into several (its questions are
   * then a subset of the caller's): this request's 0-based index and the count.
   */
  chunk?: { index: number; count: number };
  /** The client clock's time (see the client's `clock` option). */
  now(): number;
  /**
   * Sleeps on the client's clock; rejects with the signal's reason if it
   * aborts first. Always set by the client; optional for contexts built by hand.
   */
  sleep?(ms: number, signal?: AbortSignal): Promise<void>;
}

/**
 * A decision provider. Built-in adapters implement this; you can pass your
 * own implementation in `providers` to integrate anything else.
 */
export interface DecisionProvider {
  /**
   * The provider's own name, e.g. `"gemini"`; built-in adapters take the key
   * in `providers`. The client always routes and reports by that key (a mock
   * registered as `backup` is `"backup"` in results), whatever this says.
   */
  readonly name: string;
  /** Wire protocol identifier, e.g. `"openai"`, `"gemini"`, `"systemone"`. */
  readonly protocol: string;
  /** Model used when a route target names only the provider. */
  readonly defaultModel: string | undefined;
  limits(model: string): ProviderLimits;
  decide(request: PreparedRequest, ctx: ProviderCallContext): Promise<ProviderResponse>;
}

/** An API key, or a function that returns one (e.g. for rotation or OAuth tokens). */
export type KeySource = string | (() => string | undefined | Promise<string | undefined>);

/** Options shared by every built-in provider config. */
export interface BaseProviderOptions {
  /** Defaults to the protocol's public endpoint. */
  baseUrl?: string | undefined;
  /** Explicit key; otherwise read from the provider's conventional env var(s). */
  apiKey?: KeySource | undefined;
  /** Model used when a route target omits the model. */
  defaultModel?: string | undefined;
  /** Extra headers sent with every request; one whose value is `undefined` is left out. */
  headers?: Record<string, string | undefined> | undefined;
  /** Override detected limits (e.g. a local model that only supports 26 options). */
  limits?: OptionalFields<ProviderLimits> | undefined;
}
