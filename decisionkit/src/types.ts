/**
 * Provider-neutral request / answer model.
 *
 * The vocabulary follows what every decision API has in common:
 *  - `boolean`  — probability that a statement about the input is true
 *                 (Jev/Gemini "noul", OpenAI "predicate").
 *  - `choice`   — one of N mutually exclusive options, with a distribution.
 *  - `score`    — an ordered rubric of levels (0-based), with a distribution.
 *  - `multi`    — multi-label selection; no provider supports it natively, so
 *                 the library expands it into one `boolean` per option.
 */

// ---------------------------------------------------------------------------
// Input ("state" / "context")
// ---------------------------------------------------------------------------

export interface TextPart {
  type: 'text';
  text: string;
}

/** Structured data. Sent natively where supported (Jev state, OpenAI input_json), else as JSON text. */
export interface JsonPart {
  type: 'json';
  data: unknown;
}

/**
 * Binary media. Supply exactly one of `data` (base64 string, data URL or bytes)
 * or `url`. Give `mimeType` with `data`; it may be omitted for a data URL or a
 * PNG, JPEG, GIF or WebP image (detected from its bytes).
 */
export interface MediaPart {
  type: 'image' | 'audio' | 'video' | 'document';
  data?: string | Uint8Array;
  url?: string;
  mimeType?: string;
}

export type InputPart = TextPart | JsonPart | MediaPart;

/** What the questions are about. A plain string is shorthand for one text part. */
export type DecisionInput = string | readonly InputPart[];

export type Modality = 'text' | 'json' | 'image' | 'audio' | 'video' | 'document';

// ---------------------------------------------------------------------------
// Questions
// ---------------------------------------------------------------------------

export interface OptionSpec<V extends string = string> {
  value: V;
  description?: string;
}

export interface LevelSpec<L extends string = string> {
  label: L;
  description?: string;
}

export interface BooleanQuestion {
  type: 'boolean';
  /** The question, or a statement whose truth is estimated. */
  instructions: string;
  /** Optional rubric for what counts as true / false. */
  trueDescription?: string;
  falseDescription?: string;
}

export interface ChoiceQuestion<V extends string = string> {
  type: 'choice';
  instructions: string;
  /** 2+ mutually exclusive, unique option values (optionally described). */
  options: readonly (V | OptionSpec<V>)[];
}

export interface ScoreQuestion<L extends string = string> {
  type: 'score';
  instructions: string;
  /** 2+ ordered levels, lowest first. Level index i is score value i. */
  levels: readonly (L | LevelSpec<L>)[];
}

export interface MultiQuestion<V extends string = string> {
  type: 'multi';
  instructions: string;
  /** Options that may apply independently of each other. */
  options: readonly (V | OptionSpec<V>)[];
  /** Probability at or above which an option counts as selected. Default 0.5. */
  threshold?: number;
}

export type Question = BooleanQuestion | ChoiceQuestion | ScoreQuestion | MultiQuestion;

/** Questions keyed by caller-chosen ids; answers come back under the same keys. */
export type QuestionSet = Readonly<Record<string, Question>>;

// ---------------------------------------------------------------------------
// Answers
// ---------------------------------------------------------------------------

export interface BooleanAnswer {
  type: 'boolean';
  /** P(true) in [0, 1]. */
  probability: number;
  /** `probability >= 0.5`. Apply your own threshold for asymmetric costs. */
  value: boolean;
  /** max(p, 1 - p): probability of the more likely outcome. */
  confidence: number;
  /** The provider's own confidence statistic, if it reported one (semantics differ per provider). */
  providerConfidence?: number;
}

export interface ChoiceAnswer<V extends string = string> {
  type: 'choice';
  /** The most probable option. */
  choice: V;
  /** Probability of `choice`. */
  confidence: number;
  /** Probability per option; every requested option is present. */
  probabilities: Record<V, number>;
  providerConfidence?: number;
}

export interface ScoreAnswer<L extends string = string> {
  type: 'score';
  /** Expected level index (probability-weighted, 0-based); may fall between levels. */
  score: number;
  /** Most probable level index (0-based). */
  level: number;
  /** Label of `level`. */
  label: L;
  /** Probability of `level`. */
  confidence: number;
  /** Probability per level index; length equals the number of levels. */
  probabilities: number[];
  providerConfidence?: number;
}

export interface MultiAnswer<V extends string = string> {
  type: 'multi';
  /** Options whose probability is at or above the question's threshold, most probable first. */
  selected: V[];
  /** Independent probability per option. */
  probabilities: Record<V, number>;
}

/** The provider declined to answer this question (OpenAI, some gateways). */
export interface RefusalAnswer {
  type: 'refusal';
  reason?: string;
}

export type Answer = BooleanAnswer | ChoiceAnswer | ScoreAnswer | MultiAnswer;

type OptionValue<O> = O extends OptionSpec<infer V> ? V : O extends string ? O : never;
type LevelLabel<O> = O extends LevelSpec<infer L> ? L : O extends string ? O : never;

/** Maps a question type to its answer type, preserving literal option values. */
export type AnswerFor<Q> = Q extends ChoiceQuestion<infer _V>
  ? Q extends { options: readonly (infer O)[] }
    ? ChoiceAnswer<OptionValue<O> & string>
    : ChoiceAnswer
  : Q extends MultiQuestion<infer _V>
    ? Q extends { options: readonly (infer O)[] }
      ? MultiAnswer<OptionValue<O> & string>
      : MultiAnswer
    : Q extends BooleanQuestion
      ? BooleanAnswer
      : Q extends ScoreQuestion<infer _L>
        ? Q extends { levels: readonly (infer O)[] }
          ? ScoreAnswer<LevelLabel<O> & string>
          : ScoreAnswer
        : Answer;

export type AnswersFor<Q extends QuestionSet> = { -readonly [K in keyof Q]: AnswerFor<Q[K]> };
export type AnswersWithRefusalsFor<Q extends QuestionSet> = {
  -readonly [K in keyof Q]: AnswerFor<Q[K]> | RefusalAnswer;
};

// ---------------------------------------------------------------------------
// Request / result
// ---------------------------------------------------------------------------

export interface Usage {
  inputTokens?: number;
  outputTokens?: number;
  totalTokens?: number;
}

export interface DecisionRequest<Q extends QuestionSet = QuestionSet> {
  input: DecisionInput;
  questions: Q;
}

export interface DecisionResult<Q extends QuestionSet = QuestionSet, A = AnswersFor<Q>> {
  answers: A;
  /** Ids of questions the provider refused (only non-empty with `allowRefusals`). */
  refusals: (keyof Q & string)[];
  /** Provider instance name that produced the answers. */
  provider: string;
  /** Model that answered, as reported by the provider (falls back to the requested model). */
  model: string;
  /** `"<provider>/<model>"` of the route target that succeeded. */
  target: string;
  /** Position of `target` in the route (0 = primary). */
  targetIndex: number;
  /** Id of this call (`DecideOptions.requestId` or generated), as in hook events. */
  requestId: string;
  /**
   * A second opinion was sought because an answer was too uncertain (see
   * `escalate`). It is also true when that second opinion failed and the
   * earlier answer was returned: `target`/`targetIndex` say which one it is.
   */
  escalated: boolean;
  /** Another target was started in parallel because one was slow (see `hedge`). */
  hedged: boolean;
  /**
   * Token counts of the answering target, summed across chunks. A count is
   * left out unless every chunk reported it (a chunk's total may be its input
   * plus output); empty when the provider reports none.
   */
  usage: Usage;
  /**
   * Every attempt made, including failed and skipped ones, in the order they
   * ended (with hedging, a later target can end before an earlier one).
   */
  attempts: import('./core/errors.js').AttemptRecord[];
  /** Wall time for the whole call, including retries and fallbacks. */
  durationMs: number;
  /** Provider request ids (one per chunk). */
  requestIds: string[];
  /** Non-fatal notes, e.g. lossy input conversions. */
  warnings: string[];
  /** Raw provider response bodies (one per chunk), for debugging. */
  raw: unknown[];
}
