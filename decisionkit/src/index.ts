/**
 * decisionkit — one client for decision-model APIs (Gemini Decisions, OpenAI
 * Decisions, TypeSafe Jev / System One, and locally served decision models),
 * with primary/fallback routing that can be reconfigured at runtime.
 */

export {
  DecisionClient,
  createDecisionClient,
  type ClientStatus,
  type ConfigPatch,
  type DecideOptions,
  type DecisionClientConfig,
  type DecisionClientSettings,
  type EscalationPolicy,
  type FallbackPolicy,
  type HedgePolicy,
  type TargetStatus,
  type UntypedDecisionResult,
} from './client.js';

export { q, multiOptionInstructions } from './questions.js';

export { parseRoute, parseTarget, formatTarget, type ResolvedTarget, type RouteSpec, type TargetConfig, type TargetSpec } from './routing.js';

export type {
  Answer,
  AnswerFor,
  AnswersFor,
  AnswersWithRefusalsFor,
  BooleanAnswer,
  BooleanQuestion,
  ChoiceAnswer,
  ChoiceQuestion,
  DecisionInput,
  DecisionRequest,
  DecisionResult,
  InputPart,
  JsonPart,
  LevelSpec,
  MediaPart,
  Modality,
  MultiAnswer,
  MultiQuestion,
  OptionSpec,
  Question,
  QuestionSet,
  RefusalAnswer,
  ScoreAnswer,
  ScoreQuestion,
  TextPart,
  Usage,
} from './types.js';

export {
  AllTargetsFailedError,
  DecisionError,
  RETRYABLE_CODES,
  isDecisionError,
  type AttemptRecord,
  type DecisionErrorCode,
  type DecisionErrorOptions,
} from './core/errors.js';

export type {
  AttemptEvent,
  AttemptFailedEvent,
  CallContext,
  DecisionHooks,
  EscalationEvent,
  FailureEvent,
  FallbackEvent,
  HedgeEvent,
  HookErrorHandler,
  SuccessEvent,
  TargetInfo,
  TargetSkippedEvent,
} from './core/events.js';

export { DEFAULT_RETRY_POLICY, type RetryPolicy } from './core/retry.js';
export { DEFAULT_CIRCUIT_POLICY, type CircuitBreakerPolicy, type CircuitSnapshot, type CircuitState } from './core/circuit.js';
export type { FetchLike } from './core/http.js';
export type { OptionalFields } from './core/options.js';
export type { Clock, RandomSource } from './core/runtime.js';

export { createProvider, isDecisionProvider, PROVIDER_TYPES, type ProviderConfig, type ProviderType } from './providers/index.js';
export { createOpenAIProvider, type OpenAIProviderOptions } from './providers/openai.js';
export { createGeminiProvider, type GeminiProviderOptions } from './providers/gemini.js';
export {
  createSystemOneProvider,
  SYSTEM_ONE_PRESETS,
  type SystemOneImageMode,
  type SystemOnePreset,
  type SystemOnePresetConfig,
  type SystemOneProviderOptions,
} from './providers/systemone.js';
export type {
  BaseProviderOptions,
  DecisionProvider,
  KeySource,
  PreparedQuestion,
  PreparedRequest,
  ProviderAnswer,
  ProviderCallContext,
  ProviderLimits,
  ProviderResponse,
} from './providers/types.js';
