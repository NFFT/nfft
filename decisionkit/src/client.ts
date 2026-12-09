import { CircuitBreaker, DEFAULT_CIRCUIT_POLICY, type CircuitBreakerPolicy, type CircuitSnapshot } from './core/circuit.js';
import {
  AllTargetsFailedError,
  DecisionError,
  ERROR_CODES,
  isAbortError,
  toDecisionError,
  type AttemptRecord,
  type DecisionErrorCode,
} from './core/errors.js';
import { emit, type CallContext, type DecisionHooks, type HookErrorHandler, type TargetInfo } from './core/events.js';
import type { FetchLike } from './core/http.js';
import { checkOptionKeys, keysOf, show, suggest, type OptionalFields } from './core/options.js';
import { resolveRetryPolicy, retryDelay, type RetryPolicy } from './core/retry.js';
import { abortReason, makeTimeoutError, systemClock, type Clock, type RandomSource } from './core/runtime.js';
import { finalizeAnswers } from './finalize.js';
import { createProvider, isDecisionProvider, type ProviderConfig } from './providers/index.js';
import type { DecisionProvider, PreparedRequest, ProviderAnswer, ProviderResponse } from './providers/types.js';
import { checkLimits, chunkQuestions, prepareRequest, type Prepared } from './questions.js';
import { configError, formatTarget, parseRoute, parseTarget, type ResolvedTarget, type RouteSpec, type TargetSpec } from './routing.js';
import type {
  Answer,
  AnswerFor,
  AnswersFor,
  AnswersWithRefusalsFor,
  DecisionInput,
  DecisionRequest,
  DecisionResult,
  Question,
  QuestionSet,
  RefusalAnswer,
  Usage,
} from './types.js';

// ---------------------------------------------------------------------------
// Configuration types
// ---------------------------------------------------------------------------

/**
 * Asks another target for a second opinion when a successful answer is not
 * confident enough. Either a synchronous predicate over the result (one that
 * throws counts as `false`), or a declarative rule: escalate when any (listed) question is a
 * refusal or its `confidence` is below `minConfidence` (for `multi`, any
 * option's max(p, 1 − p)).
 *
 * The unsure answer is kept and the next enabled target is tried (or a hedge
 * already running is awaited); the first answer that is not unsure is
 * returned. If none comes (later targets are unsure too, fail, or the call
 * times out), the kept answer from furthest along the route is returned, with
 * `escalated: true`; a caller abort still fails the call. An unsure answer
 * with no target left to ask is returned as it is.
 */
export type EscalationPolicy =
  | ((result: UntypedDecisionResult) => boolean)
  | { minConfidence: number; questions?: readonly string[] };

/** A decision result without question-specific typing (refusals possible). */
export type UntypedDecisionResult = DecisionResult<QuestionSet, Record<string, Answer | RefusalAnswer>>;

/**
 * Hedged requests: when the running target(s) have not answered after
 * `afterMs`, start the next target in parallel and take the first answer
 * (the others are cancelled). Trades extra calls for lower tail latency.
 */
export interface HedgePolicy {
  /**
   * How long after the latest target was started (with no answer yet) to
   * start the next enabled one. Non-negative and finite; 0 starts targets
   * together, up to `maxParallel`.
   */
  afterMs: number;
  /** Maximum targets in flight at once. Default 2. */
  maxParallel?: number | undefined;
}

export type FallbackPolicy = readonly DecisionErrorCode[] | ((error: DecisionError) => boolean);

export interface DecisionClientSettings {
  /** Retry policy per target and chunk (before falling back). */
  retry: RetryPolicy;
  circuitBreaker: CircuitBreakerPolicy;
  /** Budget for a whole `decide()` call across all retries and fallbacks. Default 60 000 ms. */
  timeoutMs: number;
  /** Budget for a single HTTP attempt. Default 15 000 ms. */
  attemptTimeoutMs: number;
  /**
   * Which errors move on to the next target. Default: every error except
   * `aborted` (availability first: a request one provider rejects — e.g. an
   * unknown model id — may well succeed on another).
   */
  fallbackOn: FallbackPolicy;
  escalate: EscalationPolicy | undefined;
  hedge: HedgePolicy | undefined;
  /** Return per-question refusals instead of treating them as failures. Default false. */
  allowRefusals: boolean;
  /** Concurrent requests when questions exceed a target's per-request limit. Default 4. */
  maxConcurrentChunks: number;
}

/**
 * Client configuration. `Refusals` is the type of `allowRefusals`: write
 * `DecisionClientConfig<true>` for a typed config object that enables it.
 * Per-call options override a target's settings, which override these;
 * `fallbackOn`, `circuitBreaker` and `maxConcurrentChunks` are client-wide only.
 */
export interface DecisionClientConfig<Refusals extends boolean = false> {
  /** Provider instances by name: declarative configs or custom `DecisionProvider` objects. */
  providers: Record<string, ProviderConfig | DecisionProvider>;
  /** Default route: primary first, then fallbacks. Required unless `defaultRoute` names one of `routes`. */
  route?: RouteSpec | undefined;
  /** Named routes selectable per call (`{ route: 'cheap' }`) or at runtime (`useRoute`). */
  routes?: Record<string, RouteSpec> | undefined;
  /** Name of the route in `routes` to start on; give it instead of `route`, not with it. */
  defaultRoute?: string | undefined;
  /** Retry policy, merged field by field over the defaults of {@link RetryPolicy}. */
  retry?: OptionalFields<RetryPolicy> | undefined;
  /** Per-target circuit breaker, merged over the defaults of {@link CircuitBreakerPolicy}. */
  circuitBreaker?: OptionalFields<CircuitBreakerPolicy> | undefined;
  /** Budget for a whole `decide()` call across all retries, fallbacks and hedges. Default 60 000 ms; `Infinity` for none. */
  timeoutMs?: number | undefined;
  /** Budget for a single provider request (one attempt of one chunk). Default 15 000 ms; `Infinity` for none. */
  attemptTimeoutMs?: number | undefined;
  /**
   * Which errors move on to the next target: a list of error codes or a
   * synchronous predicate (one that throws means no; an async function is
   * rejected when configured). Default: every error. `aborted`
   * never falls back; a skipped target (disabled, open circuit, …) always does.
   */
  fallbackOn?: FallbackPolicy | undefined;
  /** Second opinions for unsure answers. Default: off (`false`/`undefined`). */
  escalate?: EscalationPolicy | false | undefined;
  /** Parallel requests for tail latency. Default: off (`false`/`undefined`). */
  hedge?: HedgePolicy | false | undefined;
  /** Return per-question refusals (typed into every answer) instead of failing over. Default false. */
  allowRefusals?: Refusals | undefined;
  /** Chunks of one target sent at once when the questions exceed its `maxQuestions`. Default 4. */
  maxConcurrentChunks?: number | undefined;
  /** Event hooks: one object or a list. More can be added later with `on()`. */
  hooks?: DecisionHooks | readonly DecisionHooks[] | undefined;
  /** Receives exceptions thrown by hooks (which never break a request). Default: ignored. */
  onHookError?: HookErrorHandler | undefined;
  /** Custom fetch (proxies, instrumentation, tests). Defaults to `globalThis.fetch`. */
  fetch?: FetchLike | undefined;
  /** Time source for timeouts, backoff and cooldowns (tests: `ManualClock`). Default: the system clock. */
  clock?: Clock | undefined;
  /** Randomness for backoff jitter and generated request ids (tests). Default `Math.random`. */
  random?: RandomSource | undefined;
}

/**
 * Per-call options. They override the target's and the client's settings;
 * every field may be `undefined`, which means "use those". `fallbackOn`,
 * `circuitBreaker` and `maxConcurrentChunks` cannot be set per call.
 */
export interface DecideOptions {
  /** A route name, a target list, or a `"provider/model, ..."` string. Default: the client's active route. */
  route?: RouteSpec | undefined;
  /** Aborts the call: it fails with `aborted`, without falling back. */
  signal?: AbortSignal | undefined;
  /** Budget for this whole call (`Infinity` for none). Overrides the client's `timeoutMs`. */
  timeoutMs?: number | undefined;
  /** Budget for a single provider request. Overrides the target's and the client's. */
  attemptTimeoutMs?: number | undefined;
  /** Merged field by field over the target's retry policy (itself merged over the client's). */
  retry?: OptionalFields<RetryPolicy> | undefined;
  /** Overrides the client's escalation policy; `false` turns it off for this call. */
  escalate?: EscalationPolicy | false | undefined;
  /** Overrides the client's hedge policy; `false` turns it off for this call. */
  hedge?: HedgePolicy | false | undefined;
  /** Overrides the client's `allowRefusals` (and the answer types with it). */
  allowRefusals?: boolean | undefined;
  /** Id for this call, passed to every hook event and returned on the result. Default: generated. */
  requestId?: string | undefined;
  /** Free-form context (tenant, trace id, ...) passed to every hook event of this call. */
  metadata?: Readonly<Record<string, unknown>> | undefined;
}

export interface TargetStatus {
  label: string;
  provider: string;
  model: string | undefined;
  enabled: boolean;
  circuit: CircuitSnapshot;
}

export interface ClientStatus {
  /** The policies in effect (after `configure()`). `escalate` / `fallbackOn` functions show as `'custom'`, the built-in fallback policy as `'default'`. */
  settings: {
    timeoutMs: number;
    attemptTimeoutMs: number;
    retry: RetryPolicy;
    circuitBreaker: CircuitBreakerPolicy;
    fallbackOn: readonly DecisionErrorCode[] | 'default' | 'custom';
    escalate: { minConfidence: number; questions?: readonly string[] } | 'custom' | undefined;
    hedge: HedgePolicy | undefined;
    allowRefusals: boolean;
    maxConcurrentChunks: number;
  };
  routeName: string | undefined;
  route: string[];
  routes: Record<string, string[]>;
  providers: string[];
  disabled: string[];
  targets: TargetStatus[];
}

type RouteRef = { kind: 'named'; name: string } | { kind: 'inline'; targets: ResolvedTarget[] };

// ---------------------------------------------------------------------------
// Client
// ---------------------------------------------------------------------------

const DEFAULT_TIMEOUT_MS = 60_000;
const DEFAULT_ATTEMPT_TIMEOUT_MS = 15_000;

let requestCounter = 0;

/** Falls back on every error except a caller abort. */
const defaultFallbackOn: FallbackPolicy = (error) => error.code !== 'aborted';

/** `" p / m "` → `"p/m"`, `"p/"` → `"p"`, matching how routes parse targets. */
function normalizeDisableName(providerOrTarget: string): string {
  const { provider, model } = parseTarget(providerOrTarget);
  return formatTarget({ provider, model });
}

/**
 * Routes decision requests across providers with retries, circuit breaking,
 * fallbacks and optional confidence-based escalation. All routing state can
 * be changed at runtime; in-flight calls keep the route they started with.
 */
export class DecisionClient<Refusals extends boolean = false> {
  private readonly providers = new Map<string, DecisionProvider>();
  private readonly providerConfigs = new Map<string, ProviderConfig | DecisionProvider>();
  private readonly routes = new Map<string, ResolvedTarget[]>();
  private active: RouteRef;
  private readonly disabled = new Set<string>();
  /** Calls waiting to hedge while every later target is disabled; woken by enable(). */
  /**
   * Calls waiting for a later target to become usable (every later one was
   * disabled). Woken by enable() and by provider changes, which can make a
   * route entry resolve to an enabled target; a spurious wake just re-checks.
   */
  private readonly onTargetsChanged = new Set<() => void>();
  private readonly circuits = new Map<string, CircuitBreaker>();
  private readonly hooks: DecisionHooks[] = [];
  private settings: DecisionClientSettings;
  private readonly fetchImpl: FetchLike;
  private readonly clock: Clock;
  private readonly random: RandomSource;
  private readonly onHookError: HookErrorHandler | undefined;

  /**
   * `allowRefusals: true` in the config makes refusals part of every
   * answer's type (`Refusals` is inferred from the literal).
   */
  constructor(config: DecisionClientConfig<Refusals>) {
    if (typeof config !== 'object' || config === null) throw configError('config must be an object');
    // checkShapes first: its null message names the ways to switch things off.
    checkShapes('config', config, CONFIG_KEYS);
    checkOptionKeys('config', config, CONFIG_KEYS, {
      advice: { fallbacks: "fallbacks follow the primary in `route`: route: ['primary', 'fallback']" },
    });
    checkPolicyKeys('config', config);
    this.clock = config.clock ?? systemClock;
    this.random = config.random ?? Math.random;
    this.onHookError = config.onHookError;
    const f = config.fetch ?? (globalThis.fetch as FetchLike | undefined);
    if (!f) throw configError('no fetch implementation available; pass `fetch` in the config');
    this.fetchImpl = config.fetch ?? ((input, init) => globalThis.fetch(input, init));

    this.settings = {
      retry: resolveRetryPolicy(config.retry),
      circuitBreaker: { ...DEFAULT_CIRCUIT_POLICY, ...stripUndefined<CircuitBreakerPolicy>(config.circuitBreaker) },
      timeoutMs: config.timeoutMs ?? DEFAULT_TIMEOUT_MS,
      attemptTimeoutMs: config.attemptTimeoutMs ?? DEFAULT_ATTEMPT_TIMEOUT_MS,
      fallbackOn: config.fallbackOn === undefined ? defaultFallbackOn : ownFallbackOn(config.fallbackOn),
      escalate: ownEscalate(config.escalate),
      hedge: ownHedge(config.hedge),
      allowRefusals: config.allowRefusals ?? false,
      maxConcurrentChunks: config.maxConcurrentChunks ?? 4,
    };
    validateSettings(this.settings);

    if (Array.isArray(config.providers)) {
      throw configError("providers must be an object keyed by provider name, e.g. { local: { type: 'ollama' } }, not an array");
    }
    if (!config.providers || typeof config.providers !== 'object' || Object.keys(config.providers).length === 0) {
      throw configError('at least one provider must be configured');
    }
    for (const [name, provider] of Object.entries(config.providers)) this.installProvider(name, provider);

    for (const [name, route] of Object.entries(config.routes ?? {})) {
      checkRouteName(name);
      this.routes.set(name, this.checkRoute(parseRoute(route)));
    }

    if (config.route !== undefined && config.defaultRoute !== undefined) {
      // One of them would be ignored; which one the caller meant is a guess.
      throw configError(`pass either \`route\` or \`defaultRoute\` ("${config.defaultRoute}"), not both`);
    }
    if (config.route !== undefined) {
      this.active = { kind: 'inline', targets: this.checkRoute(parseRoute(config.route)) };
    } else if (config.defaultRoute !== undefined) {
      if (!this.routes.has(config.defaultRoute)) throw configError(`defaultRoute "${config.defaultRoute}" is not defined in routes`);
      this.active = { kind: 'named', name: config.defaultRoute };
    } else if (Object.keys(config.providers).length === 1) {
      const provider = Object.keys(config.providers)[0]!;
      if (!this.providers.get(provider)!.defaultModel) {
        throw configError(
          `provider "${provider}" has no default model: set its \`defaultModel\` or a \`route\` such as "${provider}/<model>"`,
        );
      }
      this.active = { kind: 'inline', targets: [{ provider, model: undefined }] };
    } else {
      throw configError('a `route` (or `defaultRoute`) is required when more than one provider is configured');
    }

    const hooks = config.hooks;
    if (hooks) {
      for (const h of Array.isArray(hooks) ? hooks : [hooks as DecisionHooks]) {
        if (typeof h !== 'object' || h === null) {
          throw configError(`config.hooks must be a hooks object or a list of them, e.g. { onFailure(event) { … } }; got ${show(h)}${Array.isArray(hooks) ? ' in the list' : ''}`);
        }
        this.on(h);
      }
    }
  }

  // -------------------------------------------------------------------------
  // Decisions
  // -------------------------------------------------------------------------

  /**
   * Asks the questions about the input and returns typed, normalized answers.
   * Throws a `DecisionError` (with `attempts`) when no target could answer.
   */
  decide<const Q extends QuestionSet>(
    request: DecisionRequest<Q>,
    options: DecideOptions & { allowRefusals: true },
  ): Promise<DecisionResult<Q, AnswersWithRefusalsFor<Q>>>;
  decide<const Q extends QuestionSet>(
    request: DecisionRequest<Q>,
    options: DecideOptions & { allowRefusals: false },
  ): Promise<DecisionResult<Q>>;
  decide<const Q extends QuestionSet>(
    request: DecisionRequest<Q>,
    options?: DecideOptions & { allowRefusals?: undefined },
  ): Promise<DecisionResult<Q, [Refusals] extends [false] ? AnswersFor<Q> : AnswersWithRefusalsFor<Q>>>;
  /** `allowRefusals` not known statically: refusals are possible. */
  decide<const Q extends QuestionSet>(request: DecisionRequest<Q>, options: DecideOptions): Promise<DecisionResult<Q, AnswersWithRefusalsFor<Q>>>;
  async decide<const Q extends QuestionSet>(
    request: DecisionRequest<Q>,
    options: DecideOptions = {},
  ): Promise<DecisionResult<Q, AnswersFor<Q> | AnswersWithRefusalsFor<Q>>> {
    const result = await this.execute(request?.input, request?.questions, options, request);
    return result as unknown as DecisionResult<Q, AnswersFor<Q>>;
  }

  /**
   * Asks a single question and returns just its answer. A refusal is never
   * returned here, even on a client created with `allowRefusals: true`: it
   * counts as a failure and falls back (use `decide` to receive refusals).
   */
  async ask<const Qn extends Question>(
    input: DecisionInput,
    question: Qn,
    options: Omit<DecideOptions, 'allowRefusals'> = {},
  ): Promise<AnswerFor<Qn>> {
    const result = await this.execute(input, { answer: question }, options, undefined, 'ask()');
    return result.answers['answer'] as AnswerFor<Qn>;
  }

  // -------------------------------------------------------------------------
  // Runtime configuration
  // -------------------------------------------------------------------------

  /** Replaces the active route (primary first). */
  setRoute(route: RouteSpec): this {
    this.active = { kind: 'inline', targets: this.checkRoute(parseRoute(route)) };
    return this;
  }

  /** Activates a named route. */
  useRoute(name: string): this {
    if (!this.routes.has(name)) throw configError(`unknown route "${name}"${this.routeHint(name)}`);
    this.active = { kind: 'named', name };
    return this;
  }

  /** Adds or replaces a named route. */
  defineRoute(name: string, route: RouteSpec): this {
    checkRouteName(name);
    this.routes.set(name, this.checkRoute(parseRoute(route)));
    return this;
  }

  removeRoute(name: string): this {
    if (this.active.kind === 'named' && this.active.name === name) throw configError(`route "${name}" is active`);
    this.routes.delete(name);
    return this;
  }

  /**
   * Makes `target` the primary; it is moved to the front (or inserted) and the
   * rest keep their order. A target given as a string keeps the per-target
   * settings it already has in the route. The result is an inline route (a
   * named route that was active is left unchanged).
   */
  setPrimary(target: TargetSpec): this {
    const current = this.activeTargets();
    const [parsed] = parseRoute([target]);
    const label = this.label(parsed!);
    const existing = typeof target === 'string' ? current.find((t) => this.label(t) === label) : undefined;
    return this.setRouteTargets([existing ?? parsed!, ...current.filter((t) => this.label(t) !== label)]);
  }

  /** Keeps the current primary and replaces everything after it (`[]` or `''` for none). Results in an inline route. */
  setFallbacks(fallbacks: RouteSpec): this {
    const [primary] = this.activeTargets();
    const empty = Array.isArray(fallbacks) ? fallbacks.length === 0 : typeof fallbacks === 'string' && fallbacks.trim() === '';
    return this.setRouteTargets([primary!, ...(empty ? [] : parseRoute(fallbacks))]);
  }

  /** Adds a provider instance at runtime. */
  addProvider(name: string, provider: ProviderConfig | DecisionProvider): this {
    if (this.providers.has(name)) throw configError(`provider "${name}" already exists; use updateProvider`);
    this.installProvider(name, provider);
    // A call whose route still names this provider (removed, then re-added) can use it now.
    this.wakeWaiters();
    return this;
  }

  /**
   * Updates a provider. With a config object the change is shallow-merged into
   * the existing config (e.g. `{ apiKey: newKey }` to rotate a key) and the
   * provider is rebuilt; with a `DecisionProvider` instance it is replaced.
   * Fields that are `undefined` keep their value. Circuit breakers of the
   * provider are reset. A `type` different from the
   * current one replaces the config instead. Throws (and changes nothing) if
   * a route would be left with a target that has no model.
   */
  updateProvider(name: string, update: Partial<ProviderConfig> | DecisionProvider): this {
    const current = this.providerConfigs.get(name);
    if (!current) throw configError(`unknown provider "${name}"`);
    let next: ProviderConfig | DecisionProvider;
    if (isDecisionProvider(update)) next = update;
    else if (isDecisionProvider(current)) throw configError(`provider "${name}" is a custom instance; pass a new instance`);
    // A different `type` is a different protocol: its options replace the old ones instead of merging.
    else if (update.type !== undefined && update.type !== current.type) next = update as ProviderConfig;
    // Merged like configure(): an undefined field keeps its value (apiKey: undefined must not drop the key).
    else next = { ...current, ...definedFields(update) } as ProviderConfig;
    const previous = this.providers.get(name)!;
    this.installProvider(name, next);
    try {
      // Routes must still resolve (e.g. a target relying on the old default model).
      this.checkRoute(this.activeTargets());
      for (const targets of this.routes.values()) this.checkRoute(targets);
    } catch (error) {
      this.providers.set(name, previous);
      this.providerConfigs.set(name, current);
      throw error;
    }
    this.resetCircuitsOf(name);
    // A new default model can move a route entry off a disabled target.
    this.wakeWaiters();
    return this;
  }

  /** Removes a provider. Fails if a route still references it, unless `prune` drops those targets. */
  removeProvider(name: string, options: { prune?: boolean } = {}): this {
    if (!this.providers.has(name)) return this;
    const uses = (targets: ResolvedTarget[]) => targets.some((t) => t.provider === name);
    const referencing = [
      ...(this.active.kind === 'inline' && uses(this.active.targets) ? ['<active route>'] : []),
      ...[...this.routes].filter(([, targets]) => uses(targets)).map(([n]) => n),
    ];
    if (referencing.length && !options.prune) {
      throw configError(`provider "${name}" is used by route(s) ${referencing.join(', ')}; pass { prune: true } to drop those targets`);
    }
    if (options.prune) {
      const pruned = (targets: ResolvedTarget[], label: string) => {
        const left = targets.filter((t) => t.provider !== name);
        if (left.length === 0) throw configError(`removing provider "${name}" would leave ${label} empty`);
        return left;
      };
      const nextActive = this.active.kind === 'inline' ? pruned(this.active.targets, 'the active route') : undefined;
      const nextRoutes = [...this.routes].map(([n, t]) => [n, uses(t) ? pruned(t, `route "${n}"`) : t] as const);
      if (nextActive) this.active = { kind: 'inline', targets: nextActive };
      for (const [n, t] of nextRoutes) this.routes.set(n, t);
    }
    this.providers.delete(name);
    this.providerConfigs.delete(name);
    // A provider added later under the same name starts enabled.
    for (const label of [...this.disabled]) {
      if (label === name || label.startsWith(`${name}/`)) this.disabled.delete(label);
    }
    this.resetCircuitsOf(name);
    return this;
  }

  /**
   * Temporarily skips a provider (`"jev"`) or one target (`"jev/jev-1.14.0"`).
   * Throws for an unknown provider, so a typo cannot pass for a kill switch.
   */
  disable(providerOrTarget: string): this {
    this.disabled.add(this.checkDisableName(providerOrTarget));
    return this;
  }

  /** Undoes `disable`. */
  enable(providerOrTarget: string): this {
    const name = normalizeDisableName(providerOrTarget);
    if (!this.disabled.has(name)) this.checkDisableName(name);
    if (this.disabled.delete(name)) this.wakeWaiters();
    return this;
  }

  /**
   * Validates a provider (`"jev"`) or target (`"jev/jev-1.14.0"`) name. A
   * target must be known: in a route, the provider's default model, or used
   * by an earlier call (per-call routes), so a model typo cannot pass for a
   * kill switch either.
   */
  private checkDisableName(providerOrTarget: string): string {
    const name = normalizeDisableName(providerOrTarget);
    const slash = name.indexOf('/');
    const provider = slash === -1 ? name : name.slice(0, slash);
    if (!this.providers.has(provider)) {
      throw configError(`unknown provider "${provider}" (known: ${[...this.providers.keys()].join(', ')})`);
    }
    if (slash === -1) return name;
    const known = this.knownTargets(provider);
    if (!known.includes(name)) {
      // Suggest on the model alone: the shared "provider/" prefix says nothing.
      const model = suggest(name.slice(slash + 1), known.map((l) => l.slice(slash + 1)));
      const hint = model === undefined ? '' : ` (did you mean "${provider}/${model}"?)`;
      throw configError(
        `unknown target "${name}"${hint}; known targets of "${provider}": ${known.join(', ') || 'none'}. ` +
          `A target is known once a route names it or a call has used it; disable("${provider}") covers every model of the provider`,
      );
    }
    return name;
  }

  /** Labels of the provider's targets in routes, its default model, and those calls have used. */
  private knownTargets(provider: string): string[] {
    const labels = new Set<string>();
    const add = (t: ResolvedTarget) => {
      if (t.provider === provider) labels.add(this.label(t));
    };
    for (const t of this.activeTargets()) add(t);
    for (const targets of this.routes.values()) targets.forEach(add);
    add({ provider, model: undefined });
    for (const label of this.circuits.keys()) if (label.startsWith(`${provider}/`)) labels.add(label);
    for (const label of this.disabled) if (label.startsWith(`${provider}/`)) labels.add(label);
    return [...labels].filter((l) => l.includes('/'));
  }

  /**
   * Adjusts policies at runtime. Omitted or `undefined` fields keep their
   * current value; `escalate: false` / `hedge: false` switch those off.
   */
  configure(patch: ConfigPatch): this {
    if (!isPlainObjectLike(patch)) throw configError(`configure() takes an object of settings, got ${show(patch)}`);
    for (const key of ['allowRefusals', 'providers', 'route', 'routes', 'defaultRoute', 'hooks', 'onHookError', 'fetch', 'clock', 'random']) {
      // undefined means "unchanged" here like everywhere in configure().
      if ((patch as Record<string, unknown>)[key] !== undefined) {
        throw configError(
          key === 'allowRefusals'
            ? 'allowRefusals is fixed at construction (it determines the answer types); pass it per call instead'
            : `configure() cannot change \`${key}\`; use the dedicated method (setRoute, addProvider, on, ...)`,
        );
      }
    }
    checkShapes('configure()', patch, PATCH_KEYS);
    checkOptionKeys('configure()', patch, PATCH_KEYS, {
      // route, providers, … are rejected above with their dedicated methods named.
      advice: { fallbacks: 'use setFallbacks()' },
    });
    checkPolicyKeys('configure()', patch);
    const next: DecisionClientSettings = { ...this.settings };
    if (patch.retry) next.retry = resolveRetryPolicy(this.settings.retry, patch.retry);
    if (patch.circuitBreaker) next.circuitBreaker = { ...this.settings.circuitBreaker, ...stripUndefined<CircuitBreakerPolicy>(patch.circuitBreaker) };
    if (patch.timeoutMs !== undefined) next.timeoutMs = patch.timeoutMs;
    if (patch.attemptTimeoutMs !== undefined) next.attemptTimeoutMs = patch.attemptTimeoutMs;
    if (patch.fallbackOn !== undefined) next.fallbackOn = ownFallbackOn(patch.fallbackOn);
    if (patch.escalate !== undefined) next.escalate = ownEscalate(patch.escalate);
    if (patch.hedge !== undefined) next.hedge = ownHedge(patch.hedge);
    if (patch.maxConcurrentChunks !== undefined) next.maxConcurrentChunks = patch.maxConcurrentChunks;
    validateSettings(next);
    this.settings = next;
    for (const breaker of this.circuits.values()) breaker.updatePolicy(next.circuitBreaker);
    return this;
  }

  /** Subscribes to routing events; returns an unsubscribe function. */
  on(hooks: DecisionHooks): () => void {
    if (typeof hooks !== 'object' || hooks === null) {
      throw configError('on() takes a hooks object, e.g. on({ onSuccess(event) { … }, onFailure(event) { … } })');
    }
    // Hooks objects are often class instances with fields and helpers of their
    // own: only functions named like a hook are checked. An own `onX` function
    // is checked; a method (inherited, as in a class) only when it is a near
    // miss of a hook name, so framework lifecycle methods such as NestJS's
    // `onModuleInit` pass.
    checkOptionKeys('hooks', hooks, HOOK_KEYS, {
      inherited: true,
      applies: (key, value) => {
        if (typeof value !== 'function' || !/^on/i.test(key)) return false;
        const nearMiss = suggest(key, HOOK_KEYS) !== undefined;
        return Object.hasOwn(hooks, key) ? /^on[A-Z]/.test(key) || nearMiss : nearMiss;
      },
    });
    this.hooks.push(hooks);
    // One-shot: a second call must not remove another registration of the same object.
    let subscribed = true;
    return () => {
      if (!subscribed) return;
      subscribed = false;
      const i = this.hooks.lastIndexOf(hooks);
      if (i !== -1) this.hooks.splice(i, 1);
    };
  }

  /** Closes circuit breakers: all, one provider's, or one target's (`"provider/model"`). */
  resetCircuits(providerOrTarget?: string): this {
    // Same names as disable(): a typo throws rather than resetting nothing.
    return this.resetCircuitsOf(providerOrTarget === undefined ? undefined : this.checkDisableName(providerOrTarget));
  }

  private resetCircuitsOf(providerOrTarget: string | undefined): this {
    // A provider name (no "/") covers its targets; a target is matched exactly
    // (models may contain "/": "or/vendor" must not reset "or/vendor/model-x").
    const provider = providerOrTarget !== undefined && !providerOrTarget.includes('/');
    for (const [label, breaker] of this.circuits) {
      if (providerOrTarget === undefined || label === providerOrTarget || (provider && label.startsWith(`${providerOrTarget}/`))) {
        breaker.reset();
      }
    }
    return this;
  }

  /** A snapshot of routing state for dashboards and health checks. */
  status(): ClientStatus {
    const describe = (targets: ResolvedTarget[]) => targets.map((t) => this.label(t));
    const active = this.activeTargets();
    const targets = new Map<string, ResolvedTarget>();
    for (const t of [...active, ...[...this.routes.values()].flat()]) targets.set(this.label(t), t);
    const st = this.settings;
    return {
      settings: {
        timeoutMs: st.timeoutMs,
        attemptTimeoutMs: st.attemptTimeoutMs,
        retry: { ...st.retry },
        circuitBreaker: { ...st.circuitBreaker },
        fallbackOn: st.fallbackOn === defaultFallbackOn ? 'default' : typeof st.fallbackOn === 'function' ? 'custom' : [...st.fallbackOn],
        escalate:
          typeof st.escalate === 'function'
            ? 'custom'
            : st.escalate && { ...st.escalate, ...(st.escalate.questions && { questions: [...st.escalate.questions] }) },
        hedge: st.hedge && { ...st.hedge },
        allowRefusals: st.allowRefusals,
        maxConcurrentChunks: st.maxConcurrentChunks,
      },
      routeName: this.active.kind === 'named' ? this.active.name : undefined,
      route: describe(active),
      routes: Object.fromEntries([...this.routes].map(([n, t]) => [n, describe(t)])),
      providers: [...this.providers.keys()],
      disabled: [...this.disabled],
      targets: [...targets.entries()].map(([label, t]) => ({
        label,
        provider: t.provider,
        model: this.resolveModel(t),
        enabled: !this.isDisabled(t),
        circuit: this.circuits.get(label)?.snapshot() ?? { state: 'closed', consecutiveFailures: 0 },
      })),
    };
  }

  /** The provider instance registered under `name` (e.g. to call provider-specific helpers). */
  getProvider(name: string): DecisionProvider | undefined {
    return this.providers.get(name);
  }

  // -------------------------------------------------------------------------
  // Internals: configuration
  // -------------------------------------------------------------------------

  private wakeWaiters(): void {
    for (const wake of [...this.onTargetsChanged]) wake();
  }

  private installProvider(name: string, provider: ProviderConfig | DecisionProvider): void {
    if (typeof name !== 'string' || !name || name.includes('/') || name.trim() !== name) {
      throw configError(`invalid provider name ${show(name)} (must be a non-empty string, without "/" or surrounding spaces)`);
    }
    const instance = isDecisionProvider(provider) ? provider : createProvider(name, provider);
    this.providers.set(name, instance);
    // A copy: changes to the caller's object must not leak into a later updateProvider().
    this.providerConfigs.set(name, isDecisionProvider(provider) ? provider : { ...provider });
  }

  private checkRoute(targets: ResolvedTarget[]): ResolvedTarget[] {
    const seen = new Set<string>();
    for (const t of targets) {
      if (!this.providers.has(t.provider)) {
        throw configError(`route references unknown provider "${t.provider}" (known: ${[...this.providers.keys()].join(', ')})`);
      }
      if (this.resolveModel(t) === undefined) {
        throw configError(`target "${t.provider}" has no model: name one ("${t.provider}/<model>") or set the provider's defaultModel`);
      }
      const label = this.label(t);
      if (seen.has(label)) throw configError(`route lists ${label} twice`);
      seen.add(label);
      positive(`target "${label}": attemptTimeoutMs`, t.attemptTimeoutMs, true);
      if (t.retry !== undefined) {
        checkShapes(`target "${label}"`, { retry: t.retry });
        checkOptionKeys(`target "${label}": retry`, t.retry, RETRY_KEYS);
        validateRetry(resolveRetryPolicy(t.retry));
      }
    }
    return targets;
  }

  /** Installs an inline route; later duplicates of a target (same resolved label) are dropped. */
  private setRouteTargets(targets: ResolvedTarget[]): this {
    const seen = new Set<string>();
    const unique = targets.filter((t) => {
      const label = this.label(t);
      if (seen.has(label)) return false;
      seen.add(label);
      return true;
    });
    this.active = { kind: 'inline', targets: this.checkRoute(unique) };
    return this;
  }

  private activeTargets(): ResolvedTarget[] {
    return this.active.kind === 'named' ? (this.routes.get(this.active.name) ?? []) : this.active.targets;
  }

  /** ` (did you mean "cheap"?)` for a near-miss route (or provider) name, else ` (known routes: …)`. */
  private routeHint(name: string, providersToo = false): string {
    const near = suggest(name, [...this.routes.keys(), ...(providersToo ? this.providers.keys() : [])]);
    if (near !== undefined) return ` (did you mean "${near}"?)`;
    return providersToo ? '' : ` (known routes: ${[...this.routes.keys()].join(', ') || 'none'})`;
  }

  private resolveRouteOption(route: RouteSpec | undefined): ResolvedTarget[] {
    if (route === undefined) return this.activeTargets();
    if (typeof route === 'string') {
      const name = route.trim();
      if (this.routes.has(name)) return this.routes.get(name)!;
      // A bare word that is neither a route nor a provider is most likely a mistyped route name.
      if (/^[^\s,/]+$/.test(name) && !this.providers.has(name)) {
        throw configError(
          `unknown route or provider "${name}"${this.routeHint(name, true)} (routes: ${[...this.routes.keys()].join(', ') || 'none'}; providers: ${[...this.providers.keys()].join(', ')})`,
        );
      }
    }
    return this.checkRoute(parseRoute(route));
  }

  private resolveModel(target: ResolvedTarget): string | undefined {
    // An empty default model is no default model.
    return target.model ?? (this.providers.get(target.provider)?.defaultModel || undefined);
  }

  private label(target: ResolvedTarget): string {
    return formatTarget({ provider: target.provider, model: this.resolveModel(target) });
  }

  private isDisabled(target: ResolvedTarget): boolean {
    return this.disabled.has(target.provider) || this.disabled.has(this.label(target));
  }

  private circuitFor(label: string): CircuitBreaker {
    let breaker = this.circuits.get(label);
    if (!breaker) {
      breaker = new CircuitBreaker(this.settings.circuitBreaker, () => this.clock.now());
      this.circuits.set(label, breaker);
    }
    return breaker;
  }

  // -------------------------------------------------------------------------
  // Internals: execution
  // -------------------------------------------------------------------------

  private async execute(
    input: DecisionInput,
    questions: QuestionSet,
    options: DecideOptions,
    request?: object,
    via: 'decide()' | 'ask()' = 'decide()',
  ): Promise<DecisionResult<QuestionSet, Record<string, Answer | RefusalAnswer>>> {
    // null (from JS) means no options; another non-object is reported below.
    const givenOptions: unknown = options;
    if (!isPlainObjectLike(options)) options = {};
    const started = this.clock.now();
    const requestId = options.requestId ?? `dk_${(++requestCounter).toString(36)}_${Math.floor(this.random() * 1e9).toString(36)}`;
    const call: CallContext = { requestId, ...(options.metadata && { metadata: options.metadata }) };
    const settings = this.settings;
    const attempts: AttemptRecord[] = [];

    const fail = (error: DecisionError): never => {
      error.attempts = [...attempts];
      this.notify(call, 'onFailure', { requestId, error, totalDurationMs: this.clock.now() - started });
      throw error;
    };

    let prepared: Prepared;
    let targets: ResolvedTarget[];
    try {
      if (request !== undefined && (typeof request !== 'object' || request === null)) {
        throw new DecisionError({
          code: 'invalid_request',
          message: `decide() takes a request object: decide({ input, questions }, options), got ${show(request)}; for one question use ask(input, question)`,
        });
      }
      // Call options put on the request by mistake would otherwise be lost.
      checkOptionKeys('decide() request', request, REQUEST_KEYS, { advice: MISPLACED_CALL_OPTIONS });
      if (givenOptions !== undefined && givenOptions !== null && !isPlainObjectLike(givenOptions)) {
        throw configError(`${via} options must be an object, got ${show(givenOptions)}`);
      }
      validateCallOptions(options, via);
      prepared = prepareRequest(input, questions);
      if (via === 'decide()') checkEscalateIds(options.escalate, questions);
      targets = this.resolveRouteOption(options.route);
    } catch (error) {
      return fail(toDecisionError(error));
    }

    const escalate = options.escalate === undefined ? settings.escalate : ownEscalate(options.escalate);
    // ask() returns one answer, never a refusal: a refusal falls back like a failure.
    const allowRefusals = via === 'ask()' ? false : (options.allowRefusals ?? settings.allowRefusals);
    const timeoutMs = options.timeoutMs ?? settings.timeoutMs;

    // Overall deadline, linked with the caller's signal. A non-finite budget means none.
    const deadline = new AbortController();
    const deadlineAt = Number.isFinite(timeoutMs) ? started + timeoutMs : undefined;
    const cancelDeadline =
      deadlineAt !== undefined
        ? this.clock.setTimer(() => deadline.abort(makeTimeoutError(`decide() exceeded its ${timeoutMs} ms budget`)), timeoutMs!)
        : () => {};
    const callSignal = anySignal([options.signal, deadline.signal]);
    // Memoized so every attempt record and the thrown error share one instance.
    let stopped: DecisionError | undefined;
    const interrupted = (): DecisionError | undefined => {
      if (stopped) return stopped;
      if (options.signal?.aborted) {
        stopped = new DecisionError({ code: 'aborted', message: 'The decision request was aborted', cause: options.signal.reason });
      } else if (deadline.signal.aborted) {
        stopped = new DecisionError({ code: 'timeout', message: `decide() exceeded its ${timeoutMs} ms budget${untriedHint()}`, retryable: false });
      }
      return stopped;
    };
    // A deadline spent on the first targets (a hung primary retried at a long
    // attempt timeout) leaves no time for the fallbacks: say which were never reached.
    // Only targets that would have run: not disabled, still configured with a
    // model, and before a failure that ended the route.
    const untriedHint = (): string => {
      const labels = targets
        .filter((t, i) => i >= nextIndex && i < terminalAt && this.providers.has(t.provider) && this.resolveModel(t) && !this.isDisabled(t))
        .map((t) => this.info(t).label);
      if (labels.length === 0) return '';
      return (
        ` before trying ${labels.join(', ')}` +
        ' (a target may use up to attemptTimeoutMs per attempt, retries included; lower attemptTimeoutMs or retry.maxRetries to leave time for fallbacks)'
      );
    };
    // Attempts currently waiting on a provider, so cancelled ones still show up in `attempts`.
    const inflight = new Map<AttemptRecord, number>();

    const hedge = options.hedge === undefined ? settings.hedge : ownHedge(options.hedge);
    const maxParallel = hedge ? (hedge.maxParallel ?? 2) : 1;

    // Targets are launched in route order. Sequentially, the next one starts
    // only after the previous one failed; with hedging, also when the running
    // ones have been quiet for `hedge.afterMs` (up to `maxParallel` at once).
    const running = new Map<number, { abort: AbortController; promise: Promise<Settled> }>();
    let nextIndex = 0;
    let lastLaunchAt = started;
    // Answers too uncertain to return at once, by target index.
    // With the attempt and target duration the answer would have been returned with at once.
    const escalations = new Map<number, { result: UntypedDecisionResult; attempt: number; durationMs: number }>();
    // A failure that must not fall back ends the route at its target: a
    // sequential call would never reach the targets after it.
    let terminal: DecisionError | undefined;
    let terminalAt = Infinity;
    /** The answer a sequential call would fall back to: the last uncertain one before the end of the route. */
    const escalated = (): { index: number; result: UntypedDecisionResult; attempt: number; durationMs: number } | undefined => {
      let best: { index: number; result: UntypedDecisionResult; attempt: number; durationMs: number } | undefined;
      for (const [index, kept] of escalations) {
        if (index < terminalAt && (!best || index > best.index)) best = { index, ...kept };
      }
      return best;
    };

    // What each launched target was when it started (label, model): events and
    // cancellation must name the target that ran, even after updateProvider or
    // removeProvider changed what the route's entry resolves to now.
    const launched = new Map<number, TargetInfo>();
    // Gives a cancelled target's circuit permit back at once (not after decide() returned).
    const releases = new Map<number, () => void>();

    const launch = (): void => {
      if (nextIndex >= targets.length) return;
      const index = nextIndex++;
      const target = targets[index]!;
      launched.set(index, this.info(target));
      const abort = new AbortController();
      const linked = anySignal([callSignal.signal, abort.signal]);
      lastLaunchAt = this.clock.now();
      const promise: Promise<Settled> = this.runTarget({
        target,
        index,
        prepared,
        requestId,
        attempts,
        signal: linked.signal,
        interrupted,
        allowRefusals,
        retry: resolveRetryPolicy(settings.retry, target.retry, options.retry),
        attemptTimeoutMs: options.attemptTimeoutMs ?? target.attemptTimeoutMs ?? settings.attemptTimeoutMs,
        maxConcurrentChunks: settings.maxConcurrentChunks,
        deadlineAt,
        inflight,
        call,
        onPermit: (release) => releases.set(index, release),
      })
        // runTarget is not supposed to throw; if it does (a bug, or a custom
        // provider misbehaving in an unguarded spot) treat it as a target failure.
        .catch((thrown: unknown): TargetOutcome => ({ ok: false, skipped: false, error: toDecisionError(thrown) }))
        .then((outcome) => ({ kind: 'settled' as const, index, outcome }))
        .finally(() => linked.dispose());
      running.set(index, { abort, promise });
    };

    /**
     * Cancels targets still running (a winner was found or the call ends).
     * Their in-flight attempts are recorded now, before the result is returned.
     */
    const cancelRunning = (reason: string | DecisionError, which: (index: number) => boolean = () => true): void => {
      const cancelled = [...running.keys()].filter(which);
      if (cancelled.length === 0) return;
      const error = typeof reason === 'string' ? new DecisionError({ code: 'aborted', message: `cancelled: ${reason}` }) : reason;
      const labels = new Set(cancelled.map((i) => launched.get(i)!.label));
      const now = this.clock.now();
      for (const [record, startedAt] of inflight) {
        if (!labels.has(record.target)) continue;
        attempts.push({ ...record, durationMs: now - startedAt, error });
        inflight.delete(record);
      }
      for (const i of cancelled) {
        releases.get(i)?.();
        running.get(i)!.abort.abort(error);
        running.delete(i);
      }
    };

    const finish = (result: UntypedDecisionResult, index: number, attempt: number, durationMs: number): UntypedDecisionResult => {
      cancelRunning(`${result.target} answered first`);
      const final: UntypedDecisionResult = {
        ...result,
        targetIndex: index,
        requestId,
        escalated: escalated() !== undefined,
        hedged,
        attempts: [...attempts],
        durationMs: this.clock.now() - started,
      };
      this.notify(call, 'onSuccess', {
        requestId,
        target: info(final),
        attempt,
        targetIndex: index,
        durationMs,
        totalDurationMs: final.durationMs,
        usage: final.usage,
        escalated: final.escalated,
        hedged: final.hedged,
      });
      return final;
    };

    const finishEscalated = (): UntypedDecisionResult => {
      // Reported like an answer returned at once: the same attempt and target duration.
      const { index, result, attempt, durationMs } = escalated()!;
      return finish(result, index, attempt, durationMs);
    };

    let hedged = false;

    try {
      launch();
      while (running.size > 0) {
        const mayHedge = hedge !== undefined && !terminal && running.size < maxParallel && nextIndex < targets.length;
        let cancelHedgeTimer = (): void => {};
        const contenders: Array<Promise<Settled>> = [...running.values()].map((r) => r.promise);
        if (mayHedge && this.nextEnabled(targets, nextIndex) !== undefined) {
          const wait = Math.max(0, lastLaunchAt + hedge.afterMs - this.clock.now());
          contenders.push(
            new Promise<Settled>((resolve) => {
              cancelHedgeTimer = this.clock.setTimer(() => resolve({ kind: 'hedge' }), wait);
            }),
          );
        } else if (mayHedge) {
          // Every later target is disabled: one enabled mid-call (it was not
          // reached yet) is hedged to like any other, so wait for that too.
          contenders.push(
            new Promise<Settled>((resolve) => {
              const wake = (): void => resolve({ kind: 'enabled' });
              this.onTargetsChanged.add(wake);
              cancelHedgeTimer = () => this.onTargetsChanged.delete(wake);
            }),
          );
        }
        const settled = await Promise.race(contenders);
        cancelHedgeTimer();

        const stop = interrupted();
        if (stop) {
          // A second opinion that runs out of time keeps the first answer; a caller abort does not.
          cancelRunning(stop);
          if (escalated() && stop.code === 'timeout') return finishEscalated();
          return fail(stop);
        }

        // A later target was enabled: arm the hedge timer for it on the next pass.
        if (settled.kind === 'enabled') continue;

        if (settled.kind === 'hedge') {
          // Targets may have been disabled while the timer ran.
          const to = this.nextEnabled(targets, nextIndex);
          if (!to) continue;
          const from = [...running.keys()].map((i) => launched.get(i)!);
          this.notify(call, 'onHedge', { requestId, from, to: this.info(to) });
          hedged = true;
          // Disabled targets in between are launched too: they are skipped
          // (and recorded) like in a sequential call, and hand over at once.
          launch();
          continue;
        }

        const { index, outcome } = settled;
        running.delete(index);

        if (outcome.ok) {
          const result = { ...outcome.result, attempts, durationMs: this.clock.now() - started };
          const next = this.nextEnabled(targets, nextIndex);
          const others = [...running.keys()].sort((x, y) => x - y);
          // After a terminal error an unsure answer is kept like in a sequential
          // call (which would have escalated, then fallen back to it). An unsure
          // answer already kept from further along the route (a hedge) is a
          // second opinion too: the sequential call would have ended with it.
          const keptLater = [...escalations.keys()].some((k) => k > index && k < terminalAt);
          const hasSecondOpinion = terminal !== undefined || next !== undefined || others.length > 0 || keptLater;
          if (escalate && hasSecondOpinion && shouldEscalate(escalate, result)) {
            for (const a of attempts) if (a.target === result.target && !a.error) a.escalated = true;
            // The second opinion comes from a later target already running (a
            // hedge), or from the next one, started now if a slot is free. An
            // earlier target still running (a slow primary) is waited for too:
            // a sequential call would have returned its answer.
            const later = others.find((i) => i > index);
            const launchNow = !terminal && later === undefined && next !== undefined && running.size < maxParallel;
            const toIndex = later ?? (launchNow ? undefined : others[0]);
            // A running target is named as it was launched (a provider update may have re-resolved it since).
            const to = toIndex !== undefined ? launched.get(toIndex) : launchNow && next ? this.info(next) : undefined;
            this.notify(call, 'onEscalate', { requestId, from: info(result), ...(to && { to }) });
            escalations.set(index, { result, attempt: outcome.attempt, durationMs: outcome.durationMs });
            if (launchNow) launch();
            continue;
          }
          return finish(result, index, outcome.attempt, outcome.durationMs);
        }

        const error = outcome.error;
        if (!outcome.skipped && !this.shouldFallback(error, settings) && index < terminalAt) {
          terminal = error;
          terminalAt = index;
          // Targets after this one are hedges a sequential call would never
          // have started: stop them. Earlier ones may still answer.
          cancelRunning(`${launched.get(index)!.label} failed with ${error.code}, which does not fall back`, (i) => i > index);
        }
        if (terminal) {
          if (running.size > 0) continue;
          if (escalated()) return finishEscalated();
          return fail(terminal);
        }
        if (running.size < maxParallel) {
          const next = this.nextEnabled(targets, nextIndex);
          if (next && !outcome.skipped) {
            this.notify(call, 'onFallback', { requestId, from: launched.get(index)!, to: this.info(next), error });
          }
          launch();
        }
      }
      if (escalated()) return finishEscalated();
      return fail(terminal ?? new AllTargetsFailedError([...attempts]));
    } finally {
      cancelRunning('the call ended');
      cancelDeadline();
      callSignal.dispose();
    }
  }

  /** Emits a hook event, adding the call's metadata. */
  private notify<K extends keyof DecisionHooks>(call: CallContext, name: K, event: Parameters<NonNullable<DecisionHooks[K]>>[0]): void {
    if (call.metadata) (event as CallContext).metadata = call.metadata;
    emit(this.hooks, name, event, this.onHookError);
  }

  private nextEnabled(targets: ResolvedTarget[], from: number): ResolvedTarget | undefined {
    return targets.slice(from).find((t) => !this.isDisabled(t));
  }

  private info(target: ResolvedTarget): TargetInfo {
    const model = this.resolveModel(target) ?? '';
    return { label: this.label(target), provider: target.provider, model };
  }

  private shouldFallback(error: DecisionError, settings: DecisionClientSettings): boolean {
    if (error.code === 'aborted') return false;
    const policy = settings.fallbackOn;
    if (typeof policy !== 'function') return policy.includes(error.code);
    return predicateHolds(() => policy(error));
  }

  private async runTarget(run: TargetRun): Promise<TargetOutcome> {
    const { target, index, requestId, attempts } = run;
    const provider = this.providers.get(target.provider);
    const model = this.resolveModel(target);
    const label = this.label(target);
    const targetInfo: TargetInfo = { label, provider: target.provider, model: model ?? '' };

    const skip = (code: DecisionErrorCode, message: string): TargetOutcome => {
      const error = new DecisionError({ code, message, provider: target.provider, ...(model !== undefined && { model }), retryable: false });
      attempts.push({ target: label, provider: target.provider, model: model ?? '', attempt: 0, durationMs: 0, error, skipped: true });
      this.notify(run.call, 'onTargetSkipped', { requestId, target: targetInfo, targetIndex: index, reason: error });
      return { ok: false, skipped: true, error };
    };

    if (this.isDisabled(target)) return skip('disabled', `target ${label} is disabled`);
    if (!provider) return skip('configuration', `provider "${target.provider}" is not configured`);
    if (!model) return skip('configuration', `no model given for ${target.provider} and it has no default model`);

    let limits;
    let problem: string | undefined;
    let chunks: PreparedRequest[];
    try {
      limits = provider.limits(model);
      problem = checkLimits(run.prepared, limits);
      chunks = chunkQuestions(run.prepared, Math.max(1, limits.maxQuestions));
    } catch (error) {
      return skip('configuration', `limits() failed or returned invalid limits: ${error instanceof Error ? error.message : String(error)}`);
    }
    if (problem) return skip('unsupported', `${label} cannot serve this request: ${problem}`);

    const breaker = this.circuitFor(label);
    const permit = breaker.tryAcquire();
    if (!permit) {
      const snap = breaker.snapshot();
      // Relative, since the clock may be virtual or monotonic; the absolute retryAt is in status().
      const wait = snap.retryAt !== undefined ? ` for another ${Math.max(0, Math.round(snap.retryAt - this.clock.now()))} ms` : ' (its probe is running)';
      return skip('circuit_open', `circuit for ${label} is open${wait}`);
    }
    run.onPermit?.(() => breaker.release(permit));

    const targetAbort = new AbortController();
    const linked = anySignal([run.signal, targetAbort.signal]);
    const started = this.clock.now();
    const firstRecord = attempts.length;
    let roundTripsDone = false;
    try {
      const responses = await mapLimit(chunks, run.maxConcurrentChunks, async (chunk, chunkIndex) => {
        try {
          return await this.runChunk(run, provider, model, targetInfo, chunk, chunks.length > 1 ? { index: chunkIndex, count: chunks.length } : undefined, linked.signal);
        } catch (error) {
          targetAbort.abort(error);
          throw error;
        }
      });
      roundTripsDone = true;
      const merged = mergeResponses(responses, chunks);
      const warnings = [...merged.warnings];
      const { answers, refusals } = finalizeAnswers(run.prepared.plan, merged.answers, {
        provider: target.provider,
        model: merged.model ?? model,
        allowRefusals: run.allowRefusals,
        warnings,
      });
      breaker.recordSuccess(permit);
      // The most attempts any chunk needed (chunks retry independently).
      const attempt = Math.max(1, ...attempts.slice(firstRecord).filter((a) => a.target === label).map((a) => a.attempt));
      return {
        ok: true,
        attempt,
        durationMs: this.clock.now() - started,
        result: {
          answers,
          refusals,
          provider: target.provider,
          model: merged.model ?? model,
          target: label,
          targetIndex: index,
          requestId,
          escalated: false,
          hedged: false,
          usage: merged.usage,
          attempts,
          durationMs: 0,
          requestIds: merged.requestIds,
          warnings,
          raw: merged.raw,
        },
      };
    } catch (thrown) {
      const error = run.interrupted() ?? toDecisionError(thrown, { provider: target.provider, model });
      if (error.code === 'aborted' || (error.code === 'timeout' && run.interrupted())) breaker.release(permit);
      else breaker.recordFailure(error, permit);
      if (!attempts.some((a) => a.error === error)) {
        const own = attempts.slice(firstRecord).reverse().find((a) => a.target === label && !a.error);
        if (roundTripsDone && own) {
          // Raised after every round-trip succeeded (finalization: a refusal, an
          // answer of the wrong type): it belongs to the last attempt, and is
          // reported like any failed attempt. Never retried, so no retryInMs.
          own.error = error;
          this.notify(run.call, 'onAttemptFailed', {
            requestId,
            target: targetInfo,
            attempt: own.attempt,
            targetIndex: index,
            error,
            durationMs: own.durationMs,
          });
        } else if (!(error.code === 'aborted' || error === run.interrupted())) {
          // Not tied to an attempt. Cancellations while no attempt was in
          // flight (e.g. during a backoff) need no record of their own.
          attempts.push({ target: label, provider: target.provider, model, attempt: 0, durationMs: this.clock.now() - started, error });
        }
      }
      return { ok: false, skipped: false, error };
    } finally {
      linked.dispose();
    }
  }

  private async runChunk(
    run: TargetRun,
    provider: DecisionProvider,
    model: string,
    target: TargetInfo,
    chunk: PreparedRequest,
    chunkOf: { index: number; count: number } | undefined,
    signal: AbortSignal,
  ): Promise<ProviderResponse> {
    for (let attempt = 1; ; attempt++) {
      const stop = run.interrupted();
      if (stop) throw stop;
      if (signal.aborted) throw signal.reason;
      this.notify(run.call, 'onAttempt', { requestId: run.requestId, target, attempt, targetIndex: run.index });

      const attemptAbort = new AbortController();
      // No timer for an unlimited attempt (Infinity): a custom clock need not handle it.
      const cancelTimer = Number.isFinite(run.attemptTimeoutMs)
        ? this.clock.setTimer(() => attemptAbort.abort(makeTimeoutError(`attempt timed out after ${run.attemptTimeoutMs} ms`)), run.attemptTimeoutMs)
        : () => {};
      const attemptSignal = anySignal([signal, attemptAbort.signal]);
      const started = this.clock.now();
      const record: AttemptRecord = {
        target: target.label,
        provider: target.provider,
        model,
        attempt,
        durationMs: 0,
        ...(chunkOf !== undefined && { chunk: chunkOf.index }),
      };
      run.inflight.set(record, started);
      // Records the attempt unless the router already did so while cancelling it.
      const settle = (error?: DecisionError): void => {
        if (!run.inflight.delete(record)) return;
        run.attempts.push({ ...record, durationMs: this.clock.now() - started, ...(error && { error }) });
      };
      let error: DecisionError;
      try {
        // Raced against the signal: a provider that ignores it cannot stall the router.
        const response = await raceSignal(
          provider.decide(chunk, {
            model,
            signal: attemptSignal.signal,
            fetch: this.fetchImpl,
            attempt,
            ...(chunkOf !== undefined && { chunk: chunkOf }),
            now: () => this.clock.now(),
            sleep: (ms, signal) => this.clock.sleep(ms, signal),
          }),
          attemptSignal.signal,
        );
        checkComplete(response, chunk, target);
        settle();
        return response;
      } catch (thrown) {
        const interrupted = run.interrupted();
        if (interrupted) {
          settle(interrupted);
          throw interrupted;
        }
        if (signal.aborted && !attemptAbort.signal.aborted) {
          // Cancelled from outside: a sibling chunk failed or another target won.
          const reason = signal.reason;
          settle(
            reason instanceof DecisionError && reason.code === 'aborted'
              ? reason
              : new DecisionError({ code: 'aborted', message: 'cancelled: another chunk failed', provider: target.provider, model }),
          );
          throw reason ?? thrown;
        }
        error = attemptAbort.signal.aborted
          ? new DecisionError({
              code: 'timeout',
              message: `${target.label}: attempt timed out after ${run.attemptTimeoutMs} ms`,
              provider: target.provider,
              model,
            })
          : isAbortError(thrown)
            ? // Not our signal: e.g. a custom fetch with its own AbortSignal.timeout().
              new DecisionError({
                code: 'timeout',
                message: `${target.label}: the request was aborted by the transport`,
                provider: target.provider,
                model,
                cause: thrown,
              })
            : toDecisionError(thrown, { provider: target.provider, model });
      } finally {
        cancelTimer();
        attemptSignal.dispose();
      }

      const durationMs = this.clock.now() - started;
      settle(error);
      let delay = retryDelay(run.retry, error, attempt - 1, this.random);
      // Sleeping past the overall deadline would forfeit the fallbacks.
      if (delay !== undefined && run.deadlineAt !== undefined && this.clock.now() + delay >= run.deadlineAt) delay = undefined;
      this.notify(run.call, 'onAttemptFailed', {
        requestId: run.requestId,
        target,
        attempt,
        targetIndex: run.index,
        error,
        durationMs,
        ...(delay !== undefined && { retryInMs: delay }),
      });
      if (delay === undefined) throw error;
      try {
        await this.clock.sleep(delay, signal);
      } catch (sleepError) {
        throw run.interrupted() ?? sleepError;
      }
    }
  }
}

/**
 * Creates a client; prefer it to `new DecisionClient(config)`. Its first
 * overload keeps `allowRefusals: undefined` (or `false`, or absent) typed as
 * no refusals, where the constructor's inference widens an explicit
 * `allowRefusals: undefined` to `boolean` (write `new DecisionClient<false>(…)`).
 */
export function createDecisionClient(config: DecisionClientConfig<false>): DecisionClient<false>;
export function createDecisionClient<Refusals extends boolean>(config: DecisionClientConfig<Refusals>): DecisionClient<Refusals>;
export function createDecisionClient<Refusals extends boolean>(config: DecisionClientConfig<Refusals>): DecisionClient<Refusals> {
  return new DecisionClient<Refusals>(config);
}

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

interface TargetRun {
  target: ResolvedTarget;
  index: number;
  prepared: Prepared;
  requestId: string;
  attempts: AttemptRecord[];
  signal: AbortSignal;
  interrupted: () => DecisionError | undefined;
  allowRefusals: boolean;
  retry: RetryPolicy;
  attemptTimeoutMs: number;
  maxConcurrentChunks: number;
  /** Clock time of the overall deadline, if any. */
  deadlineAt: number | undefined;
  /** Receives a way to give the target's circuit permit back at once when the engine cancels it. */
  onPermit?: (release: () => void) => void;
  inflight: Map<AttemptRecord, number>;
  call: CallContext;
}

/**
 * Settings that `configure()` can change. `allowRefusals` is fixed at
 * construction because it determines the answer types.
 */
export type ConfigPatch = {
  [K in keyof Omit<
    DecisionClientConfig,
    'providers' | 'route' | 'routes' | 'defaultRoute' | 'hooks' | 'onHookError' | 'fetch' | 'clock' | 'random' | 'allowRefusals'
  >]?:
    | DecisionClientConfig[K]
    | undefined;
};

type Settled = { kind: 'hedge' } | { kind: 'enabled' } | { kind: 'settled'; index: number; outcome: TargetOutcome };

type TargetOutcome =
  | {
      ok: true;
      attempt: number;
      durationMs: number;
      result: DecisionResult<QuestionSet, Record<string, Answer | RefusalAnswer>>;
    }
  | { ok: false; skipped: boolean; error: DecisionError };

function info(result: { provider: string; model: string; target: string }): TargetInfo {
  return { label: result.target, provider: result.provider, model: result.model };
}

/**
 * A per-call `escalate.questions` is written for this request, so an id it
 * does not ask is a typo that would silently switch escalation off for that
 * question. (A client-wide list may name ids that only some requests ask.)
 */
function checkEscalateIds(policy: DecideOptions['escalate'], questions: QuestionSet): void {
  if (!policy || typeof policy !== 'object' || !policy.questions) return;
  const asked = Object.keys(questions);
  const unknown = policy.questions.filter((id) => !Object.hasOwn(questions, id));
  if (unknown.length === 0) return;
  const hints = unknown.map((id) => suggest(id, asked)).filter((h) => h !== undefined);
  throw configError(
    `escalate.questions lists ${unknown.map((id) => JSON.stringify(id)).join(', ')}, which this request does not ask` +
      `${hints.length ? ` (did you mean ${hints.map((h) => JSON.stringify(h)).join(', ')}?)` : ''}; asked: ${asked.join(', ')}`,
  );
}

/**
 * Runs a user predicate (`fallbackOn`, `escalate`): one that throws counts as
 * false. A promise (an async function from JavaScript; the types forbid it)
 * is not awaited: it counts as false, and its rejection is handled so it can
 * never become an unhandled rejection.
 */
function predicateHolds(run: () => unknown): boolean {
  let value: unknown;
  try {
    value = run();
  } catch {
    return false;
  }
  if (value !== null && typeof value === 'object' && typeof (value as PromiseLike<unknown>).then === 'function') {
    Promise.resolve(value).then(undefined, () => {});
    return false;
  }
  return Boolean(value);
}

function shouldEscalate(policy: EscalationPolicy, result: UntypedDecisionResult): boolean {
  if (typeof policy === 'function') return predicateHolds(() => policy(result));
  try {
    // Ids the request did not ask are ignored (e.g. `ask()`, or a narrower request).
    const ids = (policy.questions ?? Object.keys(result.answers)).filter((id) => Object.hasOwn(result.answers, id));
    return ids.some((id) => {
      const answer = result.answers[id]!;
      if (answer.type === 'refusal') return true;
      if (answer.type === 'multi') {
        return Object.values(answer.probabilities).some((p) => Math.max(p, 1 - p) < policy.minConfidence);
      }
      return answer.confidence < policy.minConfidence;
    });
  } catch {
    return false;
  }
}

function checkComplete(response: ProviderResponse, chunk: PreparedRequest, target: TargetInfo): void {
  if (!response || typeof response !== 'object' || typeof response.answers !== 'object' || response.answers === null) {
    throw new DecisionError({
      code: 'invalid_response',
      message: `${target.label}: provider returned no answers object`,
      provider: target.provider,
      model: target.model,
      retryable: true,
    });
  }
  const missing = chunk.questions.filter(([id]) => !Object.hasOwn(response.answers, id)).map(([id]) => id);
  if (missing.length) {
    throw new DecisionError({
      code: 'invalid_response',
      message: `${target.label}: response is missing answers for ${missing.map((m) => JSON.stringify(m)).join(', ')}`,
      provider: target.provider,
      model: target.model,
      retryable: true,
      body: response.raw,
    });
  }
}

/**
 * Merges chunk responses. Each chunk contributes only the answers it asked
 * for (a custom provider answering more must not override another chunk). A
 * usage count is summed only when every chunk reported it (a chunk's total may
 * be its input plus output): a partial sum would understate it.
 */
function mergeResponses(
  responses: ProviderResponse[],
  chunks: readonly PreparedRequest[],
): {
  answers: Record<string, ProviderAnswer>;
  model: string | undefined;
  usage: Usage;
  requestIds: string[];
  warnings: string[];
  raw: unknown[];
} {
  const answers: Record<string, ProviderAnswer> = {};
  const sums: Record<keyof Usage, number | undefined> = { inputTokens: 0, outputTokens: 0, totalTokens: 0 };
  const add = (key: keyof Usage, value: number | undefined) => {
    const sum = sums[key];
    sums[key] = sum === undefined || value === undefined ? undefined : sum + value;
  };
  const models: string[] = [];
  const requestIds: string[] = [];
  const warnings: string[] = [];
  responses.forEach((r, i) => {
    for (const [id] of chunks[i]!.questions) if (Object.hasOwn(r.answers, id)) answers[id] = r.answers[id]!;
    if (r.model !== undefined && !models.includes(r.model)) models.push(r.model);
    const u = r.usage;
    add('inputTokens', u?.inputTokens);
    add('outputTokens', u?.outputTokens);
    add('totalTokens', u?.totalTokens ?? (u?.inputTokens !== undefined && u.outputTokens !== undefined ? u.inputTokens + u.outputTokens : undefined));
    if (r.requestId) requestIds.push(r.requestId);
    if (r.warnings) warnings.push(...r.warnings);
  });
  if (models.length > 1) warnings.push(`chunks were answered by different models: ${models.join(', ')}`);
  const usage: Usage = {};
  for (const key of ['inputTokens', 'outputTokens', 'totalTokens'] as const) {
    const sum = sums[key];
    if (sum !== undefined && responses.length > 0) usage[key] = sum;
  }
  return { answers, model: models[0], usage, requestIds, warnings, raw: responses.map((r) => r.raw) };
}

/** Runs `fn` over items with bounded concurrency; rejects on the first failure. */
async function mapLimit<T, R>(items: readonly T[], limit: number, fn: (item: T, index: number) => Promise<R>): Promise<R[]> {
  if (items.length === 1) return [await fn(items[0]!, 0)];
  const results = new Array<R>(items.length);
  let next = 0;
  let failed = false;
  const worker = async (): Promise<void> => {
    while (!failed && next < items.length) {
      const i = next++;
      try {
        results[i] = await fn(items[i]!, i);
      } catch (error) {
        failed = true;
        throw error;
      }
    }
  };
  const workers = Array.from({ length: Math.min(Math.max(1, limit), items.length) }, worker);
  const settled = await Promise.allSettled(workers);
  const rejection = settled.find((s): s is PromiseRejectedResult => s.status === 'rejected');
  if (rejection) throw firstMeaningful(settled, rejection.reason);
  return results;
}

/** Prefers the root-cause error over sibling aborts it triggered. */
function firstMeaningful(settled: PromiseSettledResult<void>[], fallback: unknown): unknown {
  for (const s of settled) {
    if (s.status === 'rejected' && s.reason instanceof DecisionError) return s.reason;
  }
  return fallback;
}

/** Settles with `promise`, or rejects with the signal's reason as soon as it aborts. */
function raceSignal<T>(promise: Promise<T>, signal: AbortSignal): Promise<T> {
  if (signal.aborted) {
    promise.catch(() => {});
    return Promise.reject(abortReason(signal));
  }
  return new Promise<T>((resolve, reject) => {
    const onAbort = (): void => {
      promise.catch(() => {}); // the provider may still reject later; nobody is listening
      reject(abortReason(signal));
    };
    signal.addEventListener('abort', onAbort, { once: true });
    promise.then(
      (value) => {
        signal.removeEventListener('abort', onAbort);
        resolve(value);
      },
      (error: unknown) => {
        signal.removeEventListener('abort', onAbort);
        reject(error);
      },
    );
  });
}

/** Combines abort signals; `dispose` detaches listeners. */
function anySignal(signals: ReadonlyArray<AbortSignal | undefined>): { signal: AbortSignal; dispose: () => void } {
  const controller = new AbortController();
  const live = signals.filter((s): s is AbortSignal => s !== undefined);
  const already = live.find((s) => s.aborted);
  if (already) {
    controller.abort(already.reason);
    return { signal: controller.signal, dispose: () => {} };
  }
  const listeners: Array<() => void> = [];
  for (const s of live) {
    const onAbort = (): void => controller.abort(s.reason);
    s.addEventListener('abort', onAbort, { once: true });
    listeners.push(() => s.removeEventListener('abort', onAbort));
  }
  return { signal: controller.signal, dispose: () => listeners.forEach((off) => off()) };
}


function stripUndefined<T extends object>(value: OptionalFields<T> | undefined): Partial<T> {
  if (!value) return {};
  return Object.fromEntries(Object.entries(value).filter(([, v]) => v !== undefined)) as Partial<T>;
}

/** Positive number (Infinity allowed: no limit). */
function positive(name: string, v: number | undefined, allowUndefined = false): void {
  if (v === undefined && allowUndefined) return;
  if (typeof v !== 'number' || !(v > 0)) throw configError(`${name} must be a positive number (Infinity for no limit), got ${show(v)}`);
}

function validateCallOptions(o: DecideOptions, via: 'decide()' | 'ask()' = 'decide()'): void {
  const where = `${via} options`;
  const known = via === 'ask()' ? ASK_KEYS : CALL_KEYS;
  checkShapes(where, o, known);
  checkOptionKeys(where, o, known, {
    advice: { allowRefusals: 'ask() never returns a refusal; use decide() to receive refusals' },
  });
  checkPolicyKeys(where, o);
  if (o.signal !== undefined && !isAbortSignal(o.signal)) {
    throw configError(`${where}.signal must be an AbortSignal (e.g. controller.signal), got ${show(o.signal)}`);
  }
  // Both are copied onto every hook event; a wrong kind would surface far from here.
  if (o.requestId !== undefined && (typeof o.requestId !== 'string' || o.requestId === '')) {
    throw configError(`${where}.requestId must be a non-empty string, got ${show(o.requestId)}`);
  }
  if (o.metadata !== undefined && !isPlainObject(o.metadata)) {
    throw configError(`${where}.metadata must be an object such as { tenant: 'acme' }, got ${show(o.metadata)}`);
  }
  positive('timeoutMs', o.timeoutMs, true);
  positive('attemptTimeoutMs', o.attemptTimeoutMs, true);
  if (o.retry) validateRetry(resolveRetryPolicy(o.retry));
  if (o.hedge) validateHedge(o.hedge);
  if (typeof o.escalate === 'object') validateEscalate(o.escalate);
}

function validateRetry(r: RetryPolicy): void {
  if (!Number.isInteger(r.maxRetries) || r.maxRetries < 0) throw configError(`retry.maxRetries must be a non-negative integer, got ${show(r.maxRetries)}`);
  for (const key of ['initialDelayMs', 'maxDelayMs', 'maxRetryAfterMs'] as const) {
    if (typeof r[key] !== 'number' || Number.isNaN(r[key]) || r[key] < 0) throw configError(`retry.${key} must be a non-negative number, got ${show(r[key])}`);
  }
  if (!(r.multiplier >= 1)) throw configError(`retry.multiplier must be a number >= 1, got ${show(r.multiplier)}`);
  if (!['full', 'equal', 'none'].includes(r.jitter)) throw configError(`retry.jitter must be 'full', 'equal' or 'none', got ${show(r.jitter)}`);
}

function validateHedge(h: HedgePolicy): void {
  if (!(typeof h.afterMs === 'number' && h.afterMs >= 0 && Number.isFinite(h.afterMs))) {
    throw configError(`hedge.afterMs must be a non-negative finite number, got ${show(h.afterMs)}`);
  }
  if (h.maxParallel !== undefined && !(Number.isInteger(h.maxParallel) && h.maxParallel >= 1)) {
    throw configError(`hedge.maxParallel must be a positive integer, got ${show(h.maxParallel)}`);
  }
}

function validateEscalate(e: { minConfidence: number }): void {
  if (typeof e.minConfidence !== 'number' || !(e.minConfidence >= 0 && e.minConfidence <= 1)) {
    throw configError(`escalate.minConfidence must be a number within [0, 1], got ${show(e.minConfidence)}`);
  }
}

function validateSettings(s: DecisionClientSettings): void {
  positive('timeoutMs', s.timeoutMs);
  positive('attemptTimeoutMs', s.attemptTimeoutMs);
  positive('maxConcurrentChunks', s.maxConcurrentChunks);
  validateRetry(s.retry);
  const cb = s.circuitBreaker;
  if (typeof cb.enabled !== 'boolean') throw configError(`circuitBreaker.enabled must be true or false, got ${show(cb.enabled)}`);
  if (typeof cb.failureThreshold !== 'number' || !(cb.failureThreshold >= 1)) throw configError(`circuitBreaker.failureThreshold must be a number >= 1, got ${show(cb.failureThreshold)}`);
  if (typeof cb.cooldownMs !== 'number' || !(cb.cooldownMs >= 0)) throw configError(`circuitBreaker.cooldownMs must be a non-negative number, got ${show(cb.cooldownMs)}`);
  if (s.hedge !== undefined) validateHedge(s.hedge);
  if (typeof s.escalate === 'object') validateEscalate(s.escalate);
}

// Option keys accepted at runtime (see checkOptionKeys); keysOf keeps them in step with the types.
const CONFIG_KEYS = keysOf<DecisionClientConfig<boolean>>()([
  'providers',
  'route',
  'routes',
  'defaultRoute',
  'retry',
  'circuitBreaker',
  'timeoutMs',
  'attemptTimeoutMs',
  'fallbackOn',
  'escalate',
  'hedge',
  'allowRefusals',
  'maxConcurrentChunks',
  'hooks',
  'onHookError',
  'fetch',
  'clock',
  'random',
]);
const PATCH_KEYS = keysOf<ConfigPatch>()([
  'retry',
  'circuitBreaker',
  'timeoutMs',
  'attemptTimeoutMs',
  'fallbackOn',
  'escalate',
  'hedge',
  'maxConcurrentChunks',
]);
const CALL_KEYS = keysOf<DecideOptions>()([
  'route',
  'signal',
  'timeoutMs',
  'attemptTimeoutMs',
  'retry',
  'escalate',
  'hedge',
  'allowRefusals',
  'requestId',
  'metadata',
]);
const REQUEST_KEYS = keysOf<DecisionRequest<QuestionSet>>()(['input', 'questions']);
const ASK_KEYS = CALL_KEYS.filter((key) => key !== 'allowRefusals');
const MISPLACED_CALL_OPTIONS = Object.fromEntries(CALL_KEYS.map((key) => [key, 'call options go in the second argument: decide(request, { ... })']));
const RETRY_KEYS = keysOf<RetryPolicy>()(['maxRetries', 'initialDelayMs', 'maxDelayMs', 'multiplier', 'jitter', 'maxRetryAfterMs']);
const CIRCUIT_KEYS = keysOf<CircuitBreakerPolicy>()(['enabled', 'failureThreshold', 'cooldownMs']);
const HEDGE_KEYS = keysOf<HedgePolicy>()(['afterMs', 'maxParallel']);
const ESCALATE_KEYS = keysOf<Exclude<EscalationPolicy, (result: UntypedDecisionResult) => boolean>>()(['minConfidence', 'questions']);
const HOOK_KEYS = keysOf<DecisionHooks>()([
  'onAttempt',
  'onAttemptFailed',
  'onTargetSkipped',
  'onFallback',
  'onEscalate',
  'onHedge',
  'onSuccess',
  'onFailure',
]);

/** Checks the keys of the policy objects inside a config, patch or call options. */
function checkPolicyKeys(where: string, o: { retry?: unknown; circuitBreaker?: unknown; hedge?: unknown; escalate?: unknown }): void {
  checkOptionKeys(`${where}.retry`, o.retry, RETRY_KEYS);
  if ('circuitBreaker' in o) checkOptionKeys(`${where}.circuitBreaker`, o.circuitBreaker, CIRCUIT_KEYS);
  checkOptionKeys(`${where}.hedge`, o.hedge, HEDGE_KEYS);
  checkOptionKeys(`${where}.escalate`, o.escalate, ESCALATE_KEYS);
}


const isPlainObject = (v: unknown): v is object => isPlainObjectLike(v) && !Array.isArray(v);

function isAbortSignal(v: unknown): v is AbortSignal {
  return isPlainObjectLike(v) && typeof (v as AbortSignal).aborted === 'boolean' && typeof (v as AbortSignal).addEventListener === 'function';
}
function isPlainObjectLike(v: unknown): v is object {
  return typeof v === 'object' && v !== null;
}

// Policies are copied (and frozen) when stored: a caller mutating the object
// it passed must not change validated settings, or a call already running.
function ownHedge(h: HedgePolicy | false | undefined): HedgePolicy | undefined {
  return h ? Object.freeze({ ...h }) : undefined;
}

function ownEscalate(e: EscalationPolicy | false | undefined): EscalationPolicy | undefined {
  if (!e) return undefined;
  if (typeof e === 'function') return e;
  return Object.freeze({ ...e, ...(e.questions && { questions: Object.freeze([...e.questions]) }) });
}

function ownFallbackOn(f: FallbackPolicy): FallbackPolicy {
  return typeof f === 'function' ? f : Object.freeze([...f]);
}

/**
 * Checks the shape of policy fields before they are merged: values of the
 * wrong kind (`retry: false`, `escalate: true`, `fallbackOn: 'timeout'`,
 * `allowRefusals: 'false'` from an env var) would otherwise be dropped or
 * misread silently.
 */
function checkShapes(
  where: string,
  o: { retry?: unknown; circuitBreaker?: unknown; escalate?: unknown; hedge?: unknown; fallbackOn?: unknown; allowRefusals?: unknown },
  known?: readonly string[],
): void {
  // null is not "none" here: `undefined` means the default, `Infinity` / `false` / `[]` mean none.
  // An unknown key set to null is left to checkOptionKeys, whose message carries the typo hint.
  for (const [key, value] of Object.entries(o)) {
    if (value === null && (known === undefined || known.includes(key))) {
      throw configError(`${where}.${key} is null: leave it out (or undefined) for the default; Infinity, false or [] switch things off`);
    }
  }
  if (o.retry !== undefined && !isPlainObject(o.retry)) {
    throw configError(`${where}.retry must be an object such as { maxRetries: 0 }, got ${show(o.retry)}`);
  }
  if (o.circuitBreaker !== undefined && !isPlainObject(o.circuitBreaker)) {
    throw configError(`${where}.circuitBreaker must be an object (to turn it off: { enabled: false }), got ${show(o.circuitBreaker)}`);
  }
  if (o.escalate !== undefined && o.escalate !== false && typeof o.escalate !== 'function' && !isPlainObject(o.escalate)) {
    throw configError(`${where}.escalate must be { minConfidence }, a function or false, got ${show(o.escalate)}`);
  }
  // Before the policy is copied: a string would be spread into letters, and
  // the ids would then never match, so escalation would be silently off.
  const ids = isPlainObject(o.escalate) ? (o.escalate as { questions?: unknown }).questions : undefined;
  if (ids !== undefined && (!Array.isArray(ids) || !ids.every((id) => typeof id === 'string'))) {
    throw configError(`${where}.escalate.questions must be a list of question ids, e.g. ['damaged'], got ${show(ids)}`);
  }
  for (const key of ['escalate', 'fallbackOn'] as const) {
    if (isAsyncFunction(o[key])) {
      throw configError(
        `${where}.${key} must be a synchronous function: the client does not await it, so a promise would never count as true`,
      );
    }
  }
  if (o.hedge !== undefined && o.hedge !== false && !isPlainObject(o.hedge)) {
    throw configError(`${where}.hedge must be { afterMs } or false, got ${show(o.hedge)}`);
  }
  if (o.allowRefusals !== undefined && typeof o.allowRefusals !== 'boolean') {
    throw configError(`${where}.allowRefusals must be true or false, got ${show(o.allowRefusals)}`);
  }
  const f = o.fallbackOn;
  if (f !== undefined && typeof f !== 'function') {
    if (!Array.isArray(f)) throw configError(`${where}.fallbackOn must be a list of error codes (e.g. ['timeout', 'server']) or a function, got ${show(f)}`);
    for (const code of f) {
      if (typeof code === 'string' && ERROR_CODES.includes(code)) continue;
      const hint = typeof code === 'string' ? suggest(code, ERROR_CODES) : undefined;
      throw configError(
        `${where}.fallbackOn: unknown error code ${show(code)}${hint ? ` (did you mean "${hint}"?)` : ''}; codes: ${ERROR_CODES.join(', ')}`,
      );
    }
  }
}

/**
 * A number would be stored under a key that useRoute('5') never finds, and a
 * name with surrounding spaces under one that decide({ route }) (which trims)
 * never finds.
 */
function checkRouteName(name: unknown): void {
  if (typeof name !== 'string' || name.trim() === '' || name.trim() !== name) {
    throw configError(`invalid route name ${show(name)} (must be a non-empty string without surrounding spaces)`);
  }
}

function isAsyncFunction(value: unknown): boolean {
  if (typeof value !== 'function') return false;
  const kind = (value as { constructor?: { name?: unknown } }).constructor?.name;
  return kind === 'AsyncFunction' || kind === 'AsyncGeneratorFunction';
}

/** The fields of an object that are not undefined (undefined means "keep the current value"). */
function definedFields<T extends object>(o: T): Partial<T> {
  return Object.fromEntries(Object.entries(o).filter(([, v]) => v !== undefined)) as Partial<T>;
}
