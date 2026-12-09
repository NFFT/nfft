# decisionkit design notes

For maintainers. The README covers usage; this explains why the code is
shaped the way it is.

## Layers

```
DecisionClient (src/client.ts)          routing: route → targets, retries, circuits,
  │                                      fallback, hedging, escalation, deadlines
  ├─ prepareRequest (src/questions.ts)  validate + normalize questions/input,
  │                                      expand multi → booleans, chunk by limits
  ├─ DecisionProvider (src/providers/)  one adapter per wire protocol:
  │     openai.ts / gemini.ts / systemone.ts (+ presets for Jev, gateways, local servers)
  │     encode PreparedRequest → wire, decode wire → ProviderAnswer, map errors
  └─ finalizeAnswers (src/finalize.ts)  provider-neutral answer semantics
```

Adapters know nothing about routing; the router knows nothing about wire
formats. The contract between them is `src/providers/types.ts`:
`PreparedRequest` in, `ProviderResponse` (raw probabilities per question id)
out, `DecisionError` with a stable `code` on failure. Custom providers
implement the same interface.

## Answer semantics (one definition, applied after every adapter)

- **Probabilities are the source of truth.** Adapters return distributions;
  `finalize.ts` computes `value`/`choice`/`level` (argmax), `confidence`
  (probability of the most likely outcome) and the expected `score`. The
  provider's own "confidence" statistic differs per vendor, so it is kept as
  `providerConfidence` and never used for decisions.
- **No invented certainty.** An answer without a distribution is an
  `invalid_response`, never a point mass. Escalation thresholds rely on this.
- **Complete distributions.** Every requested option/level is present (missing
  ones are 0); unknown options are dropped with a warning, unless one of them
  outranks every requested option: then the answer is about something else
  and is rejected (`invalid_response`) instead of promoting a runner-up.
- **Multi-select** is expanded into one boolean per option (`id[i]`) because no
  wire protocol has it natively; the router keeps those booleans in one chunk
  whenever they fit (a multi question larger than the limit is split itself).
- **Booleans with rubrics** go to OpenAI as a typed true/false choice so the
  descriptions are not lost (OpenAI predicates have no criteria).

## Router: one race engine

`execute()` launches route targets in order and waits on whichever settles
first. Sequential fallback is `maxParallel = 1`; hedging raises it and adds a
timer. Rules that keep the two modes consistent:

- A target failure that may fall back launches the next target. One that may
  not (`fallbackOn`) ends the route at that target: nothing more is launched,
  hedges after it are cancelled and their answers ignored, earlier targets
  still running may answer. Hedging thus never loses an answer the sequential
  call would return; it can return one the sequential call would not have
  reached, when a hedge answers before an earlier target fails terminally.
- An unsure answer (escalation) never beats a target before it that is still
  running, nor an unsure answer already kept from further along the route:
  without a confident answer the call ends with the furthest one, as
  sequentially.
- The first acceptable answer wins; the rest are cancelled and their
  in-flight attempts recorded as `aborted` (cancellation never counts against
  a circuit; probe permits are released).
- Escalation keeps the uncertain answer as a fallback result and asks a later
  target (a running hedge if there is one). Later failures, or the deadline,
  return the kept answer; a caller abort does not.
- Every attempt is raced against its timeout, so a provider that ignores
  `AbortSignal` cannot stall a call. A retry backoff that would end after the
  deadline is skipped so the fallback gets the remaining time.
- `attempts` is the audit trail: every provider round-trip exactly once, with
  its attempt number and chunk; skips have `attempt: 0, skipped: true`. A
  target's label and model are fixed when it is launched, so events and
  cancelled attempts and `onEscalate.to` name the target that ran even if `updateProvider` or
  `removeProvider` changes the route entry meanwhile.
- The hedge timer runs while an enabled later target exists. While every
  later target is disabled the call waits instead (no timer, so
  `afterMs: 0` cannot spin) and is woken by `enable()`, `addProvider()` and
  `updateProvider()`, the changes that can make a route entry usable again;
  a target usable again mid-call is hedged to at the usual time, counted from
  the last launch. A wake that changed nothing just re-checks.

## Circuit breakers

Per target, shared by all calls (src/core/circuit.ts). Closed → open after
`failureThreshold` consecutive counting failures (`countsAgainstCircuit`);
after `cooldownMs` one probe is admitted (half-open) while other calls skip;
its outcome closes or re-opens the circuit. A permit the call gives back
without an outcome (abort, hedge loser, deadline) frees the probe slot.

Breakers have generations: `reset()` (also from `updateProvider`, e.g. a key
rotation) and every opening start a new one, and outcomes of permits from an
older generation are ignored. Without this, calls still in flight with a
rotated-out key would fail after the reset and lock the new key out for a
whole cooldown, and a stale request could re-open a circuit around a probe.

## Errors

Codes, not classes, carry meaning (`src/core/errors.ts`). `retryable` decides
same-target retries; `fallbackOn` decides moving on; `countsAgainstCircuit`
decides breaker accounting. Deterministic problems (schema mismatch, invalid
request, configuration) are not retried on the same target (unless the
provider says otherwise: OpenAI's `x-should-retry: true`); a response that
lacks answers (or the answers object) is, since that is usually transient.
The circuit counts by code, never by that flag.

## Configuration philosophy

Fail at configuration time when possible (unknown providers, targets without
a model, duplicate targets, invalid policies, unknown names passed to
`disable`), at request time before any network call otherwise (question
validation, limits), and only then on the wire. `undefined` never switches
anything off (options are often read from env vars that may be unset): in the
config and per call it means the default, in `configure()` "unchanged". "None"
is spelled explicitly: `Infinity` for time budgets, `false` for `escalate` /
`hedge`, `[]` for fallbacks. `null` is rejected as the value of every known option (client config, `configure()`,
call options, provider options, route targets, questions) rather than guessed at: it reads as "none" to some and "unset" to
others. A `null` options *object* (`decide(request, null)` from JS) is
unambiguous and means no options. The types say the same: every optional field of
a config, policy, provider config or call option also accepts `undefined`,
so configs built from optional env values compile under
`exactOptionalPropertyTypes` (`OptionalFields<T>` for the partial policies).

Unknown option keys are configuration errors, with a "did you mean" hint:
in the client config, its policy objects, `configure()`, per-call options,
route targets, hook objects and declarative provider configs. TypeScript
only flags excess keys in object literals; configs built at runtime and
JavaScript callers would otherwise lose a typo such as `baseURL` or
`timeOutMs` to a silent default. The accepted keys are listed once per
interface through `keysOf<T>()`, which fails to compile when a list and its
interface disagree. The check must never reject what the library itself
hands out: targets from events and `status()` (with `label`, `enabled`,
`circuit`) are accepted as targets, and a preset spread into a System One
config is accepted. Hook objects are often class instances with helpers of
their own, so only functions that look like a hook are checked: an own
`onX` function must be a known hook, while an inherited (prototype) method
is rejected only when it is a near miss of one (`onsuccess`, `onSucess`), so
a class's own helpers such as `onDestroy` on its prototype are left alone. Call options put on
the request object are pointed to the second argument of `decide()`.
Values of the wrong kind get the same treatment, because a merge would drop
them silently: `retry: false`, `circuitBreaker: false`, `escalate: true`,
`fallbackOn: 'timeout'` or an unknown code in it, `allowRefusals: 'false'`
from an env var, a `signal` that is not an `AbortSignal`, a `baseUrl` that is
not an http(s) URL, `escalate.questions` as a string, provider options of the
wrong kind (`requireApiKey: 'no'` would read as true, `compat: 'VLLM'` as the
default mode, `limits.modalities: 'text'` would pass `includes`), a `preset`
that a preset `type` would ignore, and unknown keys in questions and their
option specs. Each adapter declares its options' kinds next to their keys.
Async hooks are not awaited, but their rejections go to `onHookError` like
thrown errors, so a failing metrics sink can never take the process down. The `fallbackOn`
and `escalate` predicates must be synchronous: an async function is refused
when configured, and a promise returned anyway counts as false with its
rejection handled. Events and records agree: every `attempts` entry with an
attempt number had one `onAttempt`, and every failed one an `onAttemptFailed`,
except attempts cut off by a cancellation (caller abort, overall deadline,
losing hedge); the engine model test checks this on every seed.

Provider names in routes are deliberately not checked at compile time: the
type cannot tell a literal typo from a `string[]` read from config, and the
construction-time check already names the known providers. Runtime reconfiguration
replaces state atomically; in-flight calls keep the route and policies they
started with, while provider changes (disable, enable, update, remove) apply to
the targets they have not reached yet.

## Testing strategy

- Adapters: contract tests against an injected `fetch` with byte-level request
  assertions and real vendor error bodies (test/providers).
- Router: virtual time (`ManualClock`, shipped in `decisionkit/testing` so
  consumers can do the same) so retries, timeouts, hedging and deadlines are
  deterministic and fast.
- Runtime reconfiguration (test/reconfig): adversarial scenarios (hooks that
  reconfigure mid-call, provider updates during a probe, …) and a seeded
  fuzz of random reconfiguration from every hook across concurrent hedged
  calls (`FUZZ_SEEDS=3000` for a deeper sweep).
- Router model test (test/engine-model.test.ts): seeded random scenarios
  checked against a plain reference implementation of the sequential
  algorithm (exact target, escalation, duration, call counts) and against
  invariants with hedging (settles, no leaked timers or calls, one attempt
  record per call, success iff sequential success). `ENGINE_MODEL_SEEDS=10000`
  for a deeper sweep.
- Property tests with seeded generators for the pure pieces whose input
  space is large: question chunking (test/questions.test.ts) and wire-id
  mapping (test/providers/shared.test.ts). Each was checked against
  hand-made mutants; use a well-mixed generator (mulberry32), as the low
  bits of a plain LCG cycle too fast to explore the space.
- End-to-end over real sockets (test/e2e) for what fakes cannot show: socket
  hang-ups, refused connections, HTML proxy errors.
- Mutation testing (Stryker, run ad hoc) was used to find untested behaviour.
- `npm run test:pack` checks the published package; `npm run test:live`
  checks real endpoints when keys are available.
