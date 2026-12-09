# decisionkit

One TypeScript client for **decision-model APIs** — the "System One" models
that answer typed questions (yes/no, multiple choice, rubric scores) about an
input with calibrated probabilities instead of generating text.

- **Providers:** Google **Gemini Decisions** (`gemini-decision-1`), **OpenAI
  Decisions** (`gpt-6-luna`), TypeSafe **Jev** (System One API), plus
  OpenRouter, Perplexity and **locally served models** (Ollama, Ollaya,
  llama.cpp, LM Studio, vLLM, SGLang).
- **Routing:** a primary provider/model backed by any number of fallbacks,
  with per-target retries (exponential backoff, `Retry-After`/`RetryInfo`),
  circuit breakers, time budgets, hedged requests for tail latency, and
  optional confidence-based escalation.
- **Runtime control:** swap the primary, reorder fallbacks, switch named
  routes, disable a provider, rotate keys, or tune policies — while the app runs.
- **One answer model:** every provider's response is normalized into the same
  typed answers, with answer types inferred from your questions.
- **Drop-in:** zero runtime dependencies, ESM, Node ≥ 20.19 / Bun / Deno /
  edge runtimes (anything with `fetch` and `AbortController`).

```ts
import { createDecisionClient, q } from 'decisionkit';

const decisions = createDecisionClient({
  providers: {
    gemini: { type: 'gemini' },                         // GOOGLE_API_KEY or GEMINI_API_KEY
    jev: { type: 'jev' },                               // TYPESAFE_API_KEY
    local: { type: 'ollama', defaultModel: 'nimble' },  // http://localhost:11434
  },
  route: ['gemini', 'jev/jev-1.14.0', 'local'],          // primary first, then fallbacks
});

// Questions defined elsewhere keep their literal option types unless annotated
// `: QuestionSet`, which widens them (use `satisfies QuestionSet` instead).
const { answers, target } = await decisions.decide({
  input: 'My order arrived with a cracked screen. I need a replacement before Friday!',
  questions: {
    damaged: q.boolean('Does the customer report a damaged item?'),
    team: q.choice('Which team should handle this?', ['billing', 'shipping', 'tech']),
    urgency: q.score('How urgent is this?', ['can wait', 'this week', 'today']),
    topics: q.multi('Which topics are mentioned?', ['refund', 'replacement', 'delivery']),
  },
});

answers.damaged.probability; // 0.97      (number)
answers.team.choice;         // 'shipping' (typed as 'billing' | 'shipping' | 'tech')
answers.urgency.label;       // 'today'
answers.topics.selected;     // ['replacement', 'delivery']
target;                      // 'gemini/gemini-decision-1'
```

---

## Contents

1. [Installation](#installation)
2. [Questions and answers](#questions-and-answers)
3. [Inputs](#inputs)
4. [Providers](#providers)
5. [Routing, fallbacks and resilience](#routing-fallbacks-and-resilience)
6. [Changing configuration at runtime](#changing-configuration-at-runtime)
7. [Errors](#errors)
8. [Observability](#observability)
9. [Testing your code](#testing-your-code)
10. [Custom providers](#custom-providers)
11. [Provider differences worth knowing](#provider-differences-worth-knowing)
12. [Development](#development)

---

## Installation

The package has no runtime dependencies and is not published to a registry.
Pick one:

```sh
# 1. Pack a tarball (builds dist/ via prepack) and install it
cd decisionkit && npm install && npm pack          # -> decisionkit-0.1.0.tgz
cd ../your-app && npm install ../decisionkit/decisionkit-0.1.0.tgz

# 2. Or link the folder (build it first: a linked folder is not built for you)
cd decisionkit && npm install && npm run build
cd ../your-app && npm install ../decisionkit       # or: pnpm add file:../decisionkit
```

3. Or copy `src/` into your project: the sources are plain TypeScript (strict,
   ESM, `.js` import suffixes for NodeNext/Bundler resolution), no build step.

The types use `fetch`/`AbortSignal`/`Response`, so your tsconfig needs
`"lib": [..., "DOM"]` or `"types": ["node"]` (also for the built `.d.ts`
unless `skipLibCheck` is on). Two entry points: `decisionkit` and
`decisionkit/testing` (mock provider). The package is ESM; a CommonJS project
can use it on Node 20.19+ or 22.12+ (`require(esm)`) with `"module": "nodenext"`
(or `"node20"` on TypeScript 7); `"node16"` rejects the `require` (TS1479).

When you re-pack an updated copy without changing `version`, install the
tarball again explicitly (`npm install ../decisionkit/decisionkit-0.1.0.tgz`):
a plain `npm install` keeps the cached copy of the same version.

---

## Questions and answers

Questions are keyed by ids you choose; answers come back under the same ids.
Build them with `q` (option literals are inferred, so answer types are exact):

| Builder | Asks | Answer |
|---|---|---|
| `q.boolean(instructions, { trueDescription?, falseDescription? })` | Is the statement true? | `{ type: 'boolean', probability, value, confidence }` |
| `q.choice(instructions, options)` | Which one of N mutually exclusive options? | `{ type: 'choice', choice, confidence, probabilities }` |
| `q.score(instructions, levels)` | Where on an ordered rubric (lowest first)? | `{ type: 'score', score, level, label, confidence, probabilities }` |
| `q.multi(instructions, options, { threshold? })` | Which of these options apply (any number)? | `{ type: 'multi', selected, probabilities }` |

Options and levels are strings or objects with a description:

```ts
q.choice('Route the ticket', [
  { value: 'refund', description: 'Customer wants money back' },
  { value: 'replace', description: 'Customer wants a new unit' },
  'other',
]);
q.score('Severity', ['cosmetic', { label: 'functional', description: 'feature broken' }, 'data loss']);
```

Option values and level labels must be unique within their question.

**Semantics (identical for every provider):**

- `boolean.probability` is P(true). `value` is `probability >= 0.5`; apply your
  own threshold when false positives and false negatives cost differently.
- `confidence` is always *the probability of the most likely outcome*
  (`max(p, 1 - p)` for booleans, the winning option's / level's probability
  otherwise). Providers' own `confidence` statistics differ in meaning (Jev,
  Ollama, vLLM and Gemini each compute something different), so the raw value
  is kept separately as `providerConfidence`.
- `choice.probabilities` contains every option (missing ones are 0).
- `score.score` is the *expected* level index (0-based, may be fractional),
  `level` the most probable level, `label` its label. To map onto your own
  scale (e.g. 1–5), use `level + 1` or `score + 1`.
- `multi` has no native wire type anywhere; the library asks one yes/no
  question per option (asked as `'topics[0]'`, `'topics[1]'`, …, with the
  instructions from the exported `multiOptionInstructions(instructions,
  option)`; on the wire the ids may be rewritten again, e.g. `topics_0` for
  System One servers) and assembles the result. `selected` holds the options
  whose probability is at least `threshold` (default 0.5), sorted by
  probability; `probabilities` has every option. A multi answer has no single
  `confidence`.
- Use `client.ask(input, question)` to get one answer directly. It never
  returns a refusal (a refusal falls back, whatever `allowRefusals` says);
  use `decide` for that.

---

## Inputs

`input` is a string or an array of parts:

```ts
await decisions.decide({
  input: [
    { type: 'text', text: 'Customer photo of the delivered item:' },
    { type: 'image', data: pngBytes, mimeType: 'image/png' },   // Uint8Array, base64 or data: URL
    { type: 'json', data: { orderId: 'A-77', tier: 'gold' } },
  ],
  questions: { matches: q.boolean('Does the photo show the ordered product?') },
});
```

| Part | Gemini | OpenAI | Jev / OpenRouter | Local System One servers |
|---|---|---|---|---|
| `text` | ✓ | ✓ | ✓ | ✓ |
| `json` | as JSON text | `input_json` (objects within 32 levels, 10,000 values, 256 KiB; otherwise text) | native `state` (a lone scalar as its JSON text) | native `state` (same) |
| `image` | inline or URL | inline or URL | PNG/JPEG inline (`assets`) | Ollama, llama.cpp, LM Studio, vLLM, SGLang |
| `audio`, `video`, `document` | ✓ | – | – | – |

Targets that cannot take the input (a modality, an image by URL, too many
options or levels) are **skipped automatically** and the next target in the
route is used. Large question sets are **split into several requests** when a
target has a per-request cap (Jev 32, Ollama 64, OpenAI 400, Gemini 1000) and
the answers are reassembled.

---

## Providers

Declare providers under any name you like; `type` picks the protocol or preset.
Keys come from `apiKey` (a string or a function, sync or async, for rotation)
or the conventional environment variable. A key function that throws (say,
the vault is down) fails that target with `authentication`, naming the cause;
one that returns `undefined` means "no key" (the environment is not consulted
as a fallback), which fails a provider that requires one.

When the providers object is declared on its own, keep the `type` literals
with `satisfies` (a plain object literal widens `'ollama'` to `string`):

```ts
import type { ProviderConfig } from 'decisionkit';
const providers = { local: { type: 'ollama', defaultModel: 'nimble' } } satisfies Record<string, ProviderConfig>;
```

Configs read from JSON or env are checked at runtime as well: an option the
provider type does not have (`baseURL`, `apikey`, OpenAI's `compat` on a
System One preset) throws a `configuration` error that lists the valid
options, with a "did you mean" hint for near misses. The same holds for the
client config, `configure()`, per-call options, route targets and hook names.
`null` is rejected too (leave an option out, or `undefined`, for its
default), so `apiKey: null` from a config file cannot be sent as a key.

| `type` | Service | Default endpoint | Default model | Key (env) |
|---|---|---|---|---|
| `gemini` | Gemini Decisions API | `https://generativelanguage.googleapis.com/v1beta/decisions` | `gemini-decision-1` | `GOOGLE_API_KEY`, then `GEMINI_API_KEY` |
| `openai` | OpenAI Decisions API | `https://api.openai.com/v1/decisions` | `gpt-6-luna` | `OPENAI_API_KEY` |
| `jev` | TypeSafe Jev (System One) | `https://api.typesafe.ai/v1/systemone` | `jev-latest` | `TYPESAFE_API_KEY` |
| `openrouter` | OpenRouter System One API | `https://openrouter.ai/api/v1/systemone` | `typesafe/jev-1.14` | `OPENROUTER_API_KEY` |
| `perplexity` | Perplexity decisions | `https://api.perplexity.ai/v1/decisions` | `pplx-decider-latest` | `PERPLEXITY_API_KEY` |
| `ollama` | Ollama ≥ 0.35 | `http://localhost:11434/v1/systemone` | – | `OLLAMA_API_KEY`, only for `https://ollama.com` |
| `ollaya` | Ollaya | `http://127.0.0.1:11435/v1/systemone` | – | optional: `OLLAYA_API_KEY` |
| `llamacpp` | llama.cpp `llama-server` | `http://127.0.0.1:9931/v1/systemone` | – | optional: `LLAMA_API_KEY` |
| `lmstudio` | LM Studio | `http://localhost:1234/v1/systemone` | – | – |
| `vllm` | vLLM | `http://localhost:8000/v1/systemone` | – | optional: `VLLM_API_KEY` |
| `sglang` | SGLang | `http://127.0.0.1:30000/v1/systemone` | – | – |
| `systemone` | any other System One server | `baseUrl` required | – | `envKeys` |

"optional" keys (Ollaya, llama.cpp, vLLM) are read from their environment
variables only with `requireApiKey: true`, so a key meant for one machine is
never sent to another; an explicit `apiKey` is always used. Passing `envKeys`
yourself (System One types) also turns the lookup on: the variables you list
are always read. A caller-supplied
`Authorization` header (or `x-goog-api-key` for Gemini) in `headers` replaces
the configured key entirely, e.g. for a gateway with its own auth.

`gemini` and `openai` follow their official SDKs: the environment key is sent
to whatever `baseUrl` you configure. When pointing them at a gateway or a
local server, pass `apiKey` explicitly (or `compat: 'vllm'` for local
OpenAI-style servers, which does not read `OPENAI_API_KEY` unless you set
`requireApiKey: true`).

**Which API do local servers speak?** (The request and response shapes of each
protocol, with examples, are in [docs/protocols](docs/protocols/), shipped
with the package.) All of the local servers above implement
TypeSafe's Jev request/response format at `POST /v1/systemone` — it is the
de-facto standard for local decision models, so the `jev` adapter and the
local presets share one implementation. vLLM and LM Studio *additionally*
serve OpenAI's `/v1/decisions` shape; use `type: 'openai'` with
`baseUrl: 'http://localhost:8000/v1', compat: 'vllm'` if you prefer it
(`compat: 'vllm'` sends JSON parts as text, allows at most 64 text-only
questions, omits OpenAI-only fields, does not read `OPENAI_API_KEY` (unless
`requireApiKey: true`) and has
no default model: name the served model in `defaultModel` or the route).

Common options (all optional): `baseUrl`, `apiKey`, `defaultModel`,
`headers` (a header whose value is `undefined`, say an unset env var, is left
out), `limits` (override detected limits, e.g. a local model that accepts
255 options; `maxQuestions: Infinity` for no limit). What `baseUrl` points at
depends on the protocol:

- System One (`jev`, the local presets, `systemone`): the server root
  (`http://gpu-box:11434`); `/v1/systemone` is appended (`/v1/decisions` for
  `perplexity`).
- `openai`: the API root *including* `/v1` (`http://localhost:8000/v1`);
  `/decisions` is appended.
- `gemini`: the server root; `/v1beta/decisions` is appended, or only
  `/decisions` when `baseUrl` already ends in a version segment (`…/v1beta`;
  a `…/v1` is kept as given, although Google serves decisions only on
  `v1beta`).

Segments the URL already ends with are not repeated, so the full endpoint from
the table above works too. An explicit `path` option is appended verbatim. A
query string in `baseUrl` (`?api-version=…` for a gateway) stays at the end.
Protocol-specific options:

```ts sketch
{ type: 'openai', organization, project, safetyIdentifier, promptCacheKey,
  path, requireApiKey, compat /* 'openai' | 'vllm' */ }
{ type: 'gemini', apiVersion /* 'v1beta'; not repeated if baseUrl ends in it */,
  vertex: { project, location /* region, 'us', 'eu' or 'global' */, accessToken } } // experimental
{ type: 'jev' | 'ollama' | …, path, imageMode, requireApiKey, envKeys,
  longContext /* Jev's 262k-token header */, requestIdHeaders }
```

Model ids go in the route (`'jev/jev-1.14.0'`, `'openrouter/typesafe/jev-1.13'`
— everything after the first `/` is the model) or in `defaultModel`.

---

## Routing, fallbacks and resilience

A **route** is an ordered list of targets — the first is the primary, the rest
are fallbacks. Write it as an array or as a string (handy for env vars):

```ts
route: ['gemini', { provider: 'jev', model: 'jev-1.14.0', attemptTimeoutMs: 3000 }, 'local/nimble']
route: process.env.DECISION_ROUTE ?? 'gemini, jev/jev-1.14.0, local/nimble'
```

A target without a model uses its provider's default model; a target with
neither is rejected when the route is set. With a single provider that has a
default model, `route` may be omitted.

For each target, in order:

1. **Skip** it if it is disabled, its circuit is open, or it cannot serve the
   request (modality, option/level limits).
2. **Call** it (splitting the questions into chunks if needed), with a
   per-attempt timeout.
3. On a **retryable** failure (`rate_limited`, `overloaded`, `server`,
   `timeout`, `network`, a garbled response) **retry** the same target with
   exponential backoff + jitter, or exactly the server's `Retry-After` /
   `google.rpc.RetryInfo` delay. If the server asks for a longer wait than
   `retry.maxRetryAfterMs`, or the wait would run past the call's `timeoutMs`
   deadline, don't wait: move on.
4. Otherwise **fall back** to the next target (by default on every error except
   a caller abort; restrict with `fallbackOn`).

```ts
createDecisionClient({
  providers: { … },
  route: [...],
  routes: { cheap: ['local', 'jev'], careful: ['gemini', 'openai'] }, // named routes
  defaultRoute: undefined,   // or 'cheap': start on a named route (instead of `route`, not with it)
  retry: { maxRetries: 2, initialDelayMs: 250, maxDelayMs: 8000, multiplier: 2,
           jitter: 'full', maxRetryAfterMs: 20000 },                    // defaults shown
  circuitBreaker: { enabled: true, failureThreshold: 5, cooldownMs: 30000 }, // see below
  attemptTimeoutMs: 15000,   // per HTTP attempt (Infinity: none)
  timeoutMs: 60000,          // whole call, across retries and fallbacks (Infinity: none; undefined: default)
  fallbackOn: undefined,     // default: every error except a caller abort; or a list of codes / (error) => boolean
  maxConcurrentChunks: 4,
  hedge: false,              // e.g. { afterMs: 800 }, see below
  allowRefusals: false,
  hooks: { onFallback: (e) => console.warn(`${e.from.label} failed, trying ${e.to.label}`) }, // see Observability
  onHookError: (error, hook) => console.error(hook, error),
});
```

Per call, override these: `decide(request, { route: 'cheap', signal,
timeoutMs, attemptTimeoutMs, retry, escalate, hedge, allowRefusals })`
(`escalate: false` / `hedge: false` switch them off for one call; an
`undefined` field means the client's setting). `fallbackOn`, `circuitBreaker`
and `maxConcurrentChunks` are client-wide only. Where a setting exists at
several levels, the call's value wins over the route target's
(`attemptTimeoutMs`), which wins over the client's. A `retry` object is merged
field by field: the client's over the defaults, then a target's, then the
call's, and `configure({ retry })` over the current one (so `{ maxRetries: 0 }`
changes only that field). Invalid values throw a
`configuration` error before any request is sent.

If you keep options in a variable, write `const opts = { … } satisfies
DecideOptions` rather than `const opts: DecideOptions`: with the annotation
`allowRefusals` is `boolean | undefined`, so the answers are typed as possibly
refused.

**Circuit breakers** are per target (`provider/model`) and shared by all calls.
`failureThreshold` counts consecutive *failed target runs* (after its
retries), not HTTP requests: with `maxRetries: 2`, five failed calls are 15
failed requests. Only failures that say something about the target count
(retryable errors, `authentication`, `permission`, `quota_exceeded`,
`not_found`, malformed answers); a bad request does not: it neither adds to
nor resets the count, though as the probe it closes the circuit (the target
did answer). After `cooldownMs`
one probe call is let through while other calls keep skipping the target; its
success closes the circuit, its failure re-opens it. After `resetCircuits()`
or `updateProvider()` (say, a rotated key), calls still in flight from before
do not count against the fresh circuit. A changed `circuitBreaker` policy
(`configure()`) applies at once, to existing circuits too.

**Deadlines with fallbacks.** `timeoutMs` covers the whole call, and a
target spends up to `attemptTimeoutMs` per attempt, retries included. So a
primary that hangs uses up `(maxRetries + 1) × attemptTimeoutMs` plus backoff
before the next target is tried: with the defaults (15 s, 2 retries) a call
budget under 45 s may never reach a fallback. When you set a short
`timeoutMs`, set `attemptTimeoutMs` (and perhaps `retry.maxRetries`) to match;
the timeout error names the targets it never reached:

```ts
await decisions.decide(request, { timeoutMs: 2000, attemptTimeoutMs: 500, retry: { maxRetries: 1 } });
```

A provider that ignores its abort signal cannot stall a call: every attempt is
raced against its timeout. A timeout raised by your own `fetch` (for example
`AbortSignal.timeout()`) counts as a retryable `timeout`, not as a caller abort.

**Hedged requests (tail latency).** With `hedge: { afterMs, maxParallel? }`,
when the running target has not answered after `afterMs` the next target is
started *in parallel*; the first good answer wins and the others are cancelled
(recorded in `attempts` as `aborted`; cancellations never count against a
circuit). A target that fails outright hands over immediately, as without
hedging. `maxParallel` (default 2) caps the targets in flight. An error that
must not fall back (see `fallbackOn`) ends the route at that target, as in a
sequential call: hedges started after it are cancelled and their answers are
not used, while earlier targets still running may answer. So hedging never
loses an answer the sequential call would have returned. (It cannot know the
future, though: a hedge that answers first wins even if the slower target
before it would later have failed with such an error.) With escalation, a hedge target that
is already running gives the second opinion, and an unsure hedge answer does
not beat a primary that is still running: the primary is waited for. Hedging costs
extra calls, so set `afterMs` around your primary's p95 latency.

```ts
createDecisionClient({ …, route: ['gemini', 'openai'], hedge: { afterMs: 800 } });
await decisions.decide(request, { hedge: false });   // not for this call
```

**Escalation (second opinions).** Route cheap-first and escalate when unsure:

```ts
createDecisionClient({
  providers: { local: { type: 'ollama', defaultModel: 'nimble' }, gemini: { type: 'gemini' } },
  route: ['local', 'gemini'],
  escalate: { minConfidence: 0.8 },        // or (result) => boolean
});
```

If any (or the listed `questions`) answer's `confidence` is below the
threshold, the next target is asked. In the client's policy, listed ids that
a request does not ask are ignored (the list may cover several kinds of
request); in `decide()`'s own options such an id is a typo and throws a
`configuration` error. A `multi` answer counts as unsure when any of its options is
(`max(p, 1 - p)` below the threshold), and a refusal (with `allowRefusals`)
always does. If the next target fails or the call's deadline expires, the
earlier answer is still returned (a caller abort still aborts); `escalated`
is true either way, and `target` / `targetIndex` tell which answer you got. Note that confidence is not comparable across
models in an absolute sense; tune thresholds per model.

**Refusals.** OpenAI (and some gateways) can refuse individual questions.
By default a refusal counts as a failure (`content_blocked`) and the request
falls back. With `allowRefusals: true` the answer is `{ type: 'refusal' }`
and its id is listed in `result.refusals`. The answer types widen
accordingly: per call with the literal `{ allowRefusals: true }`, or for every
call when the client is created with `allowRefusals: true` (the client is then
a `DecisionClient<true>`; a config object you type yourself is a
`DecisionClientConfig<true>`). Because it changes the types, `allowRefusals`
cannot be changed with `configure()`.

---

## Changing configuration at runtime

All routing state is live. A call already in flight keeps the route and
policies it started with; disabling, enabling, updating or removing a provider
still affects the targets it has not reached yet.

```ts
decisions.setPrimary('jev/jev-1.14.0');          // move/insert at the front (keeps its per-target settings)
decisions.setFallbacks(['local', 'openai']);     // keep primary, replace the rest ([] for none)
decisions.setRoute('openai, local');             // replace everything
decisions.defineRoute('night', ['local']);
decisions.useRoute('night');                     // switch to a named route

decisions.disable('gemini');                     // skip a provider (or 'gemini/<model>'); throws for an unknown name
decisions.enable('gemini');

decisions.addProvider('backup', { type: 'openrouter' });
decisions.updateProvider('jev', { apiKey: rotatedKey });   // merge + rebuild, resets its circuits
// (for a custom provider instance, such as a mock, pass a new instance instead)
decisions.removeProvider('backup', { prune: true });       // and drop it from routes
// removeProvider() and removeRoute() do nothing for a name they do not know

decisions.configure({ retry: { maxRetries: 0 }, attemptTimeoutMs: 5000, escalate: false, hedge: { afterMs: 500 } });
// omitted or undefined fields keep their value; escalate/hedge: false switch them off
decisions.resetCircuits();                       // all, a provider, or one target
// disable(), enable() and resetCircuits() throw for a provider or target they do not know
// (a target is known once a route names it, it is the default model, or a call used it).

decisions.status();
// { routeName, route: ['jev/jev-1.14.0', …], routes, providers, disabled,
//   targets: [{ label, provider, model, enabled, circuit: { state, consecutiveFailures, retryAt? } }],
//   settings: { timeoutMs, retry, hedge, escalate, fallbackOn: 'default' | 'custom' | codes, … } }
// targets: every target of the active route and of the named routes
```

`setPrimary` / `setFallbacks` produce an inline route: when a named route was
active, it is left unchanged and `status().routeName` becomes `undefined`. A
route may list each target once (`'p'` and `'p/<its default model>'` are the
same target).

A typical pattern is a feature flag or admin endpoint that calls `setRoute` /
`useRoute` from a config service, and a health probe that reads `status()`.
`status()` reports what calls have seen (circuits, failure counts), not the
configuration: a provider without a key looks healthy until a call fails
with `authentication` (which does count against its circuit).

---

## Errors

Every failure is a `DecisionError` with a stable `code`:

| `code` | Meaning | Retried on the same target |
|---|---|---|
| `invalid_request` | Malformed request or provider limit (400, 413, 422) | no |
| `authentication` / `permission` | Missing/invalid key, no access | no |
| `not_found` | Unknown model or endpoint | no |
| `rate_limited` | 429; `retryAfterMs` when the server said | yes |
| `quota_exceeded` | Out of credit (`insufficient_quota`, 402) | no |
| `overloaded` / `server` | 503/529 / other 5xx (except 501) and 409 | yes |
| `timeout` / `network` | Attempt timed out (also your own fetch's timeout, 408, 504) / connection failed | yes |
| `invalid_response` | Empty/unparseable body or a 2xx carrying an error object (retried), or an answer that breaks the schema (not retried) | if transient |
| `content_blocked` | Safety block or refusal | no |
| `unsupported` | Target cannot serve this input: skipped up front (limits, modality), or a failed attempt when the adapter finds it while encoding (e.g. a media type) or the server answers 501 (e.g. a local model that is not a decision model) | no |
| `circuit_open` | Target temporarily disabled by its breaker | (skipped) |
| `disabled` | Target or provider switched off with `disable()` | (skipped) |
| `aborted` | Your `AbortSignal` fired (or a hedge loser was cancelled) | never falls back |
| `configuration` | Bad client config or option, including an unknown option key (`baseURL`: "did you mean `baseUrl`?"), or a key or header that is not a valid HTTP header value (a line break inside it) | no |
| `all_targets_failed` | Route exhausted (`AllTargetsFailedError`) | — |

OpenAI's `x-should-retry` response header, when present, overrides the
table's retry decision for that response (not the circuit breaker's: a 503
still counts as a failure of the target, and a 400 it marks retryable is
retried but still does not count). A 2xx body that carries an error
object instead of answers (some gateways report billing and upstream
failures this way) is classified by its `error.code` when that is an HTTP
status (`{ error: { code: 402 } }` → `quota_exceeded`), keeping the
provider's message.

With the default `fallbackOn` every failure moves on to the next target, so
when nothing answers `decide()` throws an `AllTargetsFailedError` (code
`all_targets_failed`) — even for a one-target route — and the individual
codes are on its `attempts` / `lastError`. A `DecisionError` with another code
is thrown directly only for invalid requests and configuration (before any
call), caller aborts, the overall `timeoutMs`, and errors your `fallbackOn`
excludes.

Errors also carry `status`, `provider`, `model`, `requestId` (the
provider's, when it returned one), `providerCode`, `retryAfterMs`, the raw
`body`, and — when thrown by `decide()` — the full `attempts` trail
(`JSON.stringify(error)` includes a flat copy for logs). Your own per-call
`requestId` is not on the error; correlate through the `onFailure` event,
which carries it:

```ts
import { AllTargetsFailedError, DecisionError } from 'decisionkit';

try {
  await decisions.decide(request);
} catch (error) {
  if (error instanceof AllTargetsFailedError) {
    // Every target failed. lastError is the most recent real failure
    // (not a skip, and not a cancellation caused by another failure):
    if (error.lastError?.code === 'content_blocked') { /* … */ }
    if (error.hasCode('authentication')) alertOps('a provider key is invalid');
    for (const a of error.attempts) console.warn(a.target, a.attempt, a.error?.code, a.error?.message);
  } else if (error instanceof DecisionError && error.code === 'timeout') {
    // the call's own timeoutMs ran out (error.attempts has the trail so far)
  } else if (error instanceof DecisionError && error.code === 'aborted') {
    // caller cancelled
  }
}
```

API keys are never placed in URLs or error messages. Credentials you put in
a `baseUrl` query yourself (`?key=`, `?access_token=`, `?client_secret=`) are
redacted from error messages and their causes; a user name or password in a
`baseUrl` is refused up front (fetch cannot send one; use a header). A key
that fetch would reject is reported without its value.

---

## Observability

```ts
const off = decisions.on({
  onAttempt: (e) => {},                // { requestId, target, attempt, targetIndex }
  onAttemptFailed: (e) => {},          // + error, durationMs, retryInMs?; once per failed attempt,
                                       //   including a refusal or malformed answer
  onTargetSkipped: (e) => {},          // disabled / circuit open / unsupported
  onFallback: (e) => metrics.inc('decision_fallback', { from: e.from.label, to: e.to.label, code: e.error.code }),
  onEscalate: (e) => {},
  onHedge: (e) => {},                  // { from: [still running], to } — started in parallel
  onSuccess: (e) => {},                // target, attempt, durationMs (that target's time, retries included),
                                       // totalDurationMs (the call's), usage, escalated, hedged
  onFailure: (e) => {},
});
```

Hooks run synchronously; an async hook is not awaited. Their exceptions and
rejections are swallowed (see `onHookError` below). Every result also
carries `attempts`, `durationMs`, `usage` (`{ inputTokens?, outputTokens?,
totalTokens? }`, summed across chunks; a count is left out unless every chunk
reported it, and `totalTokens` is input + output when the provider reports
those but no total), provider `requestIds`,
`warnings` (lossy conversions, chunks answered by different models) and the
`raw` response bodies,
plus `targetIndex` (0 = primary answered), `escalated`, `hedged` and the
call's `requestId`.

Pass `requestId` and `metadata` per call to correlate events with your logs
and traces; both appear on every hook event:

```ts
await decisions.decide(request, { requestId: ticket.id, metadata: { tenant, traceId } });
```

Hook exceptions and async hook rejections never break a request (nor the
process); pass `onHookError: (error, hook) => …` in the config to see them. Event payloads: `target`/`from`/`to` are
`{ label, provider, model }` objects (in `result.attempts` the `target` is the
label string); `onTargetSkipped`'s `reason` is a `DecisionError` (`disabled`,
`unsupported` for limits, `circuit_open`, or `configuration` for a target
without a model, a provider removed while the call ran, or a custom
provider whose `limits()` threw); skipped targets appear in `attempts` with `attempt: 0` and
`skipped: true`;
`onEscalate`'s `to` is absent when no target is left to ask, and may be an
earlier target than `from` when a hedge started later answered first.

---

## Testing your code

`decisionkit/testing` provides an in-memory provider:

```ts
import { createDecisionClient, q } from 'decisionkit';
import { ManualClock, answer, createMockProvider } from 'decisionkit/testing';

const primary = createMockProvider({ failures: ['overloaded', 'overloaded', 'overloaded'] });
const backup = createMockProvider({ respond: () => ({ spam: answer.boolean(0.97) }) });
const clock = new ManualClock(); // virtual time: the retry backoff costs no real time
const client = createDecisionClient({ providers: { primary, backup }, route: ['primary', 'backup'], clock });

const { answers, provider } = await client.decide({ input: 'WIN A PRIZE', questions: { spam: q.boolean('Spam?') } });
// provider === 'backup'; primary.calls has the three attempts; clock.sleeps the two backoffs
```

`ManualClock` is a virtual clock for the client's `clock` option. By default
it moves time itself whenever something sleeps (retry backoff, the mock's
`latencyMs`) and nothing else can run: it jumps to the earliest pending sleep,
firing the timers that fall due on the way. Sleeps cost no real time but
otherwise behave as in real time: parallel calls and chunks sleep at the same
time, and an attempt timeout, hedge delay or deadline that falls due first
fires first (cutting the sleep short). Timers alone never move time: with
mocks that answer instantly, a hedge is never started.
`new ManualClock(false)` moves time only when the test calls
`await clock.advance(ms)`, for testing attempt timeouts, deadlines, hedging
and circuit cooldowns step by step. Your own `Clock` needs `now()`,
`sleep(ms, signal)` and `setTimer(fn, ms)` returning a cancel function (the
client sets no timer for an infinite budget; should one get `Infinity`, it
must never fire).

Prefer `respondWith` to script answers: it is keyed like your questions, so a
misspelled question id or option value is a compile error (and throws at
runtime), and it takes multi-select answers per option:

```ts
import { q, type QuestionSet } from 'decisionkit';
import { createMockProvider, respondWith } from 'decisionkit/testing';

const questions = {
  damaged: q.boolean('Is the item damaged?'),
  team: q.choice('Which team?', ['billing', 'shipping']),
  urgency: q.score('How urgent?', ['low', 'high']),
  topics: q.multi('Topics?', ['refund', 'delivery']),
} satisfies QuestionSet;

createMockProvider({
  respond: respondWith(questions, {
    damaged: 0.9,                         // P(true)
    team: { shipping: 0.8, billing: 0.2 }, // per option
    urgency: [0.3, 0.7],                   // per level
    topics: { refund: 0.9 },               // per option; missing ones are 0
  }),
  failures: ['rate_limited'],              // thrown first, one per attempt
  latencyMs: 20,                           // on the client's clock, abortable
});
```

Questions you leave out get deterministic defaults (booleans 0.8, the first
option, the highest level, every `multi` option at 0.8 so all are selected).
They all lean one way, so script every question a test's assertions depend on.
The raw form (`respond: () => ({ … })`) may answer ids a request does not ask
(one function can serve several calls). It still catches the two silent
mistakes: a `multi` answered under its own id (it is asked per option, as
`'topics[0]'`, …) and a near-miss of an id the request asks and the answers
leave out (`spma` for `spam`). Those throw, and are also raised as an uncaught
error, so a fallback target cannot hide them; `respondWith` catches typos at
compile time. Any value may also be a raw answer from `answer`
(also exported by `decisionkit/testing`), e.g. `answer.refusal('policy')` to test
refusal handling. A `respond` function may instead return a full
`ProviderResponse` (`{ answers, raw }`, optionally `model`, `usage`, …), which is passed through
verbatim, e.g. to test missing or malformed answers. `mock.fail('timeout')`
queues more failures (codes or `DecisionError`s) while a test runs.

A mock's targets are labelled `<name>/mock-model` unless you give it a
`defaultModel`. You can also inject `fetch` (any WHATWG-compatible
implementation; the client calls it as `fetch(url: string, init: RequestInit)`,
the `FetchLike` type), a `clock` and a `random` source into the client for
fully deterministic tests. Retry backoff is jittered with `random`, so a test
that asserts on times (with `ManualClock`) should pass `random: () => 0.5` or
`retry: { jitter: 'none' }`.

---

## Custom providers

Anything implementing `DecisionProvider` can be routed to:

```ts
import type { DecisionProvider } from 'decisionkit';

const inHouse: DecisionProvider = {
  name: 'inhouse',
  protocol: 'custom',
  defaultModel: 'v3',
  limits: () => ({ maxQuestions: 100, minChoiceOptions: 2, maxChoiceOptions: 50,
                   minScoreLevels: 2, maxScoreLevels: 10, modalities: ['text'], mediaUrls: false }),
  async decide(request, ctx) {
    // request.questions: [id, { type: 'boolean' | 'choice' | 'score', … }][]
    //   (a `multi` question arrives as one boolean question per option, with ids
    //   such as 'tags[0]'; answer each entry under the id it came with);
    // ctx: { model, signal, fetch, attempt, chunk?: { index, count }, now(), sleep? } — use ctx.now / ctx.sleep
    // rather than Date.now / setTimeout so tests with a ManualClock stay virtual
    return { answers: { /* id → { type: 'boolean', probability } | … */ }, raw: null };
  },
};

createDecisionClient({ providers: { inhouse: inHouse, gemini: { type: 'gemini' } }, route: ['inhouse', 'gemini'] });
```

Throw `DecisionError`s from `decide` to control retry/fallback behaviour; any
other exception (including a bug such as a `TypeError`) is treated like a
failed `fetch`: a retryable `network` error with the original as `cause`. The
client handles chunking, argmax, confidence and validation. It does not
renormalise the probabilities you return, and a `score` you return is used
as the expected level instead of the one it would compute.

---

## Provider differences worth knowing

These were compiled from the providers' official SDKs and OpenAPI schemas
(December 2026); the APIs are young, so check them against current docs.

- **Question limits per request:** Gemini 1000, OpenAI 400, Jev 32 (documented,
  unenforced by its SDKs), Ollama/vLLM 64, Ollaya 256. Chunking is automatic.
- **Options / levels:** choice 2–255 everywhere (Ollama's common models and
  vLLM: 26 — raise via `limits` if your model allows more); score levels 2–10,
  except Gemini (2–255).
- **Yes/no criteria:** Gemini `true_description`/`false_description`, Jev
  `criteria: {true, false}`, OpenAI has none — a boolean with descriptions is
  sent to OpenAI as a typed `true`/`false` choice so the rubric is preserved.
- **Gemini** clamps yes/no probabilities to [0.01, 0.99]; it returns no model
  id; a safety block (`prompt_feedback.block_reason`, or a 400 naming a block
  reason) yields `content_blocked`.
  Decisions exist only under `v1beta` (the SDKs' `v1` default 404s).
- **Jev** rounds probabilities to 2 decimals, never refuses, accepts images
  only as PNG/JPEG behind a feature header (sent automatically).
- **Local servers** compute `confidence` differently and may not round; Ollama
  requires `instructions` (always sent), vLLM rejects unknown fields (none are sent).
- **Probabilities are required.** A choice or score answer that arrives
  without a distribution fails as `invalid_response` (and falls back) rather
  than being read as 100% certain. Malformed answers are not retried on the
  same target; empty or unparseable bodies, and responses missing answers,
  are.
- **Inline media** needs a `mimeType` unless it is a data URL or a PNG, JPEG,
  GIF or WebP image (detected from its bytes).
- **Question ids** are mapped to wire-safe ids where needed (Gemini allows only
  `[A-Za-z0-9_-]`), and mapped back.

---

## Development

```sh
npm install
npm test            # vitest: unit, adapter contract, routing and real-HTTP e2e tests
npm run typecheck   # strict tsc incl. type-level tests
npm run build       # dist/
npm run check       # typecheck, test, README example check, build
npm run test:pack   # pack, install into a scratch app, import + type-check the published build
                    # (also runs it under Bun and Deno when they are installed)
npm run test:live   # opt-in: real endpoints for every provider whose key is set (see test/live)
```

The protocol mappings were built from the providers' SDK sources and API
schemas, not against live accounts. Run `npm run test:live` with your keys once
before relying on a provider: its questions have obvious answers, so it also
catches a mapping that "works" but scrambles options.

Design notes for maintainers are in [docs/DESIGN.md](docs/DESIGN.md); the
protocol research behind each adapter is in [docs/protocols](docs/protocols/).

Layout: `src/core` (errors, retry, circuit breaker, HTTP, events),
`src/providers` (one file per wire protocol + presets), `src/client.ts`
(router), `src/questions.ts` / `src/finalize.ts` (validation and answer
normalization), `src/testing.ts`.
