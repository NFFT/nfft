# Locally served decision models: API flavours (research as of 2026-12-08)

Scope: which wire formats local servers use for "System One" or decision models (typed `choice`/`noul`/`score`
questions answered with probabilities). The goal is to inform a TypeScript client that abstracts over them.

Legend:
- **[PRIMARY]**: read directly in the project's own repo, docs source or package. Commit or version given.
- **[SECONDARY]**: news, blogs or aggregators seen only through search snippets. Not verified.
- **[UNVERIFIED]**: claim seen in one place only, or inferred.

Network note: these hosts could not be reached from this sandbox (DNS blocked): `ollama.com`, `alternativeto.net`,
`towardsdatascience.com`, `pyshine.com`, `docs.perplexity.ai`, `huggingface.co`. Because of that, `thenewstack.io` and
`hackernoon.com` were not fetched either, and only search snippets were used for them. GitHub (`github.com`,
`raw.githubusercontent.com`, `git clone`) and npm worked, so almost all the protocol facts below come from primary
sources: the projects' own repositories as of 2026-12-08.

---

## 0. TL;DR

| Server | Default base URL | Jev/System One flavour | Other decision endpoint(s) | Streaming | Auth (local) |
|---|---|---|---|---|---|
| **Ollama** ≥0.35.0 | `http://localhost:11434` (JS client default `http://127.0.0.1:11434`) | `POST /v1/systemone` (only) | **none**: no `/api/decide`, no `/v1/decisions` | no | none |
| **Ollaya** | `http://127.0.0.1:11435` | `POST /v1/systemone`, `POST /v1/decisions` (alias), `GET /v1/models` (TypeSafe shape) | native `POST /api/decide` (superset) | no (`stream:true` → 422) | none, unless `OLLAYA_API_KEY` is set |
| **llama.cpp** `llama-server` | `http://127.0.0.1:9931` (README now says default port 9931; Docker examples still use 8080) | `POST /v1/systemone` | — | no | `--api-key` optional |
| **LM Studio** | `http://localhost:1234` | `POST /v1/systemone` (llama.cpp-backed) | `POST /v1/decisions` = **OpenAI Decisions** shape | not documented | none (placeholder key) |
| **vLLM** | `http://localhost:8000` | `POST /v1/systemone` (**with extras and stricter validation**) | `POST /v1/decisions` = **OpenAI Decisions** shape | no | `--api-key` optional |
| **SGLang** | `http://127.0.0.1:30000` | `POST /v1/systemone` | `POST /v1/decisions` = **SGLang's own shape** (not OpenAI, not Jev) | not documented | `--api-key` optional |
| **Perplexity Decider for Mac** | `http://127.0.0.1:8080/v1/decisions` [SECONDARY] | Perplexity's hosted shape, reportedly Jev-like, at `/v1/decisions` [SECONDARY] | — | ? | none [SECONDARY] |

**De facto standard.** For local servers this is TypeSafe's Jev/System One wire format at `POST /v1/systemone`: a request
of `{model, state, questions:{id:{type,instructions,criteria}}}` and a response of `{model, answers:{id:{type,...}}, usage:{input_tokens,output_tokens}}`.
Every local server surveyed implements it. The **second flavour** is the OpenAI Decisions API at
`POST /v1/decisions` (`input` plus a `questions` **array** with `predicate`/`choice`/`score`). vLLM and LM Studio implement it.

**Path collision: `/v1/decisions` means three different things.**
- Ollaya: an alias of the Jev body.
- vLLM and LM Studio: the OpenAI shape.
- SGLang: its own shape (`input`, `questions[]` with `id`/`question`/`options`/`yes_no`).
- Perplexity: its hosted path, reportedly with a Jev-like body.

A client must never infer the body shape from the path alone. Use `/v1/systemone` as the portable local endpoint.

**Emulating decisions through chat completions with logprobs is no longer the convention** for these servers, because all
of them have native endpoints. It survives only as:
- the internal mechanism of vLLM's and SGLang's `/v1/systemone` for generic chat models (label-token logprobs at the
  answer position);
- SGLang's documented do-it-yourself recipe (`/v1/score`, or a one-token regex structured output with logprobs);
- a fallback for old servers or generic OpenAI-compatible servers that lack a decision endpoint.

---

## 1. Ollama

### 1.1 Facts and sources
- Release **v0.35.0** (GitHub release page, dated "28 Sep", year not shown, 2026 implied) [PRIMARY: https://github.com/ollama/ollama/releases/tag/v0.35.0]:
  > "Ollama now supports decision models through `/v1/systemone`, based on TypeSafe's Jev API."
  > "Decision models return choices, probabilities, and scores instead of text."

  Launch models: Nimble (Bespoke Labs) and Tev1 (Together AI). Per web-search snippets of the ollama.com blog, the
  sizes are `nimble` 9B, `tev1` 4B and `tev1:0.8b` [SECONDARY; ollama.com unreachable].
- Docs source: `docs/capabilities/decision.mdx`, `docs/openapi.yaml`, `docs/cli.mdx` in github.com/ollama/ollama at
  commit `f613e3a1b1c2d2331de3c916171889c971f86ccb` (2026-12-08) [PRIMARY]. Rendered at docs.ollama.com/capabilities/decision and docs.ollama.com/api/systemone.
- Server routes (`server/routes.go`, same commit) [PRIMARY]:
  ```
  r.POST("/v1/systemone", cloudPassthroughMiddleware(cloudErrRemoteInferenceUnavailable), s.SystemOneHandler)
  ```
  **No `/api/decide` and no `/v1/decisions` route exists.** The native `/api/*` namespace has no decision endpoint.
  Answer to the question "is there also a native Ollama-flavoured endpoint?": **no**. `/api/decide` is Ollaya's, not Ollama's.
- `GET /v1/models` on Ollama is the **OpenAI** list shape (`middleware.ListMiddleware()`), not TypeSafe's
  `{"models":[{name,description,release_date}]}`. So the TypeSafe SDK's `models.list()` will not parse it [PRIMARY, inferred from code].
- Later models: Clef and Clef Flash (Cloudflare; image input; need v0.35.1+). Ollama Cloud `clef:cloud` needs v0.40.5+.
  v0.40.15 added "AutoTrust decision models" (`autotrust-jev`). Server renderers present: `tev1, clef, strands, kev, pplx, d3, autotrust-decision, d1`.
  So **pplx-decider runs in Ollama** too. Its renderer requires "their publisher system prompt in the Modelfile".
  Ollaya's README says Ollama 0.40 serves "nine decision models" [PRIMARY: routes.go; SECONDARY for the count].
- The CLI supports decisions: `ollama run nimble --ask "..." [--choice k="desc"]... [--level "..."]... [--format json] < state` [PRIMARY: docs/cli.mdx].
- The search snippet of the tev1 model page says decision models are "not in the Ollama CLI or the Ollama Python and
  JavaScript libraries yet". **That is outdated**: the CLI (`--ask`) and ollama-js 0.6.4 both support it now (see 1.5).

### 1.2 Request (`POST http://localhost:11434/v1/systemone`)
Schema `SystemOneRequest` (docs/openapi.yaml) [PRIMARY]:
- `model` (string, required, non-blank)
- `state` (required): a non-empty string, or an object or array "serialized as JSON text"
- `questions` (required): object, **1–64** entries, ordered. Each entry is one of:
  - `choice`: `{type:"choice", instructions (required), criteria: {key: string|null}}`, with 2–255 per schema. The guide
    and generic compiler say **2–26** ("criteria must contain 2–26 candidates"), and the limit is model-dependent: the
    kev renderer allows 1–255.
  - `noul`: `{type:"noul", instructions (required), criteria?: {"false"?: string, "true"?: string}}`. No other keys
    are allowed.
  - `score`: `{type:"score", instructions (required), criteria: string[] (2–10)}`
- `images` (optional): base64 strings, no URLs or data URLs. Models with audio also accept WAV here.
- `keep_alive` (optional): duration string or seconds. `0` unloads, a negative value keeps the model loaded.
- Go struct also has `runner` (string) and `videos`. Videos are rejected ("video inputs are not supported").

**Difference from Jev:** `instructions` is **required** in Ollama's schema. In TypeSafe and Ollaya it is optional.

Verbatim example (docs/capabilities/decision.mdx):
```shell
curl http://localhost:11434/v1/systemone \
  -H 'Content-Type: application/json' \
  -d '{
    "model": "nimble",
    "state": "Our checkout has returned 500 errors since 9am.",
    "questions": {
      "label": {
        "type": "choice",
        "instructions": "Which label fits this ticket?",
        "criteria": {
          "billing": "Payments and refunds",
          "bug": "Software errors",
          "account": "Login and account access"
        }
      }
    }
  }'
```
Response:
```json
{
  "model": "nimble",
  "answers": {
    "label": {
      "type": "choice",
      "choice": "bug",
      "probabilities": {"billing": 0.0125, "bug": 0.9781, "account": 0.0093},
      "confidence": 0.8906
    }
  },
  "usage": {"input_tokens": 174, "output_tokens": 1}
}
```
Multi-type example request (same doc):
```json
{
  "model": "nimble",
  "state": {"ticket": "I was charged twice. Please refund the extra payment."},
  "questions": {
    "refund": {"type": "noul", "instructions": "Is the customer requesting a refund?",
               "criteria": {"false": "No refund is requested", "true": "The customer requests a refund"}},
    "urgency": {"type": "score", "instructions": "How urgently does this ticket need a response?",
                "criteria": ["Routine: no time pressure", "Soon: a customer is inconvenienced", "Immediate: a critical service is unavailable"]}
  }
}
```
Image example answer: `"has_ollama": {"type": "noul", "noul": 0.959}`.

### 1.3 Response
`{model, answers, usage}`, plus an optional `prompt_eval_cached_count` (Go `omitempty`) [PRIMARY: decision/types.go].

Answer structs, with **field order as serialized**:
- `ChoiceAnswer{type, choice, probabilities, confidence}`
- `ScoreAnswer{type, score, legend, probabilities, confidence}`
- `NoulAnswer{type, noul}`

Notable points:
- `model` echoes the **request's** model name (`req.Model`), not a canonical resolved name.
- `usage.output_tokens` **can be non-zero**. The schema says: "Tokens generated internally for scoring, including prefix
  preparation and retries. May exceed the question count".
- Values are **not rounded** server-side, except for the kev renderer (`roundKev`). The docs examples are rounded.
- **`confidence` semantics differ by model** [PRIMARY: decision/systemone.go]:
  - default: `Concentration` = 1 − H(p)/ln N (entropy-based, and documented in the OpenAPI as "Not calibrated correctness");
  - `pplx` renderer: (p_max − 1/N)/(1 − 1/N) for choice, and a distance-based formula for score;
  - `kev`: its own `kevConfidence`.

  Ollaya claims TypeSafe's formula is (K·p_max − 1)/(K − 1), which is algebraically the same as the pplx choice
  formula. **So Ollama's default confidence is not Jev's confidence.**
- Ollaya's README describes Ollama's probabilities as "Raw softmax", against "Each author's calibration" for Ollaya and
  "TypeSafe's" for TypeSafe [PRIMARY claim in a competitor's README; treat as biased].

### 1.4 Errors, limits, streaming, auth
- Errors are plain Ollama style: `{"error": "<message>"}`, with no `code` and no `detail` [PRIMARY: routes.go and openapi `ErrorResponse`].
  Status codes on `/v1/systemone`:
  - **400**: validation, unsupported model or runner, prompt exceeds context, "System One requires a local decision model".
    **Not 422 as in Jev.**
  - 401 (cloud, may include `signin_url`)
  - 402 (cloud billing)
  - 403 (cloud disabled)
  - 404 `model '<name>' not found`
  - 413 `request body must not exceed 32 MiB`, or `text and schema must not exceed 64 KiB` (1 MiB for kev/d1 renderers)
  - 500 load, render or scoring failure

  Example 413 body: `{"error": "text and schema must not exceed 64 KiB"}`.
- Input is **never truncated**.
- **No streaming** ("Returns one JSON response; streaming, video, tools, and generation controls are not supported").
- **Auth:** "Local requests do not need an API key." Cloud (`https://ollama.com/v1/systemone`) needs `Authorization: Bearer $OLLAMA_API_KEY`.
- Through a local server, cloud is reached by a `:cloud` model suffix. Cloud limits: 64 questions; names up to 100 ASCII
  `[A-Za-z0-9_.-]`; up to 4 images, 4 MiB each, 8 MiB total; 13 MiB request; 65,536-token context.

### 1.5 Ollama JS client (`npm pack ollama`, v0.6.4, published 2026-09-29) [PRIMARY]
Extracted into `/tmp/claude-0/s/744893483563/scratchpad/dl-ollama/`. Only `.d.ts`, `.mjs` and README were read, and nothing was executed.
**Decisions are exposed**: `systemone(request: SystemOneRequest): Promise<SystemOneResponse>`. It does
`POST ${host}/v1/systemone` with the client's headers and returns `response.json()`, with no streaming.

Types (verbatim from `dist/browser.d.ts`):
```ts
type SystemOneContent = string | Record<string, unknown> | unknown[];
interface SystemOneChoiceQuestion { type: 'choice'; instructions: SystemOneContent; criteria: Record<string, string | null>; }
interface SystemOneNoulQuestion { type: 'noul'; instructions: SystemOneContent; criteria?: { false?: string; true?: string; }; }
interface SystemOneScoreQuestion { type: 'score'; instructions: SystemOneContent; criteria: string[]; }
interface SystemOneRequest { model: string; state: SystemOneContent; questions: Record<string, SystemOneQuestion>; keep_alive?: string | number; }
interface SystemOneNoulAnswer { type: 'noul'; noul: number; }
interface SystemOneChoiceAnswer { type: 'choice'; choice: string; probabilities: Record<string, number>; confidence: number; }
interface SystemOneScoreAnswer { type: 'score'; score: number; legend: Record<string, string>; probabilities: Record<string, number>; confidence: number; }
interface SystemOneUsage { input_tokens: number; output_tokens: number; }
interface SystemOneResponse { model: string; answers: Record<string, SystemOneAnswer>; usage: SystemOneUsage; }
```
Notes:
- `images` is **not** in the JS request type, although the server accepts it.
- The README says "streaming and cloud models are not supported" and "score: 2–26 descriptions". That conflicts with
  the server's 2–10, which is in OpenAPI and `decision.ValidateLimits`: "score criteria must be an array of 2–10 levels".
- The Go client has `Client.SystemOne` → `/v1/systemone`. The Python library was not checked.

---

## 2. Ollaya (open-source Rust daemon)

Sources [PRIMARY]: https://raw.githubusercontent.com/ollaya-dev/ollaya/main/README.md and
https://raw.githubusercontent.com/ollaya-dev/ollaya/main/docs/api.md. The latter is the "normative contract", and
its JSON examples are round-trip tested by `cargo test -p ollaya-api`.

The wiki URL shows the repo landing page, with no extra content. pyshine.com could not be reached. The latest version
mentioned is 0.19.0. Ollaya is "not affiliated with or endorsed by Ollama or TypeSafe".

### 2.1 Basics
- **Base URL `http://127.0.0.1:11435`** (`OLLAYA_HOST`). Docker: `-p 11435:11435`, `ghcr.io/ollaya-dev/ollaya[:cuda|:cuda12]`.
- Endpoints:
  - Jev: `POST /v1/systemone`, `POST /v1/decisions` (exact alias), `GET /v1/models` (TypeSafe `ModelMetadataList`).
  - Native: `POST /api/decide`, `GET /api/version`, `GET /api/ready`, `GET /api/tags`, `POST /api/show`, `GET /api/ps`,
    `POST /api/pull` (NDJSON), `DELETE /api/delete`, `POST /api/copy`, `POST /api/create` (NDJSON), `/api/presets*`,
    `GET /api/activity`, `GET /metrics`, `GET|HEAD /` → `Ollaya is running`.
  - Ollama text endpoints (`/api/generate`, `/api/chat`, `/api/embed`) → 404 pointing at `/api/decide`.
- "wire-identical to TypeSafe's API, as defined by the wire schema and error parsing of `typesafe-sdk` 0.7.1".
  Migration:
  ```shell
  export TYPESAFE_BASE_URL=http://localhost:11435
  export TYPESAFE_API_KEY=local           # the SDK requires a non-empty key; any value works unless OLLAYA_API_KEY is set
  export TYPESAFE_DEFAULT_MODEL=laya      # otherwise the SDK's default "jev-latest" gets 404 MODEL_NOT_FOUND
  ```
- Conventions:
  - `snake_case`; unknown request fields ignored; `null` means absent.
  - Body parsed as JSON whatever the `Content-Type`; 8 MiB maximum.
  - Probabilities, confidence, `score` and `noul` **rounded to 4 dp**.
  - Durations in **ns**.
  - Key order preserved in `questions`, `answers`, `probabilities`, `legend` and `criteria`.
  - `X-Request-Id` on every response. `/v1/*` also sends `x-typesafe-request-id`.
  - Optional request header `X-Ollaya-Timeout-Ms` sets a deadline.

### 2.2 Shared question schema (TypeSafe's)
- `model` is required.
- `state`: string | object | array (`""` allowed), at most 65,536 tokens.
- `questions`: **1–256**, optional only if the model has embedded questions.

| type | instructions | criteria | options | answer |
|---|---|---|---|---|
| `choice` | optional (string/object/array/null) | **required**: object label→description (or, as an Ollaya extension, an array of labels) | 2–255 | `choice`, `confidence`, `probabilities` |
| `score` | optional | **required** array, level 0 first | 2–10 | `score`, `confidence`, `legend`, `probabilities` |
| `noul` | optional | optional `{true?, false?}` | 2 | `noul` |

- Missing `instructions` → the question **id** is used as the instructions.
- Extensions: `"ordinal": true` on a choice (Decima models only); `"requires": [keys]` (`/api/decide` only).
- `confidence` = **(K·p_max − 1)/(K − 1)**, clamped to [0,1]. Ollaya calls this "TypeSafe's normalized top probability"
  [UNVERIFIED against TypeSafe docs; search found no published official formula].
- `noul` has no confidence.

### 2.3 `POST /v1/systemone` (also `/v1/decisions`)
Verbatim:
```shell
curl http://localhost:11435/v1/systemone \
  -H "Authorization: Bearer local" \
  -H "Content-Type: application/json" \
  -d '{
  "model": "laya",
  "state": {"subject": "Invoice", "message": "Can I get an invoice for last month?"},
  "questions": {
    "intent": {
      "type": "choice",
      "instructions": "What does the customer want?",
      "criteria": {
        "invoice": "Needs an invoice or receipt",
        "refund": "Wants money back",
        "other": "Anything else"
      }
    },
    "billing": {"type": "noul", "instructions": "Is this message about billing?"}
  }
}'
```
```json
{
  "model": "laya:en",
  "answers": {
    "intent": {
      "type": "choice",
      "choice": "invoice",
      "confidence": 0.8995,
      "probabilities": {"invoice": 0.933, "refund": 0.021, "other": 0.046}
    },
    "billing": {"type": "noul", "noul": 0.9641}
  },
  "usage": {"input_tokens": 71, "output_tokens": 0}
}
```
- The response is **exactly** `{model, answers, usage}`.
- `model` = canonical name of the model that **answered** (the router target, e.g. `laya` → `laya:en`).
- `output_tokens` is always 0.
- Field order in a choice answer is `type, choice, confidence, probabilities`. Ollama's is `type, choice, probabilities, confidence`.
- If `state` would be truncated → `422 STATE_TRUNCATED`. On `/api/decide` it is truncated instead, with `state_truncated: true`.
- Native timings are in the headers `X-Ollaya-Eval-Duration`, `X-Ollaya-Load-Duration` and `X-Ollaya-Total-Duration` (ns).

`GET /v1/models`:
```json
{"models": [{"name": "laya:en", "description": "Laya decision model for English (ModernBERT-large, 512 tokens)", "release_date": "2026-09-20"}, ...]}
```

### 2.4 Native `POST /api/decide`
The body is the `/v1/systemone` body plus:
- `preset` (string, instead of `questions`)
- `images` and `audio` (base64 or data URLs)
- `keep_alive` (Ollama semantics, default `5m`)
- `extras` (closed set `"laya"`, `"logits"`)
- `stream` (must be false: `true` → 422 `stream_unsupported`)

A request **without `state`** is a load/unload request (`keep_alive: 0` → unload).

The response is the TypeSafe response plus `routing`, `state_truncated`, `done_reason` (`decide|load|unload`), `created_at`,
`total_duration`, `load_duration` and `eval_duration` (ns). It is additive, so it parses as a `SystemOneResponse`.

Verbatim request:
```shell
curl http://localhost:11435/api/decide -d '{
  "model": "laya",
  "state": "I was charged twice for my subscription this month. Please refund the second charge.",
  "questions": {
    "department": {
      "type": "choice",
      "instructions": "Which team should handle this ticket?",
      "criteria": {
        "billing": "Payments, invoices and refunds",
        "technical": "Bugs, errors and outages",
        "account": "Login, profile and settings"
      }
    },
    "urgency": {
      "type": "score",
      "instructions": "How urgent is this ticket?",
      "criteria": ["Can wait", "Needs attention this week", "Needs attention today"]
    },
    "refund": {
      "type": "noul",
      "instructions": "The customer asks for money back.",
      "criteria": {"true": "Asks for a refund", "false": "Does not ask for a refund"}
    }
  },
  "keep_alive": "10m"
}'
```
Verbatim response:
```json
{
  "model": "laya:en",
  "answers": {
    "department": {
      "type": "choice",
      "choice": "billing",
      "confidence": 0.7781,
      "probabilities": {"billing": 0.8521, "technical": 0.0611, "account": 0.0868}
    },
    "urgency": {
      "type": "score",
      "score": 1.1982,
      "confidence": 0.3418,
      "legend": {"0": "Can wait", "1": "Needs attention this week", "2": "Needs attention today"},
      "probabilities": {"0": 0.1203, "1": 0.5612, "2": 0.3185}
    },
    "refund": {"type": "noul", "noul": 0.9127}
  },
  "usage": {"input_tokens": 118, "output_tokens": 0},
  "routing": {
    "router": "laya:latest",
    "model": "laya:en",
    "route": "english",
    "reason": "English Latin text"
  },
  "state_truncated": false,
  "done_reason": "decide",
  "created_at": "2026-09-24T09:30:12.418Z",
  "total_duration": 18734512,
  "load_duration": 0,
  "eval_duration": 16302117
}
```
- `extras: ["laya"]` adds `"laya": {"confidence": <1−H/lnK>, "act_probability": <num|null>}` to each answer.
- `extras: ["logits"]` adds `"logits": [..]` (pre-temperature, in criteria order; `[no, yes]` for noul).

### 2.5 Errors (all endpoints, `/v1/*` included)
```json
{"error": "model \"laya:xl\" not found, try pulling it first", "code": "MODEL_NOT_FOUND"}
```
- `error` is a string, for Ollama, TypeSafe-SDK and ollama-js compatibility.
- `code` is UPPER_SNAKE and an open set.
- `detail` is a FastAPI `ValidationError[]` of `{loc, msg, type, ctx?}`. It is present only for `INVALID_REQUEST`,
  `TOO_MANY_OPTIONS`, `INPUT_TOO_LONG` and `STATE_TRUNCATED`.

Verbatim 422:
```json
{
  "error": "state: Field required; questions.urgency.score.criteria: List should have at least 2 items after validation, not 1",
  "code": "INVALID_REQUEST",
  "detail": [
    {"loc": ["body", "state"], "msg": "Field required", "type": "missing"},
    {"loc": ["body", "questions", "urgency", "score", "criteria"], "msg": "List should have at least 2 items after validation, not 1", "type": "too_short", "ctx": {"field_type": "List", "min_length": 2, "actual_length": 1}}
  ]
}
```
Status codes:
- 400 `INVALID_JSON`
- 401 `UNAUTHORIZED`
- 403 `FORBIDDEN`/`READ_ONLY`
- 404 `MODEL_NOT_FOUND`/`NOT_FOUND`
- 405
- 409 `OPERATION_IN_PROGRESS`
- 413 `REQUEST_TOO_LARGE`
- **422** `INVALID_REQUEST`/`TOO_MANY_OPTIONS`/`INPUT_TOO_LONG`/`STATE_TRUNCATED`
- 500 `MODEL_LOAD_FAILED`/`INFERENCE_FAILED`/`STORAGE_ERROR`/`INTERNAL`
- 501 `UNSUPPORTED_MODEL`/`NOT_IMPLEMENTED`
- 502 `REGISTRY_ERROR`/`DIGEST_MISMATCH`
- 503 `QUEUE_FULL` (+`Retry-After: 1`)
- 504 `DEADLINE_EXCEEDED`

Streams (pull/create only) end with `{"status":"success"}` or an error line.

**Auth:** none by default, and the daemon binds loopback. With `OLLAYA_API_KEY` set, every request needs
`Authorization: Bearer <key>`, except `GET /`, `HEAD /`, `/api/ready` and CORS preflight. A 401 carries `WWW-Authenticate: Bearer`.
Without the env var, any `Authorization` header is accepted.

### 2.6 Documented differences from hosted Jev (Ollaya's own list)
- Model names are Ollaya's (set `TYPESAFE_DEFAULT_MODEL`).
- Response `model` is the checkpoint that answered.
- Missing `instructions` → the question id is used.
- 256 questions per request plus model-specific option budgets (e.g. about 125 options for `laya:en`).
- Quality differs by model.
- No implicit pull: an unknown model → 404.

---

## 3. llama.cpp (`llama-server`)
Source [PRIMARY]: https://raw.githubusercontent.com/ggml-org/llama.cpp/master/tools/server/README.md (fetched 2026-12-08),
section "POST `/v1/systemone`: TypeSafe-compatible System One API". The README says it "Follows the TypeSafe API
(https://docs.typesafe.ai/api), streaming is not supported." The secondary claim that it was added on 2026-10-02 in
build b11361 is [SECONDARY].

- Port: the README flag table says `--port PORT ... (default: 9931)`. Docker examples use 8080, and 8080 was the
  historical default. **Do not hard-code it; make it configurable.**
- Request:
  - `state`: string/object/array, or `null` for lfm2-d1 models.
  - `questions` is in Jev shape (`choice` criteria object with null allowed; `score` 2–10; `noul` optional `{true,false}`).
  - Extensions: `files` with aliases `images`/`audio`, as **data URLs**. `state` may also be chat messages with `image_url` parts.
  - `model` is not required, because the server serves its loaded model.
- Choice option limits are per model, e.g. 52 for openjev, 255 for laya/clef/pplx-decider and others.
- Response (verbatim, "values are shortened"):
```json
{
  "model": "openjev",
  "answers": {
    "route": {"type": "choice", "choice": "billing", "probabilities": {"billing": 0.9998, "shipping": 0.0001, "technical": 0.0001}, "confidence": 0.9997},
    "angry": {"type": "noul", "noul": 0.6328},
    "urgency": {"type": "score", "score": 2.0858, "legend": {"0": "can wait", "1": "this week", "2": "today", "3": "right now"}, "probabilities": {"0": 0.0023, "1": 0.116, "2": 0.6753, "3": 0.2064}, "confidence": 0.673}
  },
  "usage": {"input_tokens": 239, "output_tokens": 0}
}
```
- Errors:
  - 400 for an invalid request;
  - **501** if the model is not a decision model;
  - 501 if images are sent but not supported.

  The body is llama.cpp's OpenAI-style `{"error": {"code": <int>, "message": "...", "type": "invalid_request_error"|"not_supported_error"}}`
  [PRIMARY for the general format; not shown specifically for this endpoint].
- Discovery: `GET /v1/models` → `data[].architecture.output_modalities` includes `"decisions"` for native decision
  models (`["text","decisions"]` for dual-use models). The documented JS check:
  `model.architecture?.output_modalities?.includes("decisions") === true`.
- Auth: optional `--api-key` / `LLAMA_API_KEY` (Bearer).

## 4. LM Studio
Source [PRIMARY]: github.com/lmstudio-ai/docs at commit `8c7159be3ffe364af10aa8ae6f5a7570e9402089` (2026-10-20):
`1_developer/5_jev-compat/systemone.md`, `1_developer/3_openai-compat/decisions.md` and `1_developer/2_rest/load.md`.
- Base `http://localhost:1234`.
- **`POST /v1/systemone`**: "Jev (TypeSafe AI)-compatible". It links the llama.cpp System One docs as the reference.
  Images must be inline base64 data URLs. You must use the identifier of a **loaded decision model**.
  ```bash
  curl http://localhost:1234/v1/systemone \
    -H "Content-Type: application/json" \
    -d '{
      "model": "your-decision-model",
      "state": "I was charged twice.",
      "questions": {
        "angry": {"type": "noul", "instructions": "Is the customer angry?"}
      }
    }'
  ```
- **`POST /v1/decisions`**: the OpenAI Decisions shape ("Requires OpenAI Python 3.26.0+"):
  ```python
  client = OpenAI(base_url="http://localhost:1234/v1", api_key="lm-studio")
  decision = client.decisions.create(model="model-identifier", input="I was charged twice.",
    questions=[{"type": "predicate", "name": "angry", "instructions": "Is the customer angry?"}])
  ```
- REST `POST /api/v1/models/load` accepts decision models. The response `type` is `"llm" | "embedding" | "decision"`.
- Secondary sources mention a "v0.6.0" release note adding `/v1/systemone` [SECONDARY; the version is unverified].

## 5. vLLM
Source [PRIMARY]: github.com/vllm-project/vllm at commit `53bbcf18aba2da8d7a0853e3b1d5aae401e757a5` (2026-12-08):
`docs/models/structured_decisions_models.md`, `vllm/entrypoints/generate/structured_decisions/protocol.py` and
`vllm/entrypoints/openai/decisions/protocol.py`. A secondary source says `/v1/systemone` has been available since v0.32.0.

- Base `http://localhost:8000`. Both endpoints are on by default for generation models. Models without a read strategy → **501**.

### 5.1 `/v1/systemone`: Jev-like, with **deviations**
- Request: `model` (optional), `state` (required), `questions` (`{type, instructions, criteria}`). Extensions:
  - `instructions` (top-level context)
  - `images`/`audio`/`videos` (URLs or data URLs)
  - `chat_template_kwargs`, `joint`, `cache_salt`, `priority`, `request_id`

  **Unknown top-level fields and unknown question fields → 400** (`extra="forbid"`). That is stricter than Jev, which
  ignores extras. A TS client must not send vendor extras to vLLM.
- Limits: 64 questions; 26 choice options (labels A–Z; up to 255 for some checkpoints); 10 score levels.
  "A choice has at least one option".
- Response (verbatim):
```json
{
  "id": "decision-...",
  "object": "structured_decision",
  "created": 1790000000,
  "model": "Qwen/Qwen3-0.6B",
  "answers": {
    "team": {"type": "choice", "choice": "billing", "probabilities": {"billing": 0.97, "shipping": 0.01, "security": 0.02}, "confidence": 0.90},
    "urgent": {"type": "noul", "noul": 0.02, "probabilities": {"yes": 0.02, "no": 0.98}, "confidence": 0.95},
    "tone": {"type": "score", "score": 0.6, "legend": {"0": "calm", "1": "annoyed", "2": "furious"}, "probabilities": {"0": 0.7, "1": 0.2, "2": 0.1}, "confidence": 0.65}
  },
  "usage": {"input_tokens": 142, "output_tokens": 3},
  "diagnostics": {
    "team": {"label_mass": 0.93, "argmax_is_label": true},
    "urgent": {"label_mass": 0.98, "argmax_is_label": true},
    "tone": {"label_mass": 0.91, "argmax_is_label": true}
  }
}
```
Deviations from Jev:
- extra top-level `id`, `object`, `created`, `diagnostics` and `joint`;
- **`noul` answers carry `probabilities` `{yes,no}` and `confidence`**;
- `confidence` = "the chosen option's probability over the whole vocabulary: its share of the labels times `label_mass`".
  This is a different meaning again;
- `output_tokens` is non-zero;
- probabilities are not deterministic across batches unless `VLLM_BATCH_INVARIANT=1`.

Errors use the OpenAI shape: `{"error": {"message", "type", "param", "code": <int>}}` (`ErrorResponse`/`ErrorInfo`).

### 5.2 `/v1/decisions`: OpenAI Decisions API (text-only MVP, "follows the OpenAI OpenAPI schemas retrieved on October 7, 2026")
Request (pydantic, `extra="forbid"`):
- `model` (required)
- `input`: string, or a list of `{type:"message", role:"user", content: string | [{type:"input_text", text}]}`
- `questions`: list of 1–200 (the MVP supports 1–64). Each question has a `type` and fields:
  - `{type:"predicate", instructions, name?}`
  - `{type:"choice", instructions, name?, choices:[{value: string|bool, description?}] (2–255)}`
  - `{type:"score", instructions, name?, levels:[{label, description?}] (2–10)}`
- `safety_identifier?`, `joint?`, `cache_salt?`

Response:
- `{model, answers: [...] (array, in question order), usage}`
- answer shapes:
  - `{type:"predicate", name, probability}`
  - `{type:"choice", name, choice, probabilities:[{value, probability}], confidence}`
  - `{type:"score", name, score, probabilities:[{value:int, label, probability}], confidence}`
- `usage`: `{input_tokens, input_tokens_details:{cached_tokens, cache_write_tokens}, output_tokens, output_tokens_details:{reasoning_tokens}, total_tokens}`

No streaming and no images.

## 6. SGLang
Source [PRIMARY]: github.com/sgl-project/sglang at commit `21c8ebd146f64268934f073dc3440db7e080f431` (2026-12-08):
`docs/docs/supported-models/decision_models.mdx` and the cookbooks for PPLX-Decider, Clef, Kev and Nemotron-3.5-Decision.
- Base `http://127.0.0.1:30000`.
- **`/v1/systemone`**: "System One compatible API ... the official TypeSafe SDKs get decisions by pointing their base URL at the server".
  - Any `model` name is accepted, including `jev-latest`, and the response `model` is the served model.
  - `noul` → probability of yes.
  - `confidence` "follows the formulas TypeSafe publishes for its adapter", computed over renormalized labels.
  - Generic models add `x_label_mass` to each answer.
  - Choice takes 1–255 options and score 1–10 levels.
  - Unknown top-level fields are ignored, but unknown question keys are refused.
  - `images` extension.
  - **Invalid → 422 with location; other refusals → 400.**
  - `GET /v1/models` stays OpenAI-format, and **no request-id header** is sent (so the SDK's `request_id` and `models.list()` don't work).
  - Values are unrounded, e.g. `'confidence': 0.9977658531751561`.
  - Decision checkpoints (PPLX-Decider-v1/v1.1-27B, Clef, Kev, Nemotron Decision) are served **only** via `/v1/systemone`.
    Nemotron is also served via `/v1/decisions`.
- **`/v1/decisions`** is an SGLang extension, explicitly "not part of the OpenAI API". Its shape differs from both
  OpenAI's and Jev's:
  ```json
  {"input": "...", "questions": [
     {"id": "team", "type": "choice", "question": "Which team should handle this ticket?",
      "options": [{"name": "billing", "description": "..."}]},
     {"id": "frustration", "type": "score", "question": "...", "levels": ["Calm", "Frustrated but civil", "Very angry"]},
     {"id": "urgent", "type": "yes_no", "question": "The customer needs an answer today."}]}
  ```
  - Other request fields: `temperature`, `chat_template_kwargs`, `prompt_format_version`, `read_kwargs`, `return_prompt_token_ids`, optional `model`.
  - Response: `object:"decisions"`, `model`, `prompt_format_version`, `answers` keyed by id (`type`, `probabilities`, `choice`|`score`, `label_mass`), `usage:{prompt_tokens, completion_tokens:0}`.
  - Errors: 400.

## 7. pplx-decider (Perplexity)
- **Hosted:** `POST https://api.perplexity.ai/v1/decisions`, Bearer auth, SDK `client.decisions.create(...)`, models
  such as `pplx-decider-latest`, `pplx-decider-v1.2`/`v1.3`, `pplx-decider-v1-27b` and flash variants [SECONDARY:
  search snippets of docs.perplexity.ai, which was unreachable].
  - Bifrost PR #8354 (github.com/maximhq/bifrost/pull/8354, read via WebFetch): "Perplexity uses Typesafe's systemone
    request and response shapes". That means `state` plus a keyed `questions` map, at path `/v1/decisions`.
  - Differences per that PR: the response body has **no `id`** and the id comes from the `x-request-id` header; images
    go into the `state` array as `{"type":"image_url","image_url":{...}}`; score accepts 1–10 levels (Jev 2–10).
  - v1.3 adds a **`locate`** question type returning character spans `{text,start,end,score}` (Bifrost PR #10042).
    The array-with-`name` shape shown there may be Bifrost's normalized format, not Perplexity's [UNVERIFIED].
  - There is also a `mode: "web_grounding"` option.
- **License/date:** Apache-2.0 open weights (27B; SGLang cookbook [PRIMARY]: "fine-tuned from Qwen3.8-27B under the
  Apache-2.0 license"). Launch date of about 2026-10-01 is [SECONDARY]; sources disagree between Oct 1 and Oct 3.
- **Local serving:**
  - SGLang `/v1/systemone` [PRIMARY]: v1/v1.1-27B, with refusal on `/v1/decisions`.
  - llama.cpp `/v1/systemone` [PRIMARY]: `pplx-decider` in the model lists.
  - Ollama `/v1/systemone` [PRIMARY]: `pplx` renderer, needs the publisher system prompt in the Modelfile.
  - Ollaya [PRIMARY]: `pplx-decider` = pplx-decider-flash v1.2 4B.
  - **Perplexity "Decider for Mac"** (about 2026-10-22) [SECONDARY]: local server at **`http://127.0.0.1:8080/v1/decisions`**
    (configurable port), no key, "same format as Perplexity's hosted API", runs the 4B flash v1.2 model.
- **Conclusion:** the pplx flavour is the Jev body at the `/v1/decisions` path with small extensions. Locally, every
  open server runs pplx weights behind `/v1/systemone`.

## 8. Landscape and "de facto standard"
- The New Stack (https://thenewstack.io/decision-models-system-one/) [SECONDARY, snippet only]: AWS, Upstage and Ollama
  "agree on a decision-model API", TypeSafe's System One. "TypeSafe's SDKs work against any server implementing the
  System One API once you change the base URL." OpenAI "hasn't signed on" and has a separate Decisions API ("limited
  preview, no published schema").
  **Conflict:** vLLM and LM Studio docs (PRIMARY) implement OpenAI's `/v1/decisions` against published OpenAI OpenAPI
  schemas (retrieved 2026-10-07) and OpenAI Python ≥3.26.0. The New Stack piece probably predates that publication.
- Spring AI docs: "System One is the POST /v1/systemone protocol of the Jev decision models of TypeSafe". They warn that
  thresholds don't transfer across backends [SECONDARY snippet].
- Gateways also speak `/v1/systemone`: LiteLLM `systemone_format`, OpenRouter, Bifrost [SECONDARY].
- HackerNoon's "20 best open-source decision models": the article content could not be read. The snippet mentions a
  community leaderboard with more than 160 entries. Ollaya's catalogue alone lists about 30 model families.
- **Verdict:** `/v1/systemone` with TypeSafe's body is the de facto local standard; all 6 local servers surveyed implement it.
  OpenAI's `/v1/decisions` is the second flavour, implemented locally by vLLM and LM Studio.

## 9. Cross-server differences that matter for a TS client

| Aspect | Hosted Jev (TypeSafe), per Ollaya and secondary sources | Ollama | Ollaya `/v1` | llama.cpp | vLLM `/v1/systemone` | SGLang `/v1/systemone` |
|---|---|---|---|---|---|---|
| Base | `https://api.typesafe.ai` [SECONDARY] | :11434 | :11435 | :9931 (or :8080) | :8000 | :30000 |
| Auth | Bearer required | none | none (opt. key) | opt. `--api-key` | opt. | opt. |
| `instructions` | optional | **required** | optional (id used) | required (doc) | optional (default "") | optional |
| unknown fields | ignored | ignored (Go) | ignored | ? | **400** | top-level ignored, in-question 400 |
| questions max | unpublished | 64 | 256 | ? | 64 | ? |
| choice options | 2–255 (per Ollaya) | 2–26 typical (model-dep., ≤255) | 2–255 (model budget) | model-dep. (52/255/2) | 1–26 (≤255 some) | 1–255 |
| noul answer | `{type,noul}` | same | same | same | **+probabilities,+confidence** | same |
| confidence | (K·pmax−1)/(K−1) [per Ollaya, unverified] | 1−H/lnN (default), varies by renderer | (K·pmax−1)/(K−1) | "0 = uniform" (unspecified) | label share × label_mass | "TypeSafe's formulas" |
| rounding | 4 dp (per Ollaya) | none | 4 dp | ? | none | none |
| `model` in resp. | may differ from alias | echo of request | answering checkpoint | loaded model | served model | served model |
| extra resp. fields | none | `prompt_eval_cached_count?` | none (headers carry timings) | none | `id,object,created,diagnostics,joint` | `x_label_mass` per answer |
| validation status | 422 (FastAPI `detail`) | **400** `{"error":str}` | 422 `{error,code,detail}` | 400 `{"error":{code,message,type}}` | 400 OpenAI `{"error":{...}}` | 422/400 |
| non-decision model | — | 400 | 501 `UNSUPPORTED_MODEL` | **501** | **501** | 400 |
| request-id header | `x-typesafe-request-id` | no | yes (+`X-Request-Id`) | ? | ? | **no** |
| `GET /v1/models` | `{"models":[{name,description,release_date}]}` | OpenAI list | TypeSafe list | OpenAI list + `architecture.output_modalities` | OpenAI list | OpenAI list |
| streaming | no | no | no (422 if true) | no | no | no |
| images | no (in `/v1`) | `images` base64 | no on `/v1` (`/api/decide` only) | `files`/`images` data URLs | `images` URLs/data URLs | `images` |

Client recommendations, derived from the above:
1. Treat `/v1/systemone` with the Jev body as the canonical local transport. Default to sending only
   `model`, `state` and `questions`, with `type`, `instructions` and `criteria` per question. Always send `instructions`
   (Ollama requires it, and vLLM forbids unknown keys).
2. Parse answers permissively:
   - discriminate on `answer.type` (every server sends it);
   - ignore unknown fields;
   - accept noul answers with optional `probabilities` and `confidence`;
   - accept `usage.output_tokens > 0`.
3. Don't compare `confidence` across backends. Optionally recompute a uniform confidence from `probabilities` on the client.
4. Error parsing must handle three shapes:
   - `{"error": "string"}` (Ollama), optionally with `code`/`detail` (Ollaya);
   - `{"error": {"message", "type", "code", "param"?}}` (llama.cpp, vLLM);
   - FastAPI `{"detail": [...]}` (TypeSafe 422, and probably SGLang 422).
5. Per-server base URLs and ports are configurable presets (11434, 11435, 9931 or 8080, 1234, 8000, 30000), with an optional Bearer key.
6. Optional second adapter for OpenAI-shaped `/v1/decisions` (vLLM, LM Studio). Never assume a `/v1/decisions` body
   shape without knowing the server, because Ollaya, Perplexity, SGLang and OpenAI all differ.
7. Capability discovery is server-specific:
   - llama.cpp: `architecture.output_modalities` includes `"decisions"`;
   - LM Studio: load `type: "decision"`;
   - Ollama: `capabilities` includes `"decision"`, inferred from the `/api/create` docs;
   - Ollaya: `/v1/models` lists only decision models;
   - vLLM/SGLang: no discovery; expect 501/400 at call time.

## 10. Source list
Primary:
- https://github.com/ollama/ollama/releases/tag/v0.35.0
- https://github.com/ollama/ollama/releases (v0.40.15: AutoTrust)
- github.com/ollama/ollama @ f613e3a (2026-12-08): docs/capabilities/decision.mdx, docs/openapi.yaml (`/v1/systemone`, `SystemOne*` schemas), docs/cli.mdx, docs/api.md, api/types.go, api/client.go, server/routes.go (`SystemOneHandler`), decision/systemone.go, decision/types.go
- npm `ollama@0.6.4` (2026-09-29): dist/browser.d.ts, dist/browser.mjs, README.md
- https://raw.githubusercontent.com/ollaya-dev/ollaya/main/README.md
- https://raw.githubusercontent.com/ollaya-dev/ollaya/main/docs/api.md
- https://github.com/ollaya-dev/ollaya/wiki (landing content only)
- https://raw.githubusercontent.com/ggml-org/llama.cpp/master/tools/server/README.md
- github.com/lmstudio-ai/docs @ 8c7159b: 1_developer/5_jev-compat/systemone.md, 1_developer/3_openai-compat/decisions.md, 1_developer/2_rest/load.md
- github.com/vllm-project/vllm @ 53bbcf1: docs/models/structured_decisions_models.md, docs/serving/online_serving/README.md, vllm/entrypoints/generate/structured_decisions/protocol.py, vllm/entrypoints/openai/decisions/protocol.py, vllm/entrypoints/serve/engine/protocol.py
- github.com/sgl-project/sglang @ 21c8ebd: docs/docs/supported-models/decision_models.mdx, docs/cookbook/autoregressive/Perplexity/PPLX-Decider-v1.1-27B.mdx
- https://github.com/maximhq/bifrost/pull/8354, https://github.com/maximhq/bifrost/pull/10042 (gateway PRs describing Perplexity's wire format; second-hand for Perplexity)

Secondary (search snippets only; pages unreachable or not fetched):
- https://ollama.com/blog/ollama-now-supports-decision-models (also /blog/decision-models), https://ollama.com/library/tev1:latest
- https://alternativeto.net/news/2026/9/ollama-introduces-support-for-jev-style-decision-models-for-local-ai-processing/
- https://towardsdatascience.com/how-to-check-local-llm-output-with-ollama-gemma-4-and-nimble (not reachable; no content obtained)
- https://pyshine.com/Ollaya-Run-Open-Decision-Models-Locally/ (not reachable; no content obtained)
- https://thenewstack.io/decision-models-system-one/
- https://hackernoon.com/20-best-open-source-ai-decision-models-you-can-run-locally-in-2026
- https://docs.perplexity.ai/docs/decisions/quickstart, https://fourweekmba.com/ai-perplexitys-decision-model-runs-free-on-a-mac-no-api-key/, https://pasqualepillitteri.it/en/news/26892/perplexity-decider-for-mac-local-decision-model
- https://docs.getbifrost.ai/providers/supported-providers/vllm, https://discuss.vllm.ai/t/v1-systemone-with-cloudflare-clef-flash-not-working-on-v0-32-0/3067
- https://completeaitraining.com/news/llamacpp-adds-local-decision-model-inference-through-a/, https://rohitai.com/blog/llama-cpp-systemone-local-decision-model-serving
- https://tech-insider.org (LM Studio v0.6.0 claim)
- https://docs.spring.io/spring-ai/reference/api/decision/systemone-decision.html, https://docs.litellm.ai/docs/decisions/systemone_format
- https://www.datacamp.com/tutorial/jev-api-tutorial (hosted base URL `https://api.typesafe.ai/v1/systemone`)
