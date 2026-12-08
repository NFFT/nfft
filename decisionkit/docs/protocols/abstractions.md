# How multi-provider libraries normalize decision-model APIs (as of 2026-12-08)

Scope: System One (`POST /v1/systemone`; TypeSafe Jev, Ollama, Telnyx, Upstage Solar Decide, etc.), Gemini Decisions
(`gemini-decision-1`), and OpenAI Decisions (`gpt-6-luna`), as seen through Vercel AI SDK, Pydantic AI, LiteLLM and
TypeSafe's own TS SDK.

## 0. Method and source reliability

**Network constraint.** In this session `docs.litellm.ai`, `pydantic.dev` and `developers.telnyx.com` did not resolve
(blocked by the session's network allowlist). Per the session rules I stopped trying more hosts after that, so these
pages were **not fetched**: the LiteLLM docs, the Pydantic AI docs, the Telnyx reference,
`vercel.com/ai-gateway/models/gemini-decision-1.md`, and the four comparison articles (firecrawl, stack-archive,
thenewstack, towardsai). To fetch them, add those hosts to the session's allowed network domains.

**What I used instead. These sources are stronger than the docs: the libraries' published code.** Package registries
were reachable, so I downloaded the packages and read their sources and type declarations. I did not run any of the
downloaded code.

| Library | Artifact read | Version |
|---|---|---|
| Vercel AI SDK core | npm `ai` (`dist/index.d.ts`, `dist/index.js` → `src/decide/*`) | 7.1.2 |
| AI SDK spec | npm `@ai-sdk/provider` (`DecisionModelV4*`) | 4.0.40 |
| AI SDK Google | npm `@ai-sdk/google` (`src/google-decision-model.ts`, `google-decision-api.ts`) | 4.0.134 |
| AI SDK OpenAI | npm `@ai-sdk/openai` (`src/openai-decision-model.ts`) | 4.0.131 |
| AI SDK Gateway | npm `@ai-sdk/gateway` (`gateway-decision-model.ts`, conditional fallbacks) | 4.0.164 |
| TypeSafe official TS SDK | npm `@typesafe-ai/sdk` (`index.d.mts`, `index.mjs`, README) | 0.7.0 |
| Pydantic AI | PyPI `pydantic-ai-slim` (`models/decision.py`, `system_one.py`, `openai_decisions.py`, `google_decisions.py`, `typesafe.py`, `cloudflare_decisions.py`, `profiles/decision.py`, `profiles/typesafe.py`, `providers/system_one.py`, `fallback.py`) | 2.79.0 |
| LiteLLM | PyPI `litellm` (`types/decisions.py`, `llms/base_llm/decisions/transformation.py`, `llms/{gemini,openai,ollama,typesafe}/decisions/transformation.py`, `decisions/call.py`, `systemone/main.py`, router) | 1.112.3 |

Web search snippets (secondary, lower confidence) are marked **[search]**. Anything inferred from client code and not
from a provider's own spec is marked **[client-derived]**. Conflicts are marked **[CONFLICT]**, and unverified claims
**[UNVERIFIED]**.

---

## 1. The System One request/response schema

No library publishes the System One spec. Below is the schema as reconstructed from the official
`@typesafe-ai/sdk@0.7.0` types and client code (the most authoritative source available), cross-checked against the
Pydantic AI `SystemOneModel` and LiteLLM `DecisionsRequestBody`/`DecisionsResponse` pydantic models.

### 1.1 Transport

- `POST {base}/v1/systemone`. TypeSafe default base: `https://api.typesafe.ai`. Pydantic AI accepts a base with or
  without a trailing `/v1`, and LiteLLM strips a `/v1` suffix before appending `/v1/systemone`.
- `GET {base}/v1/models` returns `{ "models": [ { "name", "description", "release_date" } ] }` (TypeSafe SDK).
- Auth is `Authorization: Bearer <key>`. Ollama needs no key; its default base is `http://localhost:11434` (LiteLLM
  `OllamaDecisionsConfig`, `api_key_required = False`).
- `Content-Type: application/json`. When images are sent through `assets`, the body is `multipart/form-data` (see 1.5).
- Optional `Content-Encoding: zstd`: the TypeSafe SDK compresses bodies of 1 KiB or more, and says some
  "System One-compatible" servers may not accept it.
- Response header `x-typesafe-request-id`, which LiteLLM and Pydantic surface as `provider_response_id`.
- Retry hints: `Retry-After` and `retry-after-ms`. The SDK retries on 408, 429 and 5xx by default (`maxRetries` 2,
  backoff 500 ms to 5 s, jitter 0.25, max honoured retry-after 60 s, timeout 10 s per attempt).
- Opt-in headers (TypeSafe-specific): `TypeSafe-Danger-Zone-Images: true` enables images (experimental), and
  `TypeSafe-Danger-Zone-Long-Context: true` raises the limits from 65,536 request / 32,768 question tokens to 262,144
  (LiteLLM `TypeSafeDecisionsConfig.get_input_limits`) **[client-derived]**.

### 1.2 Request body (JSON)

```jsonc
{
  "model": "jev-latest",            // TypeSafe aliases: jev-latest, jev-preview; versioned e.g. jev-1.13.0
  "state": <ContentValue>,          // required, non-null: string | number | bool | object | array (JSON)
  "questions": {                    // required, non-empty map; key = question name, echoed as answer key
    "<name>": <Question>
  },
  "assets": { "<reference>": <Asset> }   // optional (TypeSafe images; see 1.5)
  // "temperature": number          // sent only by Pydantic's generic SystemOneModel; not in TypeSafe SDK types
  // Extra properties are forwarded verbatim by the TS SDK ("Additional properties ... are forwarded").
}
```

The TypeSafe SDK does not send `max_output_tokens`, `reasoning` or any other sampling setting.

Question types. Note the wire name for yes/no is **`noul`**, not `yesno` or `boolean`:

```jsonc
// yes/no
{ "type": "noul",
  "instructions": <EntryType>?,                 // text | JSON object | array | null; optional
  "criteria": { "true": <EntryType>?, "false": <EntryType>? } | null }   // optional
// rule: instructions OR at least one non-null criteria description is required

// pick-one
{ "type": "choice",
  "instructions": <EntryType>?,                 // optional / null
  "criteria": { "<label>": <EntryType|null>, ... } }   // non-empty map; null = undescribed label

// rubric
{ "type": "score",
  "instructions": <EntryType>?,
  "criteria": [ <EntryType|null>, <EntryType|null>, ... ] }  // >= 2 entries, index = score level from 0

// localization (TypeSafe jev-preview only, image required)
{ "type": "box", "instructions": <EntryType>? }
```

`EntryType` is text, an asset, a JSON object or array, or null. Instructions and criteria can be structured JSON, not
just strings. Every adapter that targets Gemini or OpenAI flattens them with `JSON.stringify` / `json.dumps`.

### 1.3 Response body

```jsonc
{
  "model": "jev-1.14.0",                 // resolved model (alias resolved)
  "answers": {
    "<name>": { "type": "noul", "noul": 0.93 },                         // P(yes), 0..1
    "<name>": { "type": "choice", "choice": "billing", "confidence": 0.71,
                "probabilities": { "billing": 0.86, "technical": 0.09, "other": 0.05 } },
    "<name>": { "type": "score", "score": 1.37, "confidence": 0.55,
                "legend": { "0": "none", "1": "cosmetic", "2": "unusable" },
                "probabilities": { "0": 0.08, "1": 0.47, "2": 0.45 } },
    "<name>": { "type": "box", "box": { "top": 0.1, "bottom": 0.4, "left": 0.2, "right": 0.6 },
                "confidence": 0.8 | null }
  },
  "usage": { "input_tokens": 123 | null, "output_tokens": 4 | null }
}
```

- `noul` has **no** confidence field in System One. Gemini adds an optional one (see section 2).
- `score` is the expected value Σ i·p_i, so it can fall between levels. It lies in `[0, n-1]`. `probabilities` and
  `legend` are keyed by the level index as a string ("0", "1", …). `legend` echoes the rubric descriptions. LiteLLM
  normalizes a `legend` that some servers return as a **list** into a dict **[client-derived]**.
- `confidence` is required on choice and score in the TypeSafe SDK types and in LiteLLM's validator, which rejects a
  choice or score answer without confidence unless a provider sets `confidence_optional`. **[search]** says confidence
  is "normalized entropy, not a probability of being correct", and the Ollama docs call it uncalibrated: "peakedness,
  not correctness".
- Rounding: Pydantic notes "Jev rounds what it sends to two decimals". Validators therefore allow half a unit per
  value (see 3.4).
- System One has **no refusal answer type**. In LiteLLM's IR a missing answer key is treated as a refusal, and when
  LiteLLM converts back to System One shape it **drops** refused questions from `answers`.

### 1.4 Limits (System One / Jev)

| Limit | Value | Source |
|---|---|---|
| Choice options | ≤ 255 (256th → 400) | Pydantic `_JEV_MAX_CHOICE_OPTIONS`, citing docs.typesafe.ai/model-jaggedness/jev-1.13 |
| Choice options min | ≥ 1 label (TS SDK: "at least one label is required") | TS SDK; LiteLLM `min_length=1` |
| Score levels | ≥ 2 (TS SDK validates), ≤ 10 (11th → 400) | TS SDK; Pydantic `_JEV_MAX_SCORE_LEVELS`, citing docs.typesafe.ai/primitives/score; LiteLLM `max_length=10` |
| Context | 32k tokens state + longest question; 64k state + all questions (jev-1.13) | Pydantic `profiles/typesafe.py` comment; LiteLLM 65,536 / 32,768, or 262,144 with the long-context header |
| Images | PNG/JPEG only (WebP/GIF → `BadRequestError`), opt-in header | TS SDK README |
| Questions per request | **not documented** in any source read; LiteLLM's 128 cap applies only to its OpenAI-format endpoint | **[UNVERIFIED]** |
| Upstage Solar Decide choices | "capped at 26 letter options", 512K context, beta | **[search] [UNVERIFIED]** |

**[CONFLICT] on score minimum.** The TS SDK requires ≥ 2 levels. LiteLLM's System One `ScoreQuestion` allows
`min_length=1`. The AI SDK spec allows "at least one ordered level … providers may require more".

**[CONFLICT] on instructions.** The TypeSafe SDK treats `instructions` as optional. Pydantic's generic
`SystemOneModel` sets `requires_instructions = True` and comments "The API's schema requires `instructions` on every
question". This may hold for non-TypeSafe System One servers (Ollama, CLM, Laya). It is safest to always send
instructions.

### 1.5 Images and assets

Encodings differ between clients (all **[client-derived]**):

1. **TS SDK, multipart.** Part `request` (application/json) holds the payload, with
   `assets: { "<ref>": { "type": "image", "part": "asset-0" } }`. The image bytes follow in part `asset-0` (with
   filename). References are matched literally inside strings in `state`, `instructions` and `criteria`. Each image is
   sent once.
2. **LiteLLM, JSON.** `assets: { "<ref>": { "type": "image", "format": "png"|"jpg"|"jpeg", "data_base64": "..." } }`,
   with references up to 1024 bytes. LiteLLM also has a non-TypeSafe System One field `images: [dataURL | http URL |
   {content_type, base64}]`, plus `audio` (≤ 4) and `videos` (≤ 2) for "Clef-omni only". These are LiteLLM or
   provider extensions, not the TypeSafe contract.
3. **Pydantic.** `SystemOneModel` and `TypeSafeModel` raise `UserError` on any image: "System One does not support
   image input". Pydantic treats image input as non-portable for System One.

### 1.6 Errors

The error body shape is **not documented** anywhere I could read. The official SDK's `extractMessage` tolerates all of
these: `"string"`, `{ "error": "msg" }`, `{ "error": { "message": "msg" } }`, `{ "message": "msg" }`,
`{ "detail": "msg" }`, `{ "detail": { "message": "msg" } }`, and FastAPI-style
`{ "detail": [ { "loc": [...], "msg": "...", "type": "..." } ] }`. That last form suggests 422 validation errors come
from FastAPI/pydantic **[client-derived]**. Status mapping: 400 BadRequest, 401 Authentication, 403 PermissionDenied,
404 NotFound, 422 UnprocessableEntity, 429 RateLimit (`retryAfterMs`), 5xx InternalServer. The SDK also rejects locally
before sending: null state, empty questions, score criteria not a list of ≥ 2, empty choice map, a noul with neither
instructions nor a described outcome, and asset references that are unknown or unused.

### 1.7 Telnyx and other System One implementers

From **[search]** snippets only; the Telnyx page was not fetchable:

- Telnyx is a "TypeSafe-compatible" beta that supports a **subset** of the format. Its `model` accepts only
  `telnyx/decision-flash` (the default) or `telnyx/decision-pro`. The base URL for the TypeSafe Python SDK is
  `https://api.telnyx.com/v2/ai/typesafe`. Telnyx says "Scores describe relative preference, not calibrated
  correctness." The response holds the answers, the chosen model alias, and token usage. **[UNVERIFIED]**
- Ollama added `/v1/systemone` in version 0.35, "based on TypeSafe's Jev API". Databricks, OpenRouter and LangSmith
  gateways also expose the format. **[search]**
- The LiteLLM providers that pass System One through (base config `path="/v1/systemone"`, request built by
  `ir_to_systemone_request`) are: ollama, laya, perplexity, eu_jev, fireworks_ai, bespoke, lm_studio, hosted_vllm,
  openrouter, empiriolabs, typesafe, databricks and others. Perplexity's `pplx-decider-*` also appears on the AI
  Gateway.

---

## 2. Field mapping: System One ↔ Gemini Decisions ↔ OpenAI Decisions

Sources: `@ai-sdk/google`, `@ai-sdk/openai`, Pydantic `google_decisions.py` and `openai_decisions.py`, LiteLLM
`gemini/…` and `openai/…` transformations. Where they disagree, the table notes it.

### 2.1 Endpoint, auth, envelope

| Aspect | System One | Gemini Decisions | OpenAI Decisions |
|---|---|---|---|
| Endpoint | `POST /v1/systemone` | `POST https://generativelanguage.googleapis.com/v1beta/decisions` | `POST https://api.openai.com/v1/decisions` |
| Auth | `Authorization: Bearer` | `x-goog-api-key` (LiteLLM) or google-genai client creds | `Authorization: Bearer` |
| Model field | `model` | `model` (`gemini-decision-1`) | `model` (`gpt-6-luna`; Vercel gateway id `openai/gpt-6-luna-decisions`) |
| Input field | `state` (any JSON) | `input`: string or `[ {type:"text",text} \| {type:"image"\|"audio"\|"video"\|"document", mime_type, data\|uri, resolution?} ]` | `input`: string or `[ {role:"user"\|"developer"\|"system", type?:"message", content: string \| [input_text\|input_image\|input_json]} ]` |
| Questions container | **map** `{name: q}` | **map** `{id: q}`; ids must match `[A-Za-z0-9_-]` (Pydantic renames to `q0…`) | **ordered array** `[ {type, name, …} ]`; answers carry `name` |
| Answers container | map by name | map by id | **array**, in question order, each with `name` (may be `null` on refusal) |
| Response model echo | `model` | **none** (no model and no id in body) | `model` |
| Request id | `x-typesafe-request-id` header | none | OpenAI request-id header |

### 2.2 Questions

| Concept | System One | Gemini | OpenAI |
|---|---|---|---|
| yes/no type name | `noul` | `noul` | `predicate` |
| yes/no criteria | `criteria: {true, false}` (JSON values) | `criteria: {true_description, false_description}` (strings) | **no field**. Adapters fold it into `instructions`: AI SDK appends `"Criteria for true:\n…"` / `"Criteria for false:\n…"`; LiteLLM appends `"Answer true when: …"`; Pydantic merges into a JSON object `{question, yes, no}` |
| choice | `criteria: {label: desc\|null}` | `criteria: {label: string\|null}` (LiteLLM sends `""` for null) | `choices: [ {value: string\|bool, description?} ]` (values unique) |
| choice size | 1..255 | 2..255 | 2..255 |
| score | `criteria: [desc, …]` (index = level) | `criteria: [string, …]`, **non-empty strings** (AI SDK enforces) | `levels: [ {label, description?} ]` |
| score size | 2..10 (Jev) | 2..255 | 2..10 |
| score level mapping | — | — | AI SDK and Pydantic: `label=String(index)`, `description=criterion`. **LiteLLM: `label=criterion text`, no description** **[CONFLICT]** |
| instructions | optional (TS SDK) / required (Pydantic generic) | **required, non-empty** (AI SDK throws; Pydantic sends `"Which of these applies?"`; LiteLLM injects per-type defaults) | required string (Pydantic sends `""`; LiteLLM injects defaults such as `"Is this true of the input?"`, `"Which choice best fits the input?"`, `"Which level best fits the input?"`) |
| instructions type | text or JSON | text (JSON stringified) | text (JSON stringified) |
| box | `box` (jev-preview, images) | **unsupported** (all three libs reject) | `box` exists in LiteLLM's OpenAI types; AI SDK marks `box: false` for luna **[CONFLICT/UNVERIFIED]** |
| max questions | undocumented | **1000** (Pydantic, citing aistudio docs; also **[search]**) | **200** (Pydantic, citing openai-openapi `DecisionRequest.questions.maxItems`) vs **128** (LiteLLM `MAX_DECISION_QUESTIONS`) **[CONFLICT]** |

### 2.3 Answers

| Concept | System One | Gemini | OpenAI |
|---|---|---|---|
| yes/no | `{type:"noul", noul:p}` | `{type:"noul", noul:p, confidence?}` | `{type:"predicate", name, probability:p}` |
| choice | `{choice, confidence, probabilities:{label:p}}` | same shape, `confidence` nullable | `{name, choice: string\|bool, confidence?, probabilities:[{value, probability}]}` (array; duplicates → invalid) |
| score | `{score, confidence, legend:{i:desc}, probabilities:{"i":p}}` | same shape; `legend` optional, `confidence` nullable | `{name, score, confidence?, probabilities:[{value:int, label, probability}]}` |
| refusal | none (missing key) | `prompt_feedback.block_reason` / `block_reason_message` → AI SDK marks **every** answer a refusal | `{type:"refusal", name: string\|null}` per question |
| numeric precision | 2 decimals (Jev) | **unrounded** float64 (Pydantic: "sums to one within ~1e-15") | AI SDK declares `rounding: {probabilityDecimals: 2, scoreDecimals: 2}` |
| usage | `{input_tokens, output_tokens}` (nullable) | `{total_input_tokens, total_output_tokens, total_tokens, input_tokens_by_modality:[{modality, tokens}]}` | `{input_tokens, input_tokens_details:{cached_tokens, cache_write_tokens, cache_write_tokens_details?{ttl_30m_tokens, ttl_12h_tokens}}, output_tokens, output_tokens_details:{reasoning_tokens}, total_tokens}` |

Key observation: **a Gemini answer is shape-compatible with a System One answer.** LiteLLM parses Gemini responses with
its System One parser (`parse_systemone_response`) after renaming the usage fields. Gemini's *request* differs from
System One in three ways: `input` instead of `state`, `true_description`/`false_description`, and string-only text.
OpenAI's request and answer shapes are both different.

### 2.4 Inputs and multimodality

| | System One (Jev) | Gemini | OpenAI |
|---|---|---|---|
| Text | `state` any JSON | `text` parts (JSON → stringified) | `input_text`; also native **`input_json`** `{data: object \| object[]}` (AI SDK limits: depth ≤ 32, ≤ 10,000 values, ≤ 256 KiB; else falls back to text) **[client-derived]** |
| Images | PNG/JPEG, experimental header, assets | `image` part, base64 `data` or `uri`; LiteLLM caps 16 images / 20 MiB total; Pydantic forwards `resolution` | `input_image` with `image_url` (data URL; AI SDK sends inline only: png/jpeg/webp/gif) + `detail`; **≤ 128 images** (Pydantic) |
| Audio/video/PDF | no | AI SDK maps `image/*`, `audio/*`, `video/*`, `application/pdf` → `document`; Pydantic sends images only **[CONFLICT on scope]** | no (LiteLLM rejects audio/video) |
| Conversation | no (Pydantic flattens history into state) | no turns ("state already holds the conversation", Pydantic) | yes: Responses-style items incl. `function_call`/`function_call_output`; `developer`/`system` text-only messages (Pydantic cites pydantic-ai issue 10950 confirmation) |
| Extra options | `temperature` (Pydantic generic only) | none ("Google decision models do not support provider-specific options", AI SDK) | `safety_identifier` (≤ 128 chars), `prompt_cache_key`, `prompt_cache_options {mode: implicit\|explicit, ttl: 30m\|12h}`, per-part `prompt_cache_breakpoint` |
| `max_output_tokens` / reasoning | no | no (AI SDK warns `unsupported`) | no (AI SDK: luna `reasoning:false, maxOutputTokens:false`) |

---

## 3. Design lessons from each library

### 3.1 Vercel AI SDK (`ai@7.1.2`): `experimental_decide`, alias `decide`, formerly `experimental_evaluate`

The API surface was renamed from "evaluation" to "decision". `Experimental_EvaluationModelV4`, `doEvaluate` and
`evaluationModel()` remain as deprecated aliases.

**Normalized model (spec `DecisionModelV4`, experimental, "may change in patch releases"):**

```ts
type DecisionModelV4 = {
  specificationVersion: 'v4'; provider: string; modelId: string;
  supportedQuestionTypes: ('choice'|'score'|'box'|'boolean')[];   // checked BEFORE any I/O
  doDecide(options: { state: StatePart[]; questions: Record<string, Question>;
                      maxOutputTokens?; reasoning?; abortSignal?; headers?; providerOptions? })
    : PromiseLike<{ answers: Record<string, Answer>; rounding?: {probabilityDecimals?, scoreDecimals?};
                    usage?: {inputTokens?, outputTokens?}; warnings: Warning[];
                    providerMetadata?; response?: {id?, timestamp?, modelId?, headers?, body?} }>;
};
type Question =
  | { type: 'choice';  instructions?: Input|null; criteria: Record<string, Input|null> }
  | { type: 'score';   instructions?: Input|null; criteria: (Input|null)[] }        // >= 1 level
  | { type: 'box';     instructions?: Input|null }
  | { type: 'boolean'; instructions?: Input|null; criteria?: { true?: Input|null; false?: Input|null } | null };
type Answer =
  | { type: 'choice';  choice: string; probabilities?: Record<string, number> }
  | { type: 'score';   score: number;  probabilities?: Record<string /* "0".."n-1" */, number> }
  | { type: 'box';     box: { top, bottom, left, right } }      // [0,1], from top-left
  | { type: 'boolean'; probability: number }                    // P(true) — "Not confidence in either outcome"
  | { type: 'refusal' };
// Input = string | JSONObject | JSONValue[]
// state (user-facing) = string | JSONObject | (TextPart | FilePart | {type:'json', value})[]
```

Choices it made:

- **Renamed `noul` to `boolean`, with field `probability`.** Choice criteria stay a map and score criteria a list, as
  in System One.
- **`confidence` is not part of the normalized answer.** Adapters put it in
  `providerMetadata.{google|openai}.confidence[questionId]`, and the Gemini score `legend` goes to
  `providerMetadata.google.legend`. Treating confidence as a provider-specific diagnostic is a deliberate choice.
- **`probabilities` is optional** ("when available"). When present it must be a complete distribution.
- **A typed result.** `decide<const QUESTIONS>` infers `answers.x.choice` as the union of criteria keys.
- **Strict core validation** (`validate-decision.ts`):
  - exactly one answer per question id;
  - the answer type matches the question type (or is `refusal`);
  - choice ∈ criteria;
  - the distribution keys equal the option set exactly;
  - probabilities are finite and in [0,1];
  - the sum is within `1e-6 + n·½·10^-probabilityDecimals`;
  - the chosen option has the max probability within tolerance (`2·halfUnit`);
  - score ∈ [0, n-1] and equals the probability-weighted mean within tolerance;
  - box edges are in [0,1] with left < right and top < bottom;
  - boolean probability is in [0,1].
- **Refusal is an error at the top level.** Any `refusal` answer makes `decide()` throw `DecisionRefusalError`
  (`questionIds`, `provider`, `modelId`), and no partial results are returned. Unsupported question types throw
  `DecisionUnsupportedQuestionTypeError` before I/O.
- **Unsupported settings warn instead of failing.** `maxOutputTokens`, `reasoning` and unknown `providerOptions.<p>.*`
  become warnings of the form `{type:'unsupported', feature}`.
- **Provider-specific hard rules are enforced in the adapter.**
  - Gemini requires instructions, 2–255 options or levels, and non-empty score descriptions. JSON state parts are
    stringified to text.
  - OpenAI accepts only images inline (`data`, not URL) and declares 2-decimal rounding.
- **Capability metadata** per model: `questionTypes {boolean, choice, score, box}`, `inputs {image}`, `reasoning`,
  `maxOutputTokens`. Each is `ModelCapability = boolean | 'unknown' | {condition}`.
- **`maxRetries` defaults to 2** at the core level. URL file state needs an explicit `experimental_download`, for SSRF
  safety.
- **No first-party System One provider.** System One models are reached through the **AI Gateway**: its decision
  model ids include `typesafe-ai/jev`, `typesafe-ai/jev-1.13.0`, `typesafe-ai/jev-1.14.0`, `google/gemini-decision-1`,
  `openai/gpt-6-luna-decisions`, `perplexity/pplx-decider-*`, `microsoft/decision-1.1`, `liquid/d1.*`, `baseten/*`,
  `heygen/*`, `subquadratic/subq-snap-1.2`, `nace-ai/drex-max-v1.2`, `convaiinnovations/laya` and others. The
  gateway's wire format is the spec types themselves (`POST {gateway}/decision-model`, header
  `ai-decision-model-specification-version: 4`). Community TS packages for System One exist (e.g.
  `@tanstack/ai-typesafe`, `@memberjunction/ai-systemone`) but were not analysed.
- **Fallbacks: conditional decision fallback on the Gateway.**

  ```ts
  providerOptions: { gateway: { models: [
    { model: 'openai/gpt-6-luna-decisions',
      when: { any: [ { question: 'category', confidenceBelow: 0.6 },
                     { question: 'urgent', probabilityBetween: [0.35, 0.65] } ] } },
    'google/gemini-decision-1'            // plain fallbacks after
  ] } }
  ```

  Without `question`, `confidenceBelow` checks every choice and score question, and `probabilityBetween` checks every
  boolean question. Groups `any`/`all`/`atLeast{count, conditions}` nest at most 5 levels, with 1–20 conditions per
  list. Only **one** conditional entry is allowed, and it must be **first**. This is the clearest prior art for
  "escalate on low confidence" routing.

### 3.2 Pydantic AI (`pydantic-ai-slim@2.79.0`): `DecisionModel` base class

Classes: `DecisionModel` (abstract), `SystemOneModel` (+ `SystemOneProvider`, env `SYSTEM_ONE_BASE_URL`,
`SYSTEM_ONE_API_KEY`), `TypeSafeModel` (`jev-latest`, `jev-preview`), `OpenAIDecisionsModel` (`gpt-6-luna`),
`GoogleDecisionsModel` (`gemini-decision-1`) and `CloudflareDecisionsModel` (`@cf/cloudflare/clef`, `clef-flash`;
System One body shape wrapped in Cloudflare's `result`). Model strings: `system-one:…`, `typesafe:…`,
`openai-decisions:…`, `google-decisions:…`, `cloudflare-decisions:…`.

**Normalized model: the System One ("Decisions protocol") shape itself.**

```python
NoulQuestion(instructions: JsonValue = None, criteria: NoulCriteria(true, false) | None, type='noul')
ChoiceQuestion(criteria: dict[str, JsonValue], instructions=None, type='choice')
ScoreQuestion(criteria: list[JsonValue], instructions=None, type='score')
NoulAnswer(noul: float)
ChoiceAnswer(choice: str, confidence: float, probabilities: dict[str, float])
ScoreAnswer(score: float, confidence: float, probabilities: dict[int, float], legend: dict[int, JsonValue] = {})
DecisionRequest(state: JsonValue, questions: dict[str, DecisionQuestion], images: tuple[BinaryContent, ...] = (), messages=[])
DecisionResponse(answers, model_name, usage, provider_response_id=None)
```

`box` is not modelled. OpenAI and Gemini answers are **converted into System One answers**: a predicate probability
becomes `noul`, the OpenAI arrays become maps, and OpenAI score `label`s become `legend`. Unlike the AI SDK,
`confidence` stays **in** the normalized choice and score answer as a required field.

Per-backend capability class variables, which profiles can override per model name:

| | `supports_image_input` | `max_images` | `max_questions` | `max_choice_options` | `max_score_levels` | `requires_instructions` |
|---|---|---|---|---|---|---|
| SystemOneModel | False | — | — | from profile | from profile | **True** |
| TypeSafeModel | False | — | — | 255 | 10 | False |
| OpenAIDecisionsModel | True | 128 | 200 | 255 | 10 | False (sends `""`) |
| GoogleDecisionsModel | True | — | 1000 | 255 | 255 | **True** |
| CloudflareDecisionsModel | True (png/jpeg/webp) | 4 | 64 | — | — | True |

Pydantic separates **transport limits** (`max_images`, `max_questions`: "describe the endpoint, so profiles do not
override them") from **model limits** (`decision_max_choice_options`, `decision_max_score_levels`,
`decision_requires_instructions` in `DecisionModelProfile`). Exceeding a transport limit raises `ModelAPIError`, which
triggers fallback. Exceeding a model limit raises `UserError` before sending.

Other lessons:

- **Thresholding is the caller's job and is explicit.** `decision_boolean_threshold` (default 0.5) turns `noul` into a
  bool. Its docstring says "what the framework cannot know is what `True` has to mean for you". It derives a
  per-answer confidence for yes/no as the distance from the threshold, scaled 0..1, because System One `noul` has no
  confidence.
- `decision_route_threshold`: a route or choice pick below the threshold raises `UnsureRoute`.
- **Hand-off as an error type.** `DecisionHandOff(ModelAPIError)` has subclasses `UnfillableRoute` and `UnsureRoute`.
  `FallbackModel(decision_model, language_model)` hands just that step to an LLM. Use
  `fallback_on=DecisionHandOff` so that backend errors do not fall back. If filling a route fails **after** a route
  was picked, that failure is terminal, to avoid a fallback silently choosing a different route.
- **Refusals.** An OpenAI `refusal` raises `ContentFilterError`, which `FallbackModel` can also catch.
- **Question ids.** Gemini ids are restricted to `[A-Za-z0-9_-]`, so the adapter sends `q0..qN` and maps answers
  back. Cloudflare does the same when needed. `extra_body.questions` is rejected for Gemini because it would break
  the id mapping.
- **Validation tolerances:**
  - Jev (2dp): sum within `1e-6 + n·0.005`, plus a check that the displayed score is achievable from the rounded
    probability intervals (`_score_fits`).
  - Gemini (unrounded): sum within `1e-6`.
  - OpenAI: interval-based check.
  - Answer keys must exactly equal the question keys.
- Output-type mapping (agent layer): `bool` → noul; `Literal`/`Enum` of strings → choice; integers 0..n with a
  description per level → score; `list` of an enum → one noul per option ("fan-out"). A partial rubric (not every
  level described) is asked as a choice with a `PartialRubricWarning`. Scores with more levels than
  `max_score_levels` are asked as a choice.
- **Settings.** Decision models reject sampling settings (`temperature`, `top_p`, `seed`, etc.) as unsupported, except
  that `SystemOneModel` forwards `temperature`. OpenAI and Gemini forward `extra_body` and `extra_headers`.
- **Model naming.** Pin versioned ids (e.g. `jev-1.13.0`) "once a confidence threshold has been tuned against one".
  Aliases move, which silently shifts calibration.

### 3.3 LiteLLM (`litellm@1.112.3`): two front doors and one IR

- **Two public request formats:**
  - `litellm.systemone()` / `asystemone()` and proxy route `/systemone` (System One shape: `state`, `questions` map,
    `images`, `assets`, `audio`, `videos`);
  - `litellm.decisions()` / `adecisions()` and proxy routes `/decisions`, `/v1/decisions` (OpenAI shape: `input`,
    `questions` array).

  Mixing formats is a `BadRequestError` ("Requests with 'input' go through litellm.decisions").
- **The internal IR is OpenAI-shaped.** It has ordered questions with optional names, `Predicate`/`Choice`/`Score`/
  `Box` questions, choice values `str | bool`, score levels with `label` and `description`, and a `Refusal` answer.
  System One maps are converted with `systemone_keys`: question names if they are unique, else `"0","1",…`.
- **Provider configs:**
  - `BaseDecisionsConfig` defaults to System One passthrough (`path="/v1/systemone"`, Bearer auth).
  - `GeminiDecisionsConfig` uses `/v1beta/decisions` and `x-goog-api-key`, and refuses `api_base` overrides without
    an explicit key.
  - `OpenAIDecisionsConfig` uses `/v1/decisions`.
  - `TypeSafeDecisionsConfig` converts images to `assets` and gates them on the Danger-Zone header.
- **Unsupported-feature handling:**
  - Provider-incapable requests return `UnsupportedDecisionsRequest(reason)`, which becomes a `BadRequestError`.
    Examples: Gemini box ("Gemini Decisions does not support box questions"); OpenAI with < 2 choices or levels; OpenAI
    audio or video.
  - Unsupported params raise `UnsupportedParamsError` unless `drop_params=True`. With it, unsupported media is
    silently removed, but if dropping leaves no input a `BadRequestError` ("dropping them leaves no …") is raised.
  - Capability checks (`supports_box_questions`, `supports_audio_input`, `supports_video_input`) come from the model
    catalog or deployment flags.
  - Image count and size limits are checked before sending.
- **Confidence required.** Responses lacking confidence on choice or score raise
  `DecisionsResponseValidationError(500)`, unless the provider declares `confidence_optional`.
- **Answer matching for OpenAI.** Answers are expected in question order. A truncated list is padded with refusals.
  Out-of-order answers are matched by name unless names are ambiguous, which is an error.
- **Lossy conversions to watch:**
  - System One score criteria → OpenAI levels use `label = criterion text`.
  - OpenAI levels → System One use `"label: description"`.
  - Boolean choice values become `"true"`/`"false"` keys.
  - Refusals are **dropped** from a System One-shaped response.
- **Router.** The decision call types are routed by the generic router, so the usual `fallbacks` apply. The router
  filters out deployments whose provider has no decisions config (`cannot_serve_route`) and handles media-capability
  filtering (`DECISIONS_MEDIA_CALL_TYPES`). The "Switchyard" router strategy uses a decision model
  (`adecisions`, OpenAI-shaped) as a **routing judge** for LLM calls. A guardrail hook type `decision_model` exists.
  Decision-specific cost tracking lives in `litellm_core_utils/decisions_pricing.py`.

### 3.4 Cross-library consensus (what to normalize)

1. **The question taxonomy** is yes/no, choice and score, plus an optional `box`. Every library uses a **map keyed by
   question name** in its public API. Only OpenAI's wire format is an array, and every adapter converts it.
2. **Answer semantics.** Yes/no gives P(yes). Choice gives an argmax label plus a full distribution keyed by label.
   Score gives an expected value in `[0, n-1]` plus a distribution keyed by level index. All three libraries validate
   these invariants on receipt.
3. **Instructions and criteria may be JSON.** The normalized type allows JSON. Adapters stringify for Gemini and
   OpenAI.
4. **Capability declaration per provider/model**: supported question types, image/audio/video input, max questions,
   max options, max levels, whether instructions are required. Violations are checked **before** I/O.
5. **Refusals** are a first-class answer variant internally. The top-level API either throws (AI SDK, Pydantic) or
   drops them (LiteLLM System One out).
6. **Usage** is normalized to `{inputTokens, outputTokens}`. Provider details (cached tokens, per-modality tokens,
   reasoning tokens) go into metadata.

### 3.5 What stays provider-specific

- `confidence`: the AI SDK moves it to metadata; Pydantic and LiteLLM keep it.
- Gemini `legend` and `prompt_feedback`.
- OpenAI `safety_identifier`, `prompt_cache_*`, conversation items, `input_json`, image `detail`.
- Gemini media `resolution`.
- TypeSafe `assets` with their reference syntax, and the Danger-Zone headers.
- `temperature`, which only generic System One servers accept.
- Model aliases versus pinned versions.

### 3.6 Pitfalls the libraries call out (design checklist)

- **Calibration and confidence are not comparable across providers.**
  - System One confidence is normalized entropy, i.e. peakedness ("not a probability of being correct" **[search]**;
    Ollama: uncalibrated; Telnyx: "relative preference, not calibrated correctness" **[search]**).
  - OpenAI and Gemini market "calibrated" probabilities, which is **[UNVERIFIED]** independently.
  - Changing option wording or the option set changes the distribution **[search]**.
  - **Do not threshold across providers with one constant.** The AI SDK Gateway's `confidenceBelow` and Pydantic's
    thresholds are per-call knobs. Pydantic advises pinning the model version after tuning.
- **Rounding.**
  - Jev and OpenAI round to 2 decimals; Gemini sends raw floats.
  - Validators must allow `n·0.005` slack on sums. A strict `argmax == choice` check needs tolerance, because ties
    can arise after rounding.
  - The score must equal the weighted mean only within tolerance.
  - Expose the provider's declared rounding, as the AI SDK `rounding` field does.
- **Score scale.**
  - The score is fractional (an expected level), not an integer. Do not round it silently.
  - The level count limit differs: Jev and OpenAI allow 10, Gemini 255.
  - Gemini needs non-empty descriptions for every level.
  - OpenAI needs `{label, description}` per level, and the libraries disagree on what `label` is (index versus text).
    Prefer `label = String(index)` with the text in `description` (AI SDK, Pydantic) so that answers map back by index.
- **Label ordering and keys.**
  - Choice probabilities from OpenAI are an array of `{value, probability}`; duplicates must be rejected.
  - System One and Gemini use objects; JSON object key order is not semantic.
  - OpenAI choice values can be booleans; LiteLLM maps them to `"true"`/`"false"` and guards against collisions with
    string labels.
  - Score probabilities are keyed by **index strings** (`"0"`) on the wire. Pydantic parses them as ints.
- **Question ids.** Gemini (and Cloudflare) restrict ids to `[A-Za-z0-9_-]`, so remap internally. The AI SDK Google
  adapter does **not** remap, which is a latent bug if callers use dotted names.
- **Option and level minimums.** OpenAI and Gemini need ≥ 2 options; Jev accepts a single-label choice. Guard against
  single-option choices or route them only to System One.
- **Max questions per request.** Gemini allows 1000, OpenAI 200 (or 128 per LiteLLM) **[CONFLICT]**, Cloudflare Clef
  64, Jev undocumented. Pydantic splits speculative questions into a second request when over the limit. Consider
  automatic chunking with a merge step; usage then sums across requests.
- **Multimodality.**
  - Jev accepts images only behind an experimental header, PNG/JPEG only.
  - OpenAI accepts images only (png/jpeg/webp/gif), up to 128, as data URLs.
  - Gemini accepts image, audio, video and PDF via `data` or `uri` (AI SDK); LiteLLM caps it at 16 images / 20 MiB.
  - Generic System One servers accept none (Pydantic refuses).
  - Treat media as a per-provider capability, not a portable feature.
- **Instructions required (Gemini, OpenAI, maybe generic System One).** Decide on a library-wide default question
  string or throw. The AI SDK throws for Gemini; Pydantic and LiteLLM inject defaults. Injecting text changes the
  model's prompt, and therefore the distribution.
- **Yes/no criteria have no home on OpenAI.** All adapters fold them into the instruction text, in three different
  formats, so results are not identical across providers for the same question.
- **No model echo on Gemini.** Fill `modelId` from the request.
- **Refusal granularity.** OpenAI refuses per question; Gemini blocks the whole prompt; System One has no refusal. If
  partial results matter, do not throw on any refusal (the AI SDK does throw).
- **Unsupported knobs.** `max_output_tokens`, reasoning, temperature and seed generally do not apply. The AI SDK
  pattern of warnings rather than errors is friendly; the LiteLLM pattern of errors unless `drop_params` is strict.
  Pick one and make it configurable.
- **Fallback semantics.**
  - Errors-only fallback is the LiteLLM router and Pydantic `fallback_on=(ModelAPIError,)`.
  - Answer-conditional fallback is the AI SDK Gateway's `when: {confidenceBelow | probabilityBetween}`.
  - Hand-off-to-LLM fallback is Pydantic `DecisionHandOff`.
  - A cross-provider fallback must re-validate capabilities: a box question or audio cannot fall back to OpenAI.

---

## 4. Implications for a TypeScript normalized design (summary)

- Use System One's shape as the canonical model (map of questions; `choice` criteria as a map; `score` criteria as a
  list). Both Pydantic and the AI SDK converge on it.
- Expose `probability` for yes/no. Decide explicitly whether `confidence` is first-class; it is not comparable across
  providers.
- Add a `capabilities` object per provider and model: `questionTypes`, `maxQuestions`, `minOptions`/`maxOptions`,
  `minLevels`/`maxLevels`, `requiresInstructions`, `inputs {image, audio, video, pdf, json}`, `rounding`,
  `questionIdPattern`.
- Validate answers centrally, with rounding-aware tolerances (copy the AI SDK `validate-decision.ts` rules).
- Remap question ids for Gemini. Map score levels to OpenAI as `{label: String(i), description}`. Fold yes/no criteria
  into instructions for OpenAI using one documented format.
- Model refusal as an answer variant. Offer both throw and partial-results modes.
- Offer conditional fallback modelled on the Gateway's `confidenceBelow`/`probabilityBetween` with `any`/`all`/
  `atLeast`.

## 5. Source URLs

Fetched (package registries):
- https://www.npmjs.com/package/ai (v7.1.2); https://www.npmjs.com/package/@ai-sdk/provider (v4.0.40);
  https://www.npmjs.com/package/@ai-sdk/google (v4.0.134); https://www.npmjs.com/package/@ai-sdk/openai (v4.0.131);
  https://www.npmjs.com/package/@ai-sdk/gateway (v4.0.164); https://www.npmjs.com/package/@typesafe-ai/sdk (v0.7.0)
- https://pypi.org/project/pydantic-ai-slim/ (2.79.0); https://pypi.org/project/litellm/ (1.112.3)

URLs cited inside that code (not fetched):
- https://docs.typesafe.ai/model-jaggedness/jev-1.13 ; https://docs.typesafe.ai/primitives/score ; https://docs.typesafe.ai/models
- https://aistudio.google.com/docs/decisions-api#request ; https://aistudio.google.com/docs/decisions-api#limits
- https://github.com/openai/openai-openapi/blob/main/openapi.yaml (`DecisionRequest`, `QuestionParamChoice`, `QuestionParamScore`, `DecisionInput`)
- https://github.com/pydantic/pydantic-ai/issues/10950 ; https://github.com/pydantic/pydantic-ai/issues/12732

Requested but NOT fetched (host blocked or not attempted after blocks):
- https://docs.litellm.ai/docs/decisions/providers (blocked)
- https://pydantic.dev/docs/ai/models/system-one/ , https://pydantic.dev/docs/ai/api/models/system_one/ , https://pydantic.dev/docs/ai/api/models/openai_decisions/index.md (blocked)
- https://developers.telnyx.com/api-reference/decision-models/evaluate-decision-models-typesafe-compatible.md (blocked)
- https://vercel.com/ai-gateway/models/gemini-decision-1.md ; https://www.firecrawl.dev/blog/openai-decisions-api-vs-jev ;
  https://stack-archive.com/blog/decision-model-api-system-one-standard-aws-ollama-2026/ ; https://thenewstack.io/decision-models-system-one/ ;
  https://pub.towardsai.net/four-decision-models-shipped-in-three-weeks-choose-wisely-f2bb09aed3f6 (not attempted)

Web-search snippets used (secondary):
- https://developers.telnyx.com/api-reference/decision-models/evaluate-decision-models-typesafe-compatible
- https://docs.ollama.com/api/systemone.md ; https://thenewstack.io/decision-models-system-one/
- https://github.com/andyrewlee/awesome-system-one ; https://datarootlabs.com/blog/jev-alternatives
- https://apievangelist.com/2026/10/12/decision-models-agreed-on-the-questions-not-the-contract/
- https://blog.google/innovation-and-ai/technology/developers-tools/gemini-decisions-api/
- https://developers.openai.com/docs/models/gpt-6-luna ; https://vercel.com/i/what-is-openai-decisions-api
