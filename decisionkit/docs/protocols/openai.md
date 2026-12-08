# OpenAI Decisions API (`POST /v1/decisions`, model `gpt-6-luna`): implementation spec

Research date: 2026-12-08. Researcher notes on provenance are marked as follows:

- **[SPEC]**: verified in OpenAI's official OpenAPI spec, `openai/openai-openapi` `openapi.json` (shallow clone of default branch, HEAD `c8fd55bb60522149110623a141c765ef697b7bd1`, committed 2026-12-08 20:13 UTC). <https://github.com/openai/openai-openapi>
- **[SDK]**: verified in the official `openai` npm package **v7.71.0** (published 2026-12-05), `resources/decisions.d.ts`, `resources/decisions.js`, `resources/shared.d.ts`, `client.js`, `core/error.d.ts`, `src/helpers/decisions-tool-runner.ts`, `CHANGELOG.md`. Older versions (7.30.0, 7.33.0, 7.34.0, 7.35.0, 7.42.0, 7.43.0, 7.50.0, 7.60.0) were also unpacked for diffing. No downloaded code was executed.
- **[DOCS-SNIPPET]**: OpenAI docs pages (developers.openai.com) seen **only as web-search snippets**. The docs host (developers.openai.com) and pydantic.dev could not be fetched from this sandbox (DNS blocked by the session's network allowlist). Treat as likely but not verbatim.
- **[SECONDARY]**: third-party news/blogs, seen via search snippets only (not fetched).
- **[UNVERIFIED]**: could not be confirmed from any primary source.

> Not fetched (network-blocked in this session): `https://pydantic.dev/docs/ai/api/models/openai_decisions/index.md`, `https://developers.openai.com/api/docs/guides/decisions`, `https://developers.openai.com/api/docs/models/gpt-6-luna.md`, towardsdatascience / thenewstack / techcrunch articles. To read them, `pydantic.dev` and `developers.openai.com` (and the news hosts) would have to be allowed in the session's network settings. The OpenAPI spec and SDK are the authoritative machine-readable sources anyway, and everything in sections 1 to 6 comes from them.

---

## 0. TL;DR shape

```
POST https://api.openai.com/v1/decisions
Authorization: Bearer $OPENAI_API_KEY
Content-Type: application/json
[OpenAI-Organization: org_...]   [OpenAI-Project: proj_...]     (optional, standard)

{ "model": "gpt-6-luna",
  "input": string | InputItem[],
  "questions": Question[1..400],          // predicate | choice | score
  "safety_identifier"?: string|null,      // ≤128 chars
  "prompt_cache_key"?: string|null,       // ≤64 chars
  "prompt_cache_options"?: {mode?: "implicit"|"explicit"|null, ttl?: "30m"} | null }

200 → { "model": string,
        "answers": Answer[],              // same order as questions; predicate|choice|score|refusal
        "usage": { input_tokens, input_tokens_details:{cached_tokens, cache_write_tokens},
                   output_tokens, output_tokens_details:{reasoning_tokens}, total_tokens } }
```

- No `id`, no `object`, no `created`, no `status`/`incomplete_details` in the response. `additionalProperties: false` on the response schema. **[SPEC]**
- No streaming on the HTTP endpoint: there is no `stream` parameter and the request schema has `additionalProperties: false`. Event-based delivery exists only inside **Live** sessions (`decision.event` / `decision.completed`; see §7). **[SPEC]**
- No beta header is needed. The SDK sends only bearer auth (`__security: { bearerAuth: true }`) to path `/decisions`, both in 7.30.0 (first version) and 7.71.0. **[SDK]**
- Per-question refusals are inline answers (`{"type":"refusal","name":...}`), not HTTP errors. **[SPEC]**

---

## 1. Endpoint, method, auth

| Item | Value | Source |
|---|---|---|
| Base URL | `https://api.openai.com/v1` (`servers[0].url`) | [SPEC] |
| Path / method | `POST /decisions` → `POST https://api.openai.com/v1/decisions` | [SPEC] `paths./decisions.post`, operationId `createDecision`, summary "Create a decision", tag `Decisions` |
| Description | "Use this endpoint to quickly answer classification or scoring questions about some input. You can ask multiple questions in one request." | [SPEC]/[SDK] |
| Auth | HTTP bearer (`ApiKeyAuth: {type: http, scheme: bearer}`) → `Authorization: Bearer <OPENAI_API_KEY>` | [SPEC] |
| Org / project headers | SDK sends `OpenAI-Organization` and `OpenAI-Project` on all requests when configured (client.js). Not Decisions-specific. | [SDK] |
| Beta header | None. No `OpenAI-Beta` in decisions resource code (any version). | [SDK] |
| Content type | `application/json` request and response | [SPEC] |
| Documented responses | Only `200` ("The answers and token usage.") is documented in the spec for this path; error responses are not enumerated (generic OpenAI error envelope applies, see §5). | [SPEC] |
| SDK method | `client.decisions.create(body: DecisionCreateParams, options?): APIPromise<Decision>` | [SDK] |

Related admin endpoint: `GET /v1/organization/usage/decisions` (admin key) for usage reporting (§8). **[SPEC]**

### Verbatim official example (spec `x-oaiMeta.examples`) [SPEC]

Request:
```bash
curl https://api.openai.com/v1/decisions \
  -H "Content-Type: application/json" \
  -H "Authorization: Bearer $OPENAI_API_KEY" \
  -d '{
    "model": "gpt-6-luna",
    "input": "The package arrived with a broken screen.",
    "questions": [
      {
        "type": "predicate",
        "name": "damaged",
        "instructions": "Does the customer report a damaged item?"
      }
    ]
  }'
```

Response:
```json
{
  "model": "gpt-6-luna",
  "answers": [
    {"type": "predicate", "name": "damaged", "probability": 0.95}
  ],
  "usage": {
    "input_tokens": 42,
    "input_tokens_details": {"cached_tokens": 0, "cache_write_tokens": 0},
    "output_tokens": 0,
    "output_tokens_details": {"reasoning_tokens": 0},
    "total_tokens": 42
  }
}
```

---

## 2. Request schema (`DecisionRequest`) [SPEC]

`required: ["model", "input", "questions"]`, `additionalProperties: false`.

| Field | Type | Constraints / notes |
|---|---|---|
| `model` | string | "The model to use. Only `gpt-6-luna` is supported." (maxLength 1048576) |
| `input` | `string` \| `InputItem[]` | String maxLength 10,485,760. Array 0 to 131,072 items. "The input to evaluate for every question. Provide a text string or an ordered array of messages, function calls and outputs, or custom tool calls and outputs. Each tool output must identify a matching call by call ID." |
| `questions` | `Question[]` | **minItems 1, maxItems 400**. "Ask 1–400 questions about the input. Each question can be a predicate, choice, or score. Answers come back in the same order." |
| `safety_identifier` | string \| null | maxLength 128. "Opaque caller-provided end-user identifier, scoped by the verified org. Match Responses' limit; this is never the authenticated user identity." |
| `prompt_cache_key` | string \| null | maxLength 64. "Partition prompt cache reuse by caller-provided key." |
| `prompt_cache_options` | object \| null | `additionalProperties: false`. `{ mode?: "implicit" \| "explicit" \| null, ttl?: "30m" }` (see below) |

Fields **not** present (and rejected, because `additionalProperties: false`): `stream`, `temperature`, `metadata`, `store`, `service_tier`, `user`, `max_*`, `previous_response_id`, `tools`, `instructions` at the top level, and so on.

### 2.1 `input` items

`input` array items use the discriminator `type` with this mapping: `message`, `function_call`, `function_call_output`, `custom_tool_call`, `custom_tool_call_output`. Messages are further discriminated by `role`. For messages, `type` defaults to `"message"` and may be omitted.

**User message** (`DecisionInputUserMessage`): required `role`, `content`; `additionalProperties: false`.
```ts
{ role: "user"; content: string | Array<InputText | InputImage | InputJson>; type?: "message" }
```
**Developer message**: `{ role: "developer"; content: string | InputText[]; type?: "message" }`
**System message**: `{ role: "system"; content: string | InputText[]; type?: "message" }`
**Assistant message**:
```ts
{ role: "assistant";
  content: string | Array<{type:"output_text"; text:string} | {type:"refusal"; refusal:string}>;
  phase?: "commentary" | "final_answer" | null;
  type?: "message" }
```
Content-part arrays: 0 to 16,384 parts; string content up to 10,485,760 chars.

**Content parts:**
```ts
// input_text
{ type: "input_text"; text: string; prompt_cache_breakpoint?: { mode: "explicit" } | null }
// input_image: image_url pattern ^(data:|https?://); "File IDs are not supported."
{ type: "input_image"; image_url: string;
  detail?: "low" | "high" | "auto" | "original" | null;   // default "auto"
  prompt_cache_breakpoint?: { mode: "explicit" } | null }
// input_json: "A JSON object or an array of objects rendered as text. Nested values may be any
// JSON value. Limited to 32 container levels, 10,000 values, and 256 KiB of compact UTF-8 JSON."
{ type: "input_json"; data: { [k: string]: unknown } | Array<{ [k: string]: unknown }> }
```
`input_json` is allowed in **user** message content and in question instructions; it is not allowed in developer/system messages or tool outputs.

**Tool history items:**
```ts
{ type: "function_call"; call_id: string /*1..64*/; name: string /*1..128, ^[a-zA-Z0-9_.-]+$*/;
  arguments: string; id?: string|null; namespace?: string|null /*1..128, ^[a-zA-Z0-9_-]+$*/;
  status?: "in_progress"|"completed"|"incomplete"|null }
{ type: "function_call_output"; call_id: string; output: string | Array<InputText|InputImage>;
  id?: string|null; status?: ...|null }
{ type: "custom_tool_call"; call_id: string; name: string /*1..64, ^[a-zA-Z0-9_-]+$*/;
  input: string; id?: string|null; namespace?: string|null /*1..64*/; status?: ...|null }
{ type: "custom_tool_call_output"; call_id: string; output: string | Array<InputText|InputImage>;
  id?: string|null; status?: ...|null }
```
"Each tool output must identify a matching call by call ID."

### 2.2 Questions (`QuestionParam`, discriminator `type`)

"A question about the request's input, with an optional correlation name." All variants have `additionalProperties: false`.

| type | Required | Optional | Constraints | Description (verbatim) |
|---|---|---|---|---|
| `predicate` | `type`, `instructions` | `name` | – | "Estimate how likely it is that a statement about the input is true." |
| `choice` | `type`, `instructions`, `choices` | `name` | `choices`: **2 to 255** items; "Each choice must be unique." | "Choose from the supplied options based on the input." |
| `score` | `type`, `instructions`, `levels` | `name` | `levels`: **2 to 10** items | "Rate the input against the supplied ordered levels." |

- `name`: string (maxLength 1048576). Optional. It is echoed back in the answer and is `null` if omitted. The spec does not require uniqueness **[UNVERIFIED whether duplicates are rejected]**.
- `instructions`: `string` (≤1,048,576 chars) **or** an array (1 to 16,384) of question parts:
  - `{type:"input_text", text}` (no cache breakpoint on question parts)
  - `{type:"input_image", image_url, detail?}`
  - `{type:"input_json", data}`
- Choice option (`ChoiceOptionParam`): `{ value: string | boolean; description?: string }`, required `value`. "Choice values are typed: a string and a boolean with the same text are distinct." (So a `true`/`false` choice question is the natural binary-classification form, and `predicate` is the probability form.)
- Score level (`ScoreLevelParam`): `{ label: string; description?: string }`, required `label`. Order matters: lowest to highest **[DOCS-SNIPPET: "levels … should be arranged from lowest to highest"]**.

There is no separate "multi-label" question type. Multi-label is expressed as N predicate questions (one per label) in a single request. **[SPEC: only three types exist]**

### 2.3 Prompt caching [SPEC]

`prompt_cache_options` description (verbatim): "Options for prompt caching. Supported for `gpt-5.6` and later models. By default, OpenAI automatically chooses one implicit cache breakpoint. You can add explicit breakpoints to content blocks with `prompt_cache_breakpoint`. Each request can write up to four breakpoints. For cache matching, OpenAI considers up to the latest 80 breakpoints in the conversation, without a content-block lookback limit. Set `mode` to `explicit` to disable the implicit breakpoint. The `ttl` defaults to `30m`, which is currently the only supported value."

- `mode`: "Defaults to `implicit`. With `implicit`, OpenAI creates one implicit breakpoint and writes up to the latest three explicit breakpoints in the request. With `explicit`, OpenAI does not create an implicit breakpoint and writes up to the latest four explicit breakpoints. If there are no explicit breakpoints, the request does not use prompt caching."
- `ttl`: `"30m"` only.
- `prompt_cache_breakpoint: {"mode":"explicit"}` can be placed on `input_text` / `input_image` parts in `input`: "Marks the exact end of a reusable prompt prefix… the boundary is not rounded to a token block."

### 2.4 Full request example (constructed from the schema, not an official sample)

```json
{
  "model": "gpt-6-luna",
  "input": [
    {"role": "developer", "content": "You triage customer support tickets."},
    {"role": "user", "content": [
      {"type": "input_text", "text": "Ticket #123: The package arrived with a broken screen. I want a refund!"},
      {"type": "input_json", "data": {"order_id": "A-77", "tier": "gold"}},
      {"type": "input_image", "image_url": "https://example.com/photo.jpg", "detail": "low"}
    ]}
  ],
  "questions": [
    {"type": "predicate", "name": "damaged", "instructions": "Does the customer report a damaged item?"},
    {"type": "choice", "name": "department", "instructions": "Which team should handle this?",
     "choices": [{"value": "billing"}, {"value": "shipping", "description": "Lost/damaged parcels"}, {"value": "tech"}]},
    {"type": "choice", "name": "wants_refund", "instructions": "Is the customer asking for a refund?",
     "choices": [{"value": true}, {"value": false}]},
    {"type": "score", "name": "urgency", "instructions": "How urgent is this ticket?",
     "levels": [{"label": "low"}, {"label": "medium"}, {"label": "high", "description": "Needs same-day action"}]}
  ],
  "safety_identifier": "user_8f3a",
  "prompt_cache_key": "support-triage-v1"
}
```

The SDK's own `DecisionsToolRunner` (src/helpers/decisions-tool-runner.ts) builds exactly this kind of request: `input: [{role:"user",content:input},{role:"user",content:observation}]` with a single `choice` question `name: "next_action"` whose `choices` are `{value: id, description}`. It also avoids sending a 1-choice request because that would be invalid (min 2). **[SDK]**

---

## 3. Response schema (`DecisionResponse`) [SPEC]

`required: ["model","answers","usage"]`, `additionalProperties: false`.

| Field | Type | Notes |
|---|---|---|
| `model` | string | "The model used." |
| `answers` | `Answer[]` (0 to 2000) | "Answers in question order. Any question can return a refusal instead of an answer; other questions can still receive answers. A refusal has `type: "refusal"` and the question's `name`, or `null` if it was unnamed." |
| `usage` | object | "Token usage for the request." |

`Answer` discriminator `type` with values `predicate`, `choice`, `score`, `refusal`. "A completed question always includes its name, including null when unnamed." Each variant has `additionalProperties: false`.

```ts
// predicate. required: type, name, probability
{ type: "predicate"; name: string | null; probability: number }

// choice. required: type, name, choice, probabilities, confidence
{ type: "choice"; name: string | null;
  choice: string | boolean;                       // typed: "true" !== true
  probabilities: Array<{ value: string | boolean; probability: number }>;   // 0..2000
  confidence: number }

// score. required: type, name, score, probabilities, confidence
{ type: "score"; name: string | null;
  score: number;                                  // float; can lie between levels
  probabilities: Array<{ value: number /*int64 level index*/; label: string; probability: number }>;
  confidence: number }

// refusal. required: type, name
{ type: "refusal"; name: string | null }
```

Usage (`ResponseUsageResource`, all int64, all required):
```ts
{ input_tokens: number;
  input_tokens_details: { cached_tokens: number; cache_write_tokens: number };
  output_tokens: number;            // 0 in the official example
  output_tokens_details: { reasoning_tokens: number };
  total_tokens: number }
```

Semantics, from doc snippets only **[DOCS-SNIPPET]**:
- Predicate "checks a condition and returns a probability".
- Choice "selects one option and returns one of your supplied values". The docs point to a separate guide for setting thresholds on `confidence`/`probabilities`.
- Score "rates against ordered levels and returns the probability-weighted average of the level indices", so `score` can land between levels.
- **[UNVERIFIED]**: whether level indices (`probabilities[].value`) are 0-based or 1-based. Clients should read `probabilities[].value` instead of assuming. Also unverified: exactly how `confidence` is defined (e.g. max probability vs. something else). The SDK runner only checks that it is a finite number.
- **[UNVERIFIED]**: whether `probabilities` always lists every supplied choice/level. The schema allows 0 to 2000 entries.

Version note: in SDK 7.30.0 the refusal doc said "The host may decline one question without disclosing its refusal score." **[SDK 7.30.0]**

### Illustrative multi-type response (constructed from the schema; numbers invented)

```json
{
  "model": "gpt-6-luna",
  "answers": [
    {"type": "predicate", "name": "damaged", "probability": 0.95},
    {"type": "choice", "name": "department", "choice": "shipping", "confidence": 0.88,
     "probabilities": [{"value": "billing", "probability": 0.07}, {"value": "shipping", "probability": 0.88}, {"value": "tech", "probability": 0.05}]},
    {"type": "choice", "name": "wants_refund", "choice": true, "confidence": 0.97,
     "probabilities": [{"value": true, "probability": 0.97}, {"value": false, "probability": 0.03}]},
    {"type": "score", "name": "urgency", "score": 1.4, "confidence": 0.6,
     "probabilities": [{"value": 0, "label": "low", "probability": 0.0}, {"value": 1, "label": "medium", "probability": 0.6}, {"value": 2, "label": "high", "probability": 0.4}]}
  ],
  "usage": {"input_tokens": 310, "input_tokens_details": {"cached_tokens": 0, "cache_write_tokens": 0},
            "output_tokens": 0, "output_tokens_details": {"reasoning_tokens": 0}, "total_tokens": 310}
}
```

---

## 4. Streaming

- **HTTP `/v1/decisions`: no streaming.** There is no `stream` field, the request has `additionalProperties: false`, and the spec documents only an `application/json` 200. **[SPEC]**
- **Live sessions** (WebSocket/WebRTC "Live" API) can run Decisions as a delegation or as transcript triggers and emit server events. See §7. **[SPEC]/[SDK]**

---

## 5. Errors, status codes, headers

The spec does not list error responses for `/decisions`. The standard OpenAI envelope (`ErrorResponse`) applies **[SPEC]**:

```json
{ "error": { "message": "…", "type": "invalid_request_error", "param": "questions", "code": null } }
```
`Error` schema: required `type`, `message`, `param` (string|null), `code` (string|null). There is also an optional `misalignment` object (`detailed_explanation`, `error_type`, `review_target`, `steer.message`), which is shared across the API and not Decisions-specific. **[SPEC]/[SDK shared.d.ts ErrorObject]**

The example `type`/`param`/`code` values above are illustrative. **[UNVERIFIED]**: the exact Decisions-specific error codes (e.g. for >400 questions, a duplicate choice, a non-`gpt-6-luna` model).

SDK status mapping (`core/error.d.ts`) **[SDK]**: 400 `BadRequestError`, 401 `AuthenticationError`, 403 `PermissionDeniedError`, 404 `NotFoundError`, 409 `ConflictError`, 422 `UnprocessableEntityError`, 429 `RateLimitError`, ≥500 `InternalServerError`.

SDK retry logic (`client.js`) **[SDK]**:
- Honors `x-should-retry: true|false` first.
- Otherwise retries 408, 409, 429, and ≥500.
- Delay comes from `retry-after-ms` (float ms), then `retry-after` (seconds or HTTP-date). It falls back to exponential backoff if the value is missing, negative, or >60 s.
- Request id: `x-request-id` response header, exposed on errors and responses.

Rate-limit headers **[DOCS-SNIPPET, general OpenAI rate-limit guide, not Decisions-specific]**: `x-ratelimit-limit-requests`, `x-ratelimit-limit-tokens`, `x-ratelimit-remaining-requests`, `x-ratelimit-remaining-tokens` (conventionally also `x-ratelimit-reset-requests`/`x-ratelimit-reset-tokens`), plus `Retry-After` on 429. **[UNVERIFIED]**: that `/v1/decisions` emits all of these.

Early-preview anecdote **[SECONDARY, eesel.ai]**: a 403 "not enabled" on `POST /v1/decisions` around 2026-10-02 (preview gating).

---

## 6. Limits summary

| Limit | Value | Source |
|---|---|---|
| Questions per request | **1 to 400** (was **1 to 200** in SDK 7.34.0 to 7.42.0; raised to 400 in SDK 7.43.0, dated 2026-10-22 = GA date) | [SPEC]/[SDK diff] |
| Choices per choice question | 2 to 255, unique | [SPEC] |
| Levels per score question | 2 to 10 | [SPEC] |
| `input` string | ≤10,485,760 chars | [SPEC] |
| `input` items | ≤131,072 | [SPEC] |
| Content parts per message / instructions | ≤16,384 | [SPEC] |
| `input_json` | 32 levels, 10,000 values, 256 KiB compact UTF-8 | [SPEC] |
| Images | data URL or http(s) URL; no file IDs. A "≤128 images per request" note existed in SDK ≤7.42.0 and was dropped from descriptions in 7.43.0. **[UNVERIFIED]** whether it is still enforced. | [SDK diff] |
| `safety_identifier` | ≤128 | [SPEC] |
| `prompt_cache_key` | ≤64 | [SPEC] |
| Cache breakpoints written | ≤4 per request; matching considers latest 80 | [SPEC] |
| Answers array | ≤2000 (schema bound) | [SPEC] |

Input evolution **[SDK diff]**:
- 7.30.0 (2026-10-06): string or **user** messages with `input_text`/`input_image` (data-URL only), 128-image cap, string-only `instructions`.
- 7.33.0: http(s) image URLs allowed; the choice 2..255 rule is documented.
- 7.34.0: "Only `gpt-6-luna`"; 1 to 200 questions.
- 7.35.0 (2026-10-16): prompt caching options.
- 7.43.0 (2026-10-22): developer/system/assistant roles, function/custom tool call items, `input_json`, multimodal question `instructions`, 400 questions.

---

## 7. Live API integration (event-based Decisions) [SPEC]/[SDK]

Decisions can run inside a Live session (`resources/live/live.d.ts`):
- Session config: `delegation: { type: "decisions", decisions: { model, questions: DecisionQuestion[] } }`.
- `triggers: [{ type: "decisions", event_type: "session.input_transcript.delta" | "session.output_transcript.delta", decisions: { questions } }]` ("At most one Decisions trigger per transcript event type").
- `acknowledgement_delay_ms` defaults to 400 for Decisions sessions.
- Client events: `decision.create` (`{type, event_id}`; "Reusing an event_id is rejected for the lifetime of the session"), `decision.item.create`, `decision.item.delete`.
- Server events: `decision.item.created`, `decision.item.deleted`, `decision.event`.

Verbatim `decision.event` example:
```json
{"type": "decision.event", "event_id": "evt_decision_1", "delegation_id": "del_abc123", "trigger_id": null,
 "source_event_type": null, "source_event_id": null,
 "event": {"type": "decision.completed", "decision": {"model": "gpt-6-luna",
   "answers": [{"type": "predicate", "name": "damaged", "probability": 0.95}],
   "usage": {"input_tokens": 42, "input_tokens_details": {"cached_tokens": 0, "cache_write_tokens": 0},
             "output_tokens": 0, "output_tokens_details": {"reasoning_tokens": 0}, "total_tokens": 42}}}}
```
`event.decision` is exactly the HTTP `DecisionResponse`.

---

## 8. Usage reporting [SPEC]

`GET /v1/organization/usage/decisions` (admin key: `Authorization: Bearer $OPENAI_ADMIN_KEY`).
- Query parameters: `start_time` (required, unix s), `end_time`, `bucket_width` (`1m`|`1h`|`1d`, default `1d`), `limit`, `page`, `project_ids[]`, `group_by[]` (`project_id`,`user_id`,`api_key_id`,`model`,`batch`,`service_tier`,`api_source`).
- Returns `{object:"page", data:[{object:"bucket", start_time, end_time, results:[{object:"organization.usage.decisions.result", input_tokens, input_cached_tokens, input_cache_write_tokens?, output_tokens, num_model_requests, project_id, model:"gpt-6-luna", user_id, api_key_id, batch, service_tier, api_source?}]}], has_more, next_page}`.
- Errors: `DecisionsUsageErrorResponse {error:{code,message,param,type}}`.

---

## 9. Model IDs, status timeline, pricing

**Model IDs**
- `gpt-6-luna`: the only model accepted by `/v1/decisions` ("Only `gpt-6-luna` is supported.") **[SPEC]**. It also appears in the spec's general model enum alongside `gpt-6-sol`, `gpt-6.1-sol`, `gpt-6.2-sol`, `gpt-6-astra`, `gpt-6.2-astra`, `gpt-6.1-terra`, `gpt-5.6-luna`, … **[SPEC]**
- No dated snapshot for Luna was found in the spec. **[UNVERIFIED]** whether `gpt-6-luna-YYYY-MM-DD` snapshots are accepted.
- Third-party aliases (not OpenAI IDs): Vercel AI Gateway `openai/gpt-6-luna-decisions`; OpenRouter `openai/gpt-6-luna-decisions-20261006`; pydantic.dev model list `gpt-6-luna-decisions`. **[SECONDARY]**
- Secondary report (mixed-news.com): "Decisions API runs on gpt-6-luna alone, and the model's own endpoint table omits it." **[SECONDARY]**

**Status timeline** (multiple sources agree, and SDK dates corroborate):
- 2026-09-22: GPT-6 Luna (with GPT-6 Sol) introduced. **[SECONDARY]**
- 2026-09-29: DevDay 2026, Decisions API announced as a **limited preview** for select customers. No docs/pricing/limits published then. **[SECONDARY: thenewstack, digg, newsbytes, RITS]**
- 2026-10-06: **public beta**. SDK 7.30.0 "add standalone Decisions support" is dated 2026-10-06. **[SDK]+[SECONDARY]**
- 2026-10-22: **GA**. SDK 7.43.0 is dated 2026-10-22 and raises the cap 200→400. Secondary sources say "400 per request, up from 200 during the beta". The guide snippet says "The Decisions API is now generally available." **[SDK]+[DOCS-SNIPPET]+[SECONDARY]** (Some secondary sources say Oct 23.)
- So the brief's "≤200 or ≤400" conflict resolves as **200 during beta, 400 since GA**.

**Pricing**: **[DOCS-SNIPPET + SECONDARY; not verified on the pricing page itself]**
- Decisions: **$0.10 per 1M input tokens**, **$0.01 per 1M cached input**, and **no output-token charge** (many secondary sources: unite.ai, computelabs.ai, cryptobriefing, techenclave). Some mention cache-write and regional-processing / long-input multipliers. One pre-GA source (aifreeapi, Oct 10) said no GA price had been announced yet, which is outdated.
- Standard `gpt-6-luna` (Responses/Chat) per the model page snippet: $0.10 input / $0.01 cached input / $0.125 cache write / $0.50 output per 1M; long context $0.20/$0.75; Flex/Batch at 50%; Fast mode 2x. **[DOCS-SNIPPET]**
- Conflict: one secondary source said OpenAI had not clarified whether Decisions is billed like standard Luna calls. The bulk of post-GA sources say input-only billing. The official example's `output_tokens: 0` is consistent with that.

**Rate limits**: the `gpt-6-luna` model page snippet lists tier limits Build 5,000 RPM / 2M TPM, Launch 10,000 RPM / 10M TPM, Grow 30,000 RPM / 180M TPM (three-tier system, per changelog). **[DOCS-SNIPPET]** **[UNVERIFIED]** whether Decisions shares or has separate limits, and whether limits count per question.

**Latency claims**: ~150 ms per decision vs ~1.6 s for a standard Luna call, "up to 10x faster". These are vendor-reported. **[SECONDARY]**

---

## 10. Responses API / Chat Completions for decisions (brief)

- The official Responses / Chat Completions types in SDK 7.71.0 contain **no** Decisions question types. Decisions is a separate resource (`client.decisions`). **[SDK]**
- A DIY alternative is to ask a Responses/Chat model for a constrained answer and read `logprobs` / `top_logprobs`. **[UNVERIFIED]** whether `gpt-6-luna` supports logprobs. Vercel's write-up explicitly cautions that its AI SDK "Responses-based evaluation adapter" should **not** be treated as a Decisions API example. Vercel's AI Gateway also exposes a Decisions-compatible route (`https://ai-gateway.vercel.sh/v1`, docs at vercel.com/docs/ai-gateway/sdks-and-apis/openai-decisions and …/openai-chat-completions/decisions). **[SECONDARY]**

---

## 11. Implementation notes for a TS client

1. Discriminate answers by `type`. Treat `refusal` as a normal per-question outcome. Match answers to questions **by index**, because `name` may be `null` and is not guaranteed unique.
2. Preserve typed choice values. `true` (boolean) and `"true"` (string) are distinct, both in requests and in `choice` / `probabilities[].value`.
3. Validate client-side before sending: 1 to 400 questions, 2 to 255 unique choices, 2 to 10 levels, and the image URL pattern `^(data:|https?://)`. Send no unknown fields, because the request object is closed (`additionalProperties: false`). Chunk batches above 400.
4. The response has no `id`/`created`. Use the `x-request-id` header as the request identifier.
5. Retry policy: mirror the SDK (x-should-retry; 408/409/429/5xx; `retry-after-ms` > `retry-after`; cap 60 s).
6. The SDK runner's validation hints: for choice answers it checks `typeof choice === 'string'` (its ids are strings), `Number.isFinite(confidence)`, and that `probabilities` is an array of `{value: string|boolean, probability: finite number}`.

---

## Sources

Primary (verified):
- OpenAPI spec: https://github.com/openai/openai-openapi (`openapi.json`: `paths./decisions`, `components.schemas.Decision*`, `QuestionParam*`, `AnswerResource*`, `ResponseUsageResource`, `Error`, `ErrorResponse`, `/organization/usage/decisions`, `LiveDecision*`)
- npm `openai@7.71.0` (+ 7.30.0, 7.33.0, 7.34.0, 7.35.0, 7.42.0, 7.43.0, 7.50.0, 7.60.0): `resources/decisions.d.ts`, `resources/decisions.js`, `resources/shared.d.ts`, `resources/live/live.d.ts`, `client.js`, `core/error.d.ts`, `src/helpers/decisions-tool-runner.ts`, `CHANGELOG.md`

Docs pages, seen as search snippets only (fetch blocked):
- https://developers.openai.com/api/docs/guides/decisions
- https://developers.openai.com/api/reference/resources/decisions/methods/create/
- https://developers.openai.com/api/docs/models/gpt-6-luna
- https://developers.openai.com/api/docs/pricing
- https://developers.openai.com/api/docs/changelog
- https://developers.openai.com/api/docs/guides/rate-limits
- https://openai.com/index/decisions-api/
- https://pydantic.dev/docs/ai/api/models/openai_decisions/index.md (not reachable)

Secondary (snippets only):
- https://thenewstack.io/openai-decision-api-luna/
- https://techcrunch.com/2026/09/30/openais-jev-clone-could-help-the-frontier-lab-stop-its-swarming-agents
- https://rits.shanghai.nyu.edu/ai/openais-decisions-api-picks-answers-instead-of-writing-them/
- https://www.unite.ai/openai-makes-decisions-api-generally-available-with-gpt-6-luna/
- https://unite.ai/openai-releases-decisions-api-in-public-beta-powered-by-gpt-6-luna
- https://aicatchup.com/news/openai-decisions-api-public-beta
- https://www.computelabs.ai/research/2026-10-22/openai-s-decisions-api-became-generally-available-0-10-million-input-tokens-0-01
- https://cryptobriefing.com/openai-decisions-api-generally-available/
- https://www.aifreeapi.com/en/posts/openai-decisions-api
- https://www.eesel.ai/blog/openai-decisions-api
- https://mixed-news.com/en/openai-decisions-api-beta-gpt-6-luna-endpoint-table/
- https://vercel.com/docs/ai-gateway/sdks-and-apis/openai-decisions
- https://vercel.com/i/what-is-openai-decisions-api
- https://openrouter.ai/models/openai/gpt-6-luna-decisions-20261006
- (towardsdatascience practical guide: not reached)
