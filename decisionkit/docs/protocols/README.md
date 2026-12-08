# Protocol reference notes

Research notes behind the provider adapters, compiled on 2026-12-08. Each file
tags every claim with its provenance (official OpenAPI spec, official SDK
source, docs seen only as search snippets, unverified). Many vendor docs hosts
were unreachable from the research sandbox, so the adapters follow the
machine-readable sources (SDKs, OpenAPI specs) where prose docs could not be
read. Re-check against current vendor docs when an adapter misbehaves, and run
`npm run test:live` with real keys.

| File | Covers | Adapter |
|---|---|---|
| [gemini.md](gemini.md) | Gemini Decisions API (`/v1beta/decisions`), errors, Vertex | `src/providers/gemini.ts` |
| [openai.md](openai.md) | OpenAI Decisions API (`/v1/decisions`, `gpt-6-luna`) | `src/providers/openai.ts` |
| [jev.md](jev.md) | TypeSafe Jev System One API (`/v1/systemone`), gateways | `src/providers/systemone.ts` |
| [local.md](local.md) | Local servers (Ollama, Ollaya, llama.cpp, LM Studio, vLLM, SGLang, Perplexity Decider) | `src/providers/systemone.ts` presets, `openai.ts` `compat: 'vllm'` |
| [abstractions.md](abstractions.md) | How other multi-provider libraries normalize these APIs | `src/finalize.ts`, `src/types.ts` |
