#!/usr/bin/env bash
# Packs the library, installs the tarball into a throwaway consumer project and
# checks that it works as a dependency: ESM import of both entry points at
# runtime, and type-checking against the published .d.ts files (NodeNext and
# Bundler resolution); also under Bun and Deno when they are installed.
set -euo pipefail

here="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT

cd "$here"
tarball="$(npm pack --silent --pack-destination "$work" | tail -n 1)"

mkdir -p "$work/app"
cd "$work/app"
cat > package.json <<'JSON'
{ "name": "consumer", "private": true, "type": "module" }
JSON
npm install --silent --no-audit --no-fund "$work/$tarball"
ln -s "$here/node_modules/typescript" node_modules/typescript

cat > app.ts <<'TS'
import { createDecisionClient, q, type DecisionResult } from 'decisionkit';
import { answer, createMockProvider } from 'decisionkit/testing';

const primary = createMockProvider({ failures: ['overloaded'] });
const backup = createMockProvider({ respond: () => ({ spam: answer.boolean(0.97) }) });
const client = createDecisionClient({ providers: { primary, backup }, route: ['primary', 'backup'], retry: { maxRetries: 0 } });

const result = await client.decide({ input: 'Win a free cruise!!!', questions: { spam: q.boolean('Is this spam?') } });
const typed: DecisionResult<{ spam: ReturnType<typeof q.boolean> }> = result;
const p: number = result.answers.spam.probability;
if (typed.provider !== 'backup' || p !== 0.97) throw new Error(`unexpected result ${JSON.stringify(result)}`);
console.log('ok', result.target, p);
TS

cat > tsconfig.json <<'JSON'
{
  "compilerOptions": {
    "target": "ES2022", "module": "NodeNext", "moduleResolution": "NodeNext",
    "strict": true, "exactOptionalPropertyTypes": true, "skipLibCheck": false,
    "lib": ["ES2023", "DOM"], "types": [], "outDir": "out"
  },
  "files": ["app.ts"]
}
JSON
node_modules/typescript/bin/tsc -p tsconfig.json
node out/app.js

# The same types under Bundler resolution (extensionless consumers, Vite, etc.).
cat > tsconfig.bundler.json <<'JSON'
{
  "compilerOptions": {
    "target": "ES2022", "module": "ESNext", "moduleResolution": "Bundler",
    "strict": true, "exactOptionalPropertyTypes": true, "skipLibCheck": false,
    "lib": ["ES2023", "DOM"], "types": [], "noEmit": true
  },
  "files": ["app.ts"]
}
JSON
node_modules/typescript/bin/tsc -p tsconfig.bundler.json
echo 'ok types (NodeNext, Bundler)'

# Other runtimes, when installed: the same app runs (and, for Deno, type-checks)
# from the installed package. Skipped silently where the runtime is missing.
if command -v bun >/dev/null 2>&1; then
  bun run app.ts | sed 's/^/bun: /'
fi
if command -v deno >/dev/null 2>&1; then
  echo '{ "nodeModulesDir": "manual" }' > deno.json
  deno check app.ts
  deno run --allow-read --allow-env app.ts | sed 's/^/deno: /'
fi
