#!/usr/bin/env node
// Type-checks the TypeScript examples in README.md against the sources, so
// the documentation cannot drift from the API. Each ```ts block becomes a
// module; names the prose leaves free (`decisions`, `request`, `ticket`, …)
// are declared up front, and the shorthands used in config examples
// (`{ … }`, `{ …, `, `[...]`) are replaced by declared values. A block that
// sketches shapes rather than code is fenced as ```ts sketch and skipped.
import { spawnSync } from 'node:child_process';
import { existsSync, mkdtempSync, readFileSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';

const root = resolve(dirname(fileURLToPath(import.meta.url)), '..');
const readme = readFileSync(join(root, 'README.md'), 'utf8');

const LIBRARY_VALUES = ['q', 'createDecisionClient', 'DecisionError', 'AllTargetsFailedError'];
// Names the prose leaves free, declared unless a block declares them itself.
const FREE = {
  decisions: "import('decisionkit').DecisionClient",
  request: "import('decisionkit').DecisionRequest<import('decisionkit').QuestionSet>",
  providers: "Record<string, import('decisionkit').ProviderConfig>",
  base: "import('decisionkit').DecisionClientConfig",
  route: "import('decisionkit').RouteSpec",
  pngBytes: 'Uint8Array',
  ticket: '{ id: string; subject: string; body: string }',
  rotatedKey: 'string',
  tenant: 'string',
  traceId: 'string',
  metrics: 'any',
  alertOps: 'any',
};

function main() {
  const tsc = join(root, 'node_modules/typescript/bin/tsc');
  if (!existsSync(tsc)) throw new Error(`TypeScript not found at ${tsc}; run npm install first`);
  const dir = mkdtempSync(join(tmpdir(), 'decisionkit-readme-'));
  try {
    return check(tsc, dir);
  } finally {
    rmSync(dir, { recursive: true, force: true });
  }
}

function check(tsc, dir) {
  const files = [];
  let line = 1;
  let offset = 0;
  for (const match of readme.matchAll(/```ts( sketch)?\r?\n([\s\S]*?)```/g)) {
    line += readme.slice(offset, match.index).split('\n').length - 1;
    offset = match.index;
    const startLine = line + 1; // first line of code, after the fence
    if (match[1]) continue;
    const body = match[2]
      .replace(/\{ … \}/g, 'providers')
      .replace(/\{ …, /g, '{ ...base, ')
      .replace(/\[\.\.\.\]/g, 'route');
    const imported = new Set([...body.matchAll(/import\s*\{([^}]*)\}\s*from\s*'decisionkit'/g)].flatMap((m) => m[1].split(',').map((s) => s.trim())));
    const missing = LIBRARY_VALUES.filter((name) => !imported.has(name) && !new RegExp(`\\b(?:const|let)\\s+\\{[^}]*\\b${name}\\b`).test(body));
    const declared = (name) => new RegExp(`\\b(?:const|let|var|function|class)\\s+${name}\\b|import[^;]*\\b${name}\\b`).test(body);
    const free = Object.entries(FREE)
      .filter(([name]) => !declared(name))
      .map(([name, type]) => `declare const ${name}: ${type};\n`)
      .join('');
    const prelude = `${missing.length ? `import { ${missing.join(', ')} } from 'decisionkit';\n` : ''}${free}export {};\n`;
    const name = `block-${String(startLine).padStart(4, '0')}.ts`;
    writeFileSync(join(dir, name), prelude + body);
    files.push({ name, startLine, preludeLines: prelude.split('\n').length - 1 });
  }

  writeFileSync(join(dir, 'package.json'), '{"type":"module"}');
  writeFileSync(
    join(dir, 'tsconfig.json'),
    JSON.stringify({
      compilerOptions: {
        strict: true,
        exactOptionalPropertyTypes: true,
        noEmit: true,
        module: 'NodeNext',
        moduleResolution: 'NodeNext',
        target: 'ES2022',
        lib: ['ES2022', 'DOM'],
        types: ['node'],
        typeRoots: [join(root, 'node_modules/@types')],
        skipLibCheck: true,
        paths: { decisionkit: [join(root, 'src/index.ts')], 'decisionkit/testing': [join(root, 'src/testing.ts')] },
      },
      include: ['*.ts'],
    }),
  );

  if (files.length === 0) throw new Error('no ```ts blocks found in README.md');

  // Run tsc's JS entry point with this node: no shell shim, so it works on every platform.
  const run = spawnSync(process.execPath, [tsc, '-p', join(dir, 'tsconfig.json')], { encoding: 'utf8' });
  const output = `${run.stdout ?? ''}${run.stderr ?? ''}`;
  if (run.error) throw new Error(`could not run tsc: ${run.error.message}`);

  if (run.status !== 0) {
    // Point each error at its README line.
    const byName = new Map(files.map((f) => [f.name, f]));
    const mapped = output.replace(/[^\s(]*(block-\d+\.ts)\((\d+),(\d+)\)/g, (all, name, l, c) => {
      const f = byName.get(name);
      return f ? `README.md:${f.startLine + Number(l) - 1 - f.preludeLines}:${c}` : all;
    });
    throw new Error(mapped.trim() || `tsc exited with status ${run.status} and no output`);
  }
  return files.length;
}

try {
  console.log(`ok README examples (${main()} blocks type-check)`);
} catch (error) {
  process.stderr.write(`${error.message}\n`);
  process.exitCode = 1;
}
