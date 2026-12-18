// Remote fetchers, WASM initialization and the object constructors (Task 24.14.1).
//
// Usage: node crates/xtalforge-wasm/tests/remote.mjs (from the repository root).
import assert from 'node:assert/strict';
import crypto from 'node:crypto';
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import zlib from 'node:zlib';

const here = path.dirname(fileURLToPath(import.meta.url));
const root = path.resolve(here, '../../..');
const pkg = path.join(root, 'crates/xtalforge-wasm/pkg');
const wasm = fs.readFileSync(path.join(pkg, 'xtalforge_wasm_bg.wasm'));
const moduleUrl = pathToFileURL(path.join(pkg, 'xtalforge_wasm.js')).href;
const cif = fs.readFileSync(path.join(root, 'tests/corpus/simple/Si.cif'), 'utf8');

// The asynchronous default init and the synchronous init both load the module.
const asyncModule = await import(`${moduleUrl}?async-init`);
const asyncInit = await asyncModule.default({ module_or_path: wasm });
assert.ok(asyncInit.memory instanceof WebAssembly.Memory, 'default init returns the exports');
const syncModule = await import(`${moduleUrl}?sync-init`);
const syncInit = syncModule.initSync({ module: wasm });
assert.ok(syncInit.memory instanceof WebAssembly.Memory, 'initSync returns the exports');

const structure = asyncModule.Structure.fromText(cif, 'cif');
assert.equal(structure.formula, 'Si8');
assert.equal(structure.nAtoms, 8);
assert.equal(structure.nSites, 1);
structure.free();
assert.throws(() => asyncModule.Structure.fromText('not a structure', 'cif'));

const document = new asyncModule.WasmDocument(cif);
const summary = document.summary();
assert.equal(summary.formula, 'Si8');
assert.equal(summary.n_atoms, 8);
assert.equal(typeof document.to_cif(), 'string');
document.free();

const cod = fs.readFileSync(
  path.join(root, 'crates/xtalforge/tests/fixtures/remote/cod-1000041.cif'),
  'utf8',
);
const optimade = fs.readFileSync(
  path.join(root, 'crates/xtalforge/tests/fixtures/remote/optimade-mp-149.json'),
  'utf8',
);
const payload = 'bundle payload\n';
const gzip = zlib.gzipSync(Buffer.from(payload));
const digest = crypto.createHash('sha256').update(payload).digest('hex');

const responses = new Map([
  [
    'https://www.crystallography.net/cod/1000041.cif',
    { text: cod },
  ],
  [
    'https://example.invalid/structures?filter=id%3D%22mp-149%22',
    { text: optimade },
  ],
  [
    'https://example.invalid/bundle.json.gz',
    { bytes: gzip.buffer.slice(gzip.byteOffset, gzip.byteOffset + gzip.byteLength) },
  ],
]);
const originalFetch = globalThis.fetch;
globalThis.fetch = async (url) => {
  const entry = responses.get(String(url));
  if (!entry) {
    return { ok: false, text: async () => '', arrayBuffer: async () => new ArrayBuffer(0) };
  }
  return {
    ok: true,
    text: async () => entry.text ?? '',
    arrayBuffer: async () => entry.bytes ?? new ArrayBuffer(0),
  };
};
try {
  const codResult = JSON.parse(await asyncModule.fetch_cod('1000041'));
  assert.equal(codResult.schema_version, 1);
  assert.equal(codResult.structure.sites.length, 2);
  assert.deepEqual(
    codResult.structure.sites.map((site) => site.element),
    ['Na', 'Cl'],
  );
  assert.equal(codResult.structure.lattice[0][0], 5.62);

  const optimadeResult = JSON.parse(
    await asyncModule.fetch_optimade(
      'https://example.invalid/structures?filter=id%3D%22mp-149%22',
    ),
  );
  assert.equal(optimadeResult.structures.length, 1);
  assert.equal(optimadeResult.structures[0].id, 'mp-149');
  assert.equal(optimadeResult.structures[0].source, 'optimade');
  const optimadeStructure = optimadeResult.structures[0].structure.structure;
  assert.equal(optimadeStructure.sites.length, 2);
  assert.ok(optimadeStructure.sites.every((site) => site.element === 'Si'));

  const bundle = await asyncModule.fetch_data_bundle(
    'https://example.invalid/bundle.json.gz',
    digest,
  );
  assert.equal(bundle, payload);

  await assert.rejects(
    asyncModule.fetch_data_bundle('https://example.invalid/bundle.json.gz', '0'.repeat(64)),
    /checksum|digest|SHA-256/i,
  );
  await assert.rejects(asyncModule.fetch_cod('99'), /fetch failed/);
} finally {
  globalThis.fetch = originalFetch;
}

console.log('OK: WASM init, constructors and remote fetchers');
