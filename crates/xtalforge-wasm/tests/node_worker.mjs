// L0 contract for the Node entry and Web Worker wrapper (Task 24.14.7).
import assert from "node:assert/strict";
import fs from "node:fs/promises";
import os from "node:os";
import path from "node:path";
import { fileURLToPath } from "node:url";
import { read, write } from "../js/node.js";
import { handle } from "../js/worker.js";

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "../../..");
const source = path.join(root, "docs/public/samples/Si.cif");
const cif = await fs.readFile(source, "utf8");
const temporary = await fs.mkdtemp(path.join(os.tmpdir(), "xtalforge-node-"));

try {
  const structure = await read(source);
  assert.equal(structure.formula, "Si8");
  assert.equal(structure.nAtoms, 8);
  assert.equal(structure.nSites, 1);

  for (const [format, name] of [
    ["cif", "Si.cif"],
    ["poscar", "Si.vasp"],
    ["json", "Si.json"],
  ]) {
    const target = path.join(temporary, name);
    const written = await write(target, structure, format);
    const text = await fs.readFile(target, "utf8");
    assert.equal(written, text.length);
    if (format === "json") {
      const document = JSON.parse(text);
      assert.equal(document.schema_version, 1);
    } else {
      const restored = await read(target);
      assert.equal(restored.nAtoms, 8);
      restored.free();
    }
  }
  await assert.rejects(read(path.join(temporary, "missing.cif")), /ENOENT/);

  const clone = (request) => handle(request);
  const supercell = await clone({
    id: 1,
    op: "supercell",
    text: cif,
    hint: "cif",
    args: [2, 2, 1],
  });
  assert.equal(supercell.id, 1);
  assert.equal(supercell.result, structure.supercell(2, 2, 1).to_json());

  const slab = await clone({
    id: 2,
    op: "slab",
    text: cif,
    hint: "cif",
    args: [1, 0, 0, 2, 10],
  });
  assert.equal(slab.id, 2);
  assert.equal(slab.result, structure.slab(1, 0, 0, 2, 10).to_json());

  const p1 = await clone({ id: 3, op: "p1", text: cif, hint: "cif", args: [] });
  assert.equal(p1.id, 3);
  assert.equal(p1.result, structure.p1().to_json());

  const pxrd = await clone({ id: 4, op: "pxrd", text: cif, hint: "cif", args: [] });
  assert.equal(pxrd.id, 4);
  assert.equal(pxrd.result, structure.pxrd());

  const symmetry = await clone({
    id: 5,
    op: "symmetry",
    text: cif,
    hint: "cif",
    args: [0.001],
  });
  assert.equal(symmetry.id, 5);
  assert.equal(symmetry.result, structure.detect_symmetry(0.001));

  const unknown = await clone({ id: 6, op: "bogus", text: cif, hint: "cif", args: [] });
  assert.equal(unknown.id, 6);
  assert.match(unknown.error, /unknown worker operation bogus/);

  const malformed = await clone({ id: 7, op: "p1", text: "not a cif", hint: "cif", args: [] });
  assert.equal(malformed.id, 7);
  assert.equal(typeof malformed.error, "string");
  assert.ok(malformed.error.length > 0);
  structure.free();
} finally {
  await fs.rm(temporary, { recursive: true, force: true });
}

console.log("OK: node_entry and wasm_worker contracts");
