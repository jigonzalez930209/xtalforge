// Node entry with filesystem helpers (Task 12.3.4).
import { readFileSync } from "node:fs";
import { readFile, writeFile } from "node:fs/promises";
import { Structure, initSync } from "../pkg/xtalforge_wasm.js";

initSync({
  module: readFileSync(new URL("../pkg/xtalforge_wasm_bg.wasm", import.meta.url)),
});

/** Reads a structure from a path. */
export async function read(path) {
  const text = await readFile(path, "utf8");
  return Structure.fromText(text, path.split(".").pop() || "");
}

/** Writes a structure in CIF, POSCAR or JSON. */
export async function write(path, structure, format = "cif") {
  const text =
    format === "poscar"
      ? structure.to_poscar()
      : format === "cif"
        ? structure.to_cif()
        : structure.to_json();
  await writeFile(path, text, "utf8");
  return text.length;
}
