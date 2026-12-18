// Optional Web Worker wrapper for the heavy operations (Task 12.3.4).
// Usage: const worker = new Worker(new URL("xtalforge-wasm/js/worker.js", import.meta.url), { type: "module" });
//        worker.postMessage({ id: 1, op: "supercell", text, hint: "cif", args: [2, 2, 2] });
import init, { Structure, initSync } from "../pkg/xtalforge_wasm.js";

let ready;

async function initialize() {
  if (ready === undefined) {
    if (typeof process !== "undefined" && process.versions && process.versions.node) {
      const { readFileSync } = await import("node:fs");
      initSync({
        module: readFileSync(new URL("../pkg/xtalforge_wasm_bg.wasm", import.meta.url)),
      });
      ready = Promise.resolve();
    } else {
      ready = init();
    }
  }
  return ready;
}

/** Runs one worker request and returns the response envelope. */
export async function handle(request) {
  const { id, op, text, hint, args } = request || {};
  await initialize();
  let structure;
  let derived;
  try {
    structure = Structure.fromText(text, hint || "");
    let result;
    switch (op) {
      case "supercell":
        derived = structure.supercell(...args);
        result = derived.to_json();
        break;
      case "slab":
        derived = structure.slab(...args);
        result = derived.to_json();
        break;
      case "p1":
        derived = structure.p1();
        result = derived.to_json();
        break;
      case "pxrd":
        result = structure.pxrd();
        break;
      case "symmetry":
        result = structure.detect_symmetry(args[0]);
        break;
      default:
        throw new Error(`unknown worker operation ${op}`);
    }
    return { id, result };
  } catch (error) {
    return {
      id,
      error: String(error && error.message ? error.message : error),
    };
  } finally {
    if (derived) derived.free();
    if (structure) structure.free();
  }
}

if (typeof self !== "undefined" && typeof self.postMessage === "function") {
  self.onmessage = async (event) => {
    self.postMessage(await handle(event.data));
  };
}
