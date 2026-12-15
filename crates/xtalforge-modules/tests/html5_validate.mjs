// Reports WHATWG HTML5 parse errors with parse5 (docs dependency).
import { createRequire } from "node:module";
import { fileURLToPath } from "node:url";
import path from "node:path";

const documentRoot = path.resolve(
  path.dirname(fileURLToPath(import.meta.url)),
  "../../../docs",
);
const require = createRequire(path.join(documentRoot, "package.json"));
const parse5 = require("parse5");

let html = "";
for await (const chunk of process.stdin) html += chunk;

const errors = [];
parse5.parse(html, { onParseError: (error) => errors.push(error) });
if (errors.length > 0) {
  for (const error of errors) {
    console.error(`${error.code} at ${error.startLine}:${error.startCol}`);
  }
  process.exit(1);
}
console.log("OK: 0 HTML5 parse errors");
