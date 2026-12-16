"""Threaded WebAssembly determinism check (Tasks 23.3.4 and 12.3.5).

Loads the single-threaded ``pkg`` package and the ``wasm-bindgen-rayon``
``pkg/threaded`` package in a cross-origin-isolated Chromium page, starts two
worker threads with ``initThreadPool(2)``, and checks that the exported
functions return identical results. Run through ``scripts/check-wasm-threaded.sh``
or directly with the reference virtual environment after building both
packages:

    .venv/bin/python crates/xtalforge-wasm/tests/threaded.py
"""

from __future__ import annotations

import http.server
import socketserver
import threading
from pathlib import Path

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[3]
WASM = ROOT / "crates" / "xtalforge-wasm" / "pkg"
SINGLE = WASM / "xtalforge_wasm.js"
THREADED = WASM / "threaded" / "xtalforge_wasm_threaded.js"

PAGE = """<!doctype html>
<meta charset="utf-8">
<title>xtalforge threaded wasm check</title>
<script type="module">
window.mods = {};
window.load = async function(mode) {
  const path = mode === 'threaded'
    ? '/crates/xtalforge-wasm/pkg/threaded/xtalforge_wasm_threaded.js'
    : '/crates/xtalforge-wasm/pkg/xtalforge_wasm.js';
  const mod = await import(path);
  await mod.default();
  if (mode === 'threaded') {
    await mod.initThreadPool(2);
  }
  window.mods[mode] = mod;
  return {version: mod.version(), initThreadPool: typeof mod.initThreadPool};
};
window.run = async function(mode) {
  const mod = window.mods[mode];
  const cif = await (await fetch('/docs/public/samples/Si.cif')).text();
  const summary = mod.read_structure(cif, '');
  const pxrd = mod.pxrd_info(cif, 'cu-ka', 60, 0.02);
  const supercell = mod.supercell_text(cif, 2, 2, 2);
  const structure = mod.Structure.fromCif(cif);
  const big = structure.supercell(3, 3, 3);
  const bigCif = big.to_cif();
  big.free();
  structure.free();
  return JSON.stringify({
    version: mod.version(),
    crossOriginIsolated: globalThis.crossOriginIsolated,
    nAtoms: summary.n_atoms,
    pxrd: pxrd,
    supercell: supercell,
    bigCifLength: bigCif.length,
    smallEnergy: mod.ff_energy(cif),
    bigEnergy: mod.ff_energy(bigCif),
  });
};
</script>
"""


class Handler(http.server.SimpleHTTPRequestHandler):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, directory=str(ROOT), **kwargs)

    def log_message(self, format, *args):
        return

    def end_headers(self):
        self.send_header("Cross-Origin-Opener-Policy", "same-origin")
        self.send_header("Cross-Origin-Embedder-Policy", "require-corp")
        self.send_header("Cross-Origin-Resource-Policy", "cross-origin")
        super().end_headers()

    def do_GET(self):
        if self.path.startswith("/threaded-test.html"):
            body = PAGE.encode()
            self.send_response(200)
            self.send_header("Content-Type", "text/html")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)
            return
        super().do_GET()


def evaluate(page, expression: str, argument=None):
    timeout = "new Promise((_, reject) => setTimeout(() => reject(new Error('timeout')), 60000))"
    if argument is None:
        return page.evaluate(
            f"async () => await Promise.race([({expression})(), {timeout}])"
        )
    return page.evaluate(
        f"async (arg) => await Promise.race([({expression})(arg), {timeout}])",
        argument,
    )


def main() -> int:
    for path in (SINGLE, THREADED):
        if not path.is_file():
            raise SystemExit(
                f"missing {path.relative_to(ROOT)}; run scripts/build-wasm-packages.sh full "
                "and scripts/build-wasm-threaded.sh first"
            )
    socketserver.TCPServer.allow_reuse_address = True
    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    port = server.server_address[1]
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    errors: list[str] = []
    try:
        with sync_playwright() as playwright:
            try:
                browser = playwright.chromium.launch(
                    channel="chrome",
                    headless=True,
                    args=["--disable-dev-shm-usage", "--no-sandbox"],
                )
            except Exception:
                browser = playwright.chromium.launch(
                    headless=True,
                    args=["--disable-dev-shm-usage", "--no-sandbox"],
                )
            page = browser.new_page()
            page.on("pageerror", lambda error: errors.append(str(error)))
            page.goto(f"http://127.0.0.1:{port}/threaded-test.html", timeout=30000)
            single = evaluate(page, "() => window.load('single')")
            assert single["initThreadPool"] == "undefined", "single build exposes initThreadPool"
            assert len(page.workers) == 0, "single build started Web Workers"
            single_result = json_loads(evaluate(page, "(mode) => window.run(mode)", "single"))
            threaded = evaluate(page, "() => window.load('threaded')")
            assert threaded["initThreadPool"] == "function", "threaded build has no initThreadPool"
            assert len(page.workers) == 2, f"expected 2 workers, found {len(page.workers)}"
            threaded_result = json_loads(evaluate(page, "(mode) => window.run(mode)", "threaded"))
            assert not errors, f"page errors: {errors}"
            assert single_result["crossOriginIsolated"] is True
            assert threaded_result["crossOriginIsolated"] is True
            assert single_result == threaded_result, (
                "threaded WASM results differ from single-threaded:\n"
                f"single={single_result}\nthreaded={threaded_result}"
            )
            browser.close()
    finally:
        server.shutdown()
        server.server_close()
    print(
        "OK: threaded and single-threaded WASM agree on structure, PXRD, "
        "supercell and UFF energies"
    )
    return 0


def json_loads(text: str):
    import json

    return json.loads(text)


if __name__ == "__main__":
    raise SystemExit(main())
