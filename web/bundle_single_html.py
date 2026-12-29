#!/usr/bin/env python3
"""Bundle public/rnanvil/web/ into a single self-contained HTML file (~1.5 MB).

Uses gzip + base64 decoded natively by the browser's DecompressionStream("gzip")
API (Chrome 80+, Safari 16.4+, Firefox 113+) and Emscripten's { wasmBinary }
option — zero external requests, zero fetch(), works over both http(s):// and file://.

Parallel isolated Blob Web Workers are used by default, with an automatic
single-threaded main-thread fallback if a strict file:// policy blocks Blob workers.

Usage:
  python3 web/bundle_single_html.py [--out web/rnanvil_standalone.html]
"""
from __future__ import annotations

import argparse
import base64
import gzip
import re
from pathlib import Path

WEB_DIR = Path(__file__).resolve().parent
REPO_ROOT = WEB_DIR.parent

BOOTSTRAP_JS = r"""/* RNAnvil Standalone Runtime (zero-fetch, gzip+base64 -> DecompressionStream -> Blob Web Workers) */
"use strict";
(function () {
  const b64Cache = {};
  const textCache = {};
  const bytesCache = {};

  function b64ToBytes(b64) {
    const bin = atob(b64.replace(/\s+/g, ""));
    const out = new Uint8Array(bin.length);
    for (let i = 0; i < bin.length; i++) out[i] = bin.charCodeAt(i);
    return out;
  }

  async function gunzipId(id) {
    if (bytesCache[id]) return bytesCache[id];
    const el = document.getElementById(id);
    if (!el) throw new Error("Missing embedded asset: " + id);
    if (typeof DecompressionStream !== "function") {
      throw new Error("This browser lacks DecompressionStream('gzip'). Use Chrome 80+, Safari 16.4+, or Firefox 113+.");
    }
    const raw = b64Cache[id] || (b64Cache[id] = b64ToBytes(el.textContent || ""));
    const stream = new Blob([raw]).stream().pipeThrough(new DecompressionStream("gzip"));
    const buf = new Uint8Array(await new Response(stream).arrayBuffer());
    bytesCache[id] = buf;
    return buf;
  }

  async function gunzipText(id) {
    if (textCache[id]) return textCache[id];
    const bytes = await gunzipId(id);
    const txt = new TextDecoder("utf-8").decode(bytes);
    textCache[id] = txt;
    return txt;
  }

  async function getAsset(which) {
    const isV2 = which === "v2";
    const glue = await gunzipText(isV2 ? "rnanvil-glue-v2-gz" : "rnanvil-glue-v1-gz");
    const wasm = await gunzipId(isV2 ? "rnanvil-wasm-v2-gz" : "rnanvil-wasm-v1-gz");
    return { glue, wasm };
  }

  const BLOB_WORKER_SRC = `
"use strict";
let modV1 = null, modV2 = null, initV1 = null, initV2 = null;
function installProgress() {
  globalThis.__rnanvilOnProgress = function (evals, bp, gap, elapsed_s, stage, best_seq) {
    self.postMessage({ type: "progress", evals, bp, gap, elapsed_s, stage, best_seq });
  };
}
function callJson(mod, fnName, argTypes, args) {
  const ptr = mod.ccall(fnName, "string", argTypes, args);
  return JSON.parse(ptr || "{}");
}
function makeInstantiate(wasmBytes) {
  return function (info, receiveInstance) {
    WebAssembly.instantiate(new Uint8Array(wasmBytes), info).then(
      function (out) { receiveInstance(out.instance, out.module); },
      function (err) { self.postMessage({ type: "error", error: "WASM instantiate failed: " + (err && err.message ? err.message : String(err)) }); }
    );
    return {};
  };
}
async function ensure(which, glue, wasmBytes) {
  installProgress();
  if (which === "v2") {
    if (modV2) return modV2;
    if (!initV2) {
      const factory = new Function(glue + "\\nreturn createRNAnvilV2Module;")();
      initV2 = factory({ instantiateWasm: makeInstantiate(wasmBytes) }).then((m) => (modV2 = m)).catch((e) => { initV2 = null; throw e; });
    }
    return initV2;
  }
  if (modV1) return modV1;
  if (!initV1) {
    const factory = new Function(glue + "\\nreturn createRNAnvilModule;")();
    initV1 = factory({ instantiateWasm: makeInstantiate(wasmBytes) }).then((m) => (modV1 = m)).catch((e) => { initV1 = null; throw e; });
  }
  return initV1;
}
self.onmessage = async function (ev) {
  const msg = ev.data || {};
  try {
    if (msg.type === "__load_module") {
      await ensure(msg.which, msg.glue, msg.wasmBytes);
      self.postMessage({ type: "__loaded", which: msg.which, reqId: msg.reqId });
      return;
    }
    if (msg.type === "init") {
      const m = await ensure("v1");
      self.postMessage({ type: "ready", info: callJson(m, "rnanvil_info_json", [], []) });
      return;
    }
    if (msg.type === "eval") {
      const p = msg.puzzle || {};
      const m = await ensure(p.folder === "Vienna2" ? "v2" : "v1");
      self.postMessage({
        type: "eval_result",
        result: callJson(m, "rnanvil_eval_json", ["string", "string"], [JSON.stringify(p), String(msg.seq || "")]),
      });
      return;
    }
    if (msg.type === "solve") {
      const p = msg.puzzle || {};
      self.postMessage({ type: "status", text: p.folder === "Vienna2" ? "Loading Vienna2 WASM module..." : "Initializing solver..." });
      const m = await ensure(p.folder === "Vienna2" ? "v2" : "v1");
      self.postMessage({ type: "status", text: "Solving..." });
      const rawInit = Array.isArray(msg.init_seqs) ? msg.init_seqs : (msg.initSeq ? [msg.initSeq] : []);
      const init = rawInit.map(String).filter(Boolean).slice(0, 12);
      const opts = {
        seconds: Number(msg.seconds || 15), seed: Number(msg.seed || 0),
        worker_id: Number(msg.worker_id || 0), init_seqs: init,
        polish_only: !!msg.polish_only, run_finishers: msg.run_finishers !== false,
        relay_waves: Number(msg.relay_waves || 1),
      };
      if (msg.pool && typeof msg.pool === "object") opts.pool = msg.pool;
      const json = JSON.stringify(p);
      const res = m._rnanvil_solve_v2_json
        ? callJson(m, "rnanvil_solve_v2_json", ["string", "string"], [json, JSON.stringify(opts)])
        : callJson(m, m._rnanvil_solve_seeded_json ? "rnanvil_solve_seeded_json" : "rnanvil_solve_json",
            ["string", "number", "number", "string"], [json, opts.seconds, opts.seed, init[0] || ""]);
      self.postMessage({ type: "solve_result", result: res });
      return;
    }
  } catch (err) {
    self.postMessage({ type: "error", error: err && err.message ? err.message : String(err) });
  }
};
`;

  let sharedBlobUrl = null;
  let blobBlocked = false;
  let mainModV1 = null;
  let mainModV2 = null;

  function getBlobUrl() {
    if (!sharedBlobUrl) {
      sharedBlobUrl = URL.createObjectURL(new Blob([BLOB_WORKER_SRC], { type: "application/javascript" }));
    }
    return sharedBlobUrl;
  }

  class InlineFallbackWorker {
    constructor() {
      this.onmessage = null;
      this.onerror = null;
      this._dead = false;
    }
    _emit(data) {
      if (!this._dead && typeof this.onmessage === "function") this.onmessage({ data });
    }
    async _ensure(which) {
      const selfRef = this;
      globalThis.__rnanvilOnProgress = function (evals, bp, gap, elapsed_s, stage, best_seq) {
        selfRef._emit({ type: "progress", evals, bp, gap, elapsed_s, stage, best_seq });
      };
      const makeInst = (bytes) => (info, receiveInstance) => {
        WebAssembly.instantiate(bytes.slice(), info).then(
          (out) => receiveInstance(out.instance, out.module),
          (err) => selfRef._emit({ type: "error", error: "WASM instantiate failed: " + (err && err.message ? err.message : String(err)) })
        );
        return {};
      };
      if (which === "v2") {
        if (mainModV2) return mainModV2;
        const { glue, wasm } = await getAsset("v2");
        const factory = new Function(glue + "\nreturn createRNAnvilV2Module;")();
        mainModV2 = await factory({ instantiateWasm: makeInst(wasm) });
        return mainModV2;
      }
      if (mainModV1) return mainModV1;
      const { glue, wasm } = await getAsset("v1");
      const factory = new Function(glue + "\nreturn createRNAnvilModule;")();
      mainModV1 = await factory({ instantiateWasm: makeInst(wasm) });
      return mainModV1;
    }
    postMessage(msg) {
      setTimeout(async () => {
        if (this._dead) return;
        try {
          if (msg.type === "init") {
            const m = await this._ensure("v1");
            this._emit({ type: "ready", info: JSON.parse(m.ccall("rnanvil_info_json", "string", [], []) || "{}") });
          } else if (msg.type === "eval") {
            const p = msg.puzzle || {};
            const m = await this._ensure(p.folder === "Vienna2" ? "v2" : "v1");
            const r = JSON.parse(m.ccall("rnanvil_eval_json", "string", ["string", "string"], [JSON.stringify(p), String(msg.seq || "")]) || "{}");
            this._emit({ type: "eval_result", result: r });
          } else if (msg.type === "solve") {
            const p = msg.puzzle || {};
            this._emit({ type: "status", text: p.folder === "Vienna2" ? "Loading Vienna2 (main-thread fallback)..." : "Solving (main-thread fallback)..." });
            const m = await this._ensure(p.folder === "Vienna2" ? "v2" : "v1");
            const rawInit = Array.isArray(msg.init_seqs) ? msg.init_seqs : (msg.initSeq ? [msg.initSeq] : []);
            const init = rawInit.map(String).filter(Boolean).slice(0, 12);
            const opts = {
              seconds: Number(msg.seconds || 15), seed: Number(msg.seed || 0),
              worker_id: Number(msg.worker_id || 0), init_seqs: init,
              polish_only: !!msg.polish_only, run_finishers: msg.run_finishers !== false,
              relay_waves: Number(msg.relay_waves || 1),
            };
            if (msg.pool && typeof msg.pool === "object") opts.pool = msg.pool;
            const json = JSON.stringify(p);
            const r = JSON.parse(
              (m._rnanvil_solve_v2_json
                ? m.ccall("rnanvil_solve_v2_json", "string", ["string", "string"], [json, JSON.stringify(opts)])
                : m.ccall(m._rnanvil_solve_seeded_json ? "rnanvil_solve_seeded_json" : "rnanvil_solve_json",
                    "string", ["string", "number", "number", "string"], [json, opts.seconds, opts.seed, init[0] || ""])) || "{}"
            );
            this._emit({ type: "solve_result", result: r });
          }
        } catch (err) {
          this._emit({ type: "error", error: err && err.message ? err.message : String(err) });
        }
      }, 20);
    }
    terminate() {
      this._dead = true;
    }
  }

  class ProxyWorker {
    constructor() {
      this.onmessage = null;
      this.onerror = null;
      this._dead = false;
      this._loaded = { v1: false, v2: false };
      this._loadWaiters = {};
      this._nextReq = 1;
      this._queue = Promise.resolve();
      this._fallback = null;
      this._readySeen = false;
      this._real = null;

      if (blobBlocked || typeof Worker !== "function") {
        this._fallback = new InlineFallbackWorker();
        return;
      }
      try {
        const w = new Worker(getBlobUrl());
        this._real = w;
        w.onmessage = (ev) => {
          if (this._dead) return;
          const d = ev.data || {};
          if (d.type === "__loaded") {
            this._loaded[d.which] = true;
            const fn = this._loadWaiters[d.reqId];
            if (fn) { delete this._loadWaiters[d.reqId]; fn(); }
            return;
          }
          if (d.type === "ready") this._readySeen = true;
          if (typeof this.onmessage === "function") this.onmessage(ev);
        };
        w.onerror = (err) => {
          if (this._dead) return;
          if (!this._readySeen) {
            blobBlocked = true;
            try { w.terminate(); } catch (_) {}
            this._real = null;
            this._fallback = new InlineFallbackWorker();
            this._fallback.onmessage = this.onmessage;
            this._fallback.onerror = this.onerror;
            this._fallback.postMessage({ type: "init" });
            return;
          }
          if (typeof this.onerror === "function") this.onerror(err);
        };
      } catch (_) {
        blobBlocked = true;
        this._fallback = new InlineFallbackWorker();
      }
    }
    async _ensureLoaded(which) {
      if (this._dead || this._loaded[which] || !this._real) return;
      const { glue, wasm } = await getAsset(which);
      if (this._dead || !this._real) return;
      const copy = wasm.slice().buffer;
      const reqId = this._nextReq++;
      await new Promise((resolve) => {
        this._loadWaiters[reqId] = resolve;
        this._real.postMessage({ type: "__load_module", which, glue, wasmBytes: copy, reqId }, [copy]);
      });
    }
    postMessage(msg) {
      if (this._dead) return;
      if (this._fallback) {
        this._fallback.onmessage = this.onmessage;
        this._fallback.onerror = this.onerror;
        this._fallback.postMessage(msg);
        return;
      }
      this._queue = this._queue.then(async () => {
        if (this._dead || !this._real) return;
        try {
          if (msg.type === "init") {
            await this._ensureLoaded("v1");
          } else if (msg.type === "eval" || msg.type === "solve") {
            const which = (msg.puzzle && msg.puzzle.folder === "Vienna2") ? "v2" : "v1";
            await this._ensureLoaded(which);
          }
          if (!this._dead && this._real) this._real.postMessage(msg);
        } catch (err) {
          if (!this._dead && typeof this.onmessage === "function") {
            this.onmessage({ data: { type: "error", error: err && err.message ? err.message : String(err) } });
          }
        }
      });
    }
    terminate() {
      this._dead = true;
      if (this._real) { try { this._real.terminate(); } catch (_) {} this._real = null; }
      if (this._fallback) { this._fallback.terminate(); this._fallback = null; }
    }
  }

  window.__RNANVIL_STANDALONE__ = {
    createWorker() { return new ProxyWorker(); },
  };
})();
"""


def _gzip_best(data: bytes) -> bytes:
    """Zopfli when available: ordinary gzip output, just packed harder.

    It is a build-time cost only - DecompressionStream("gzip") in the browser
    reads the result with no change at all, so this is free size on the wire.
    """
    try:
        import zopfli.gzip  # type: ignore
    except ImportError:
        return gzip.compress(data, compresslevel=9, mtime=0)
    gz = zopfli.gzip.compress(data)
    # Never ship the bigger of the two.
    plain = gzip.compress(data, compresslevel=9, mtime=0)
    return gz if len(gz) <= len(plain) else plain


def gzip_b64(data: bytes) -> str:
    return base64.b64encode(_gzip_best(data)).decode("ascii")


def esc_script(js: str) -> str:
    return js.replace("</script", "<\\/script").replace("</SCRIPT", "<\\/SCRIPT")


def esc_style(css: str) -> str:
    return css.replace("</style", "<\\/style").replace("</STYLE", "<\\/STYLE")


def inline_licenses(html: str) -> str:
    """Replace the footer's license links with the full texts.

    A standalone file travels on its own -- emailed, on a USB stick -- so the
    relative links to LICENSE.txt / THIRD_PARTY_LICENSES.txt that work on the
    served site resolve to nothing here. MIT (Autokit) and BSD-3
    (EternaFold/CONTRAfold) both require the notice to accompany the binary, so
    the texts are embedded instead of linked.
    """
    start, end = "<!--LICENSE_TEXT_START-->", "<!--LICENSE_TEXT_END-->"
    i, j = html.find(start), html.find(end)
    if i < 0 or j < 0:
        raise SystemExit("FAIL: license markers missing from index.html")
    parts = []
    for title, path in (("RNAnvil", REPO_ROOT / "LICENSE"),
                        ("Third-party notices", REPO_ROOT / "THIRD_PARTY_LICENSES.md")):
        if not path.exists():
            raise SystemExit(f"FAIL: {path} not found; cannot embed notices")
        text = path.read_text(encoding="utf-8")
        text = text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
        parts.append(f"      <p class=\"footer-note\"><strong>{title}</strong></p>\n"
                     f"      <pre>{text}</pre>")
    return html[:i + len(start)] + "\n" + "\n".join(parts) + "\n      " + html[j:]


def build_standalone(out_path: Path) -> None:
    html = (WEB_DIR / "index.html").read_text(encoding="utf-8")
    html = inline_licenses(html)
    css = (WEB_DIR / "style.css").read_text(encoding="utf-8")
    presets_js = (WEB_DIR / "presets.js").read_text(encoding="utf-8")
    lib_path = WEB_DIR / "library.js"
    library_js = lib_path.read_text(encoding="utf-8") if lib_path.exists() else ""
    app_js = (WEB_DIR / "app.js").read_text(encoding="utf-8")

    assets = {
        "rnanvil-glue-v1-gz": (WEB_DIR / "wasm" / "rnanvil.js").read_bytes(),
        "rnanvil-wasm-v1-gz": (WEB_DIR / "wasm" / "rnanvil.wasm").read_bytes(),
        "rnanvil-glue-v2-gz": (WEB_DIR / "wasm" / "rnanvil_v2.js").read_bytes(),
        "rnanvil-wasm-v2-gz": (WEB_DIR / "wasm" / "rnanvil_v2.wasm").read_bytes(),
    }
    data_blocks = "\n".join(
        f'  <script type="text/plain" id="{aid}">{gzip_b64(raw)}</script>'
        for aid, raw in assets.items()
    )

    # Inline stylesheet
    html, n_css = re.subn(
        r'<link\s+rel="stylesheet"\s+href="style\.css(?:\?[^"]*)?"\s*/?>',
        lambda _: f"<style>\n{esc_style(css)}\n</style>",
        html,
    )
    assert n_css == 1, f"Expected 1 style.css link, found {n_css}"

    # Inline presets + data payloads + standalone bootstrap
    html, n_pre = re.subn(
        r'<script\s+src="presets\.js(?:\?[^"]*)?"\s*></script>',
        lambda _: (
            f"{data_blocks}\n"
            f"  <script>\n{esc_script(presets_js)}\n  </script>\n"
            f"  <script>\n{esc_script(BOOTSTRAP_JS)}\n  </script>"
        ),
        html,
    )
    assert n_pre == 1, f"Expected 1 presets.js script tag, found {n_pre}"

    # Offline puzzle library (optional - absent until build_library.py is run)
    html, n_lib = re.subn(
        r'<script\s+src="library\.js(?:\?[^"]*)?"\s*></script>',
        lambda _: (f"<script>\n{esc_script(library_js)}\n</script>" if library_js else ""),
        html,
    )
    assert n_lib <= 1, f"Expected at most 1 library.js script tag, found {n_lib}"

    # Inline app.js
    html, n_app = re.subn(
        r'<script\s+src="app\.js(?:\?[^"]*)?"\s*></script>',
        lambda _: f"<script>\n{esc_script(app_js)}\n</script>",
        html,
    )
    assert n_app == 1, f"Expected 1 app.js script tag, found {n_app}"

    # Sanity checks: zero remaining external stylesheet/script refs
    assert not re.search(r'<script[^>]+src=', html, re.I), "Found leftover external <script src=...>"
    assert not re.search(r'<link[^>]+rel="stylesheet"', html, re.I), "Found leftover external stylesheet link"

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(html, encoding="utf-8")
    size = out_path.stat().st_size
    print(f"STANDALONE_OK: {out_path} ({size:,} bytes, {size / (1024 * 1024):.2f} MiB)")


def main() -> int:
    ap = argparse.ArgumentParser(description="Bundle RNAnvil Web into a single standalone HTML file.")
    ap.add_argument("--out", default=str(WEB_DIR / "rnanvil_standalone.html"))
    args = ap.parse_args()
    build_standalone(Path(args.out))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
