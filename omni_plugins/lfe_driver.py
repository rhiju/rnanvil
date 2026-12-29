#!/usr/bin/env python3
"""Persistent, batched stdin/stdout driver for LinearFoldE (beam=100, sharp turns off).

Zero fork/exec overhead after worker startup. Uses the exact stock `linearfold_e`
binary with default flags (identical to EternaJS, validator/check_design.py, and
autokit_switch Judge). Portable to Sherlock via LINEARFOLD_E / RNANVIL_LFE.
"""
from __future__ import annotations

import atexit
import os
import queue
import re
import subprocess
import threading
import weakref
from collections import OrderedDict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

_RESULT_RE = re.compile(r"^([.()]+)\s+\(\s*(-?[\d.]+)\s*\)\s*$")
_VALID_BASES = set("ACGU")


def find_linearfold_e(explicit: Optional[str] = None) -> str:
    """Locate the linearfold_e binary across local and Sherlock layouts."""
    home = os.environ.get("HOME", "")
    ghome = os.environ.get("GROUP_HOME", "")
    eng_dir = os.environ.get("RNANVIL_ENGINES_DIR", "")
    candidates = [
        explicit,
        os.environ.get("LINEARFOLD_E"),
        os.environ.get("RNANVIL_LFE"),
        os.path.join(eng_dir, "linearfold_e") if eng_dir else "",
        os.path.join(ghome, "rhiju/rnanvil/engines/linearfold_e") if ghome else "",
        os.path.join(home, "src/eterna_engines/LinearFold/linearfold_e") if home else "",
    ]
    for c in candidates:
        if c and os.path.isfile(c) and os.access(c, os.X_OK):
            return c
    raise FileNotFoundError(
        "Could not locate executable linearfold_e binary. "
        "Set LINEARFOLD_E or RNANVIL_LFE."
    )


def find_eternafold_params(explicit: Optional[str] = None) -> Optional[str]:
    """Locate EternaFoldParams.v1 if available (optional energy guidance)."""
    home = os.environ.get("HOME", "")
    ghome = os.environ.get("GROUP_HOME", "")
    eng_dir = os.environ.get("RNANVIL_ENGINES_DIR", "")
    candidates = [
        explicit,
        os.environ.get("ETERNAFOLD_PARAMS"),
        os.environ.get("RNANVIL_EFPARAMS"),
        os.path.join(eng_dir, "EternaFoldParams.v1") if eng_dir else "",
        os.path.join(ghome, "rhiju/rnanvil/engines/EternaFoldParams.v1") if ghome else "",
        os.path.join(home, "src/eterna_engines/EternaFold/parameters/EternaFoldParams.v1") if home else "",
    ]
    for c in candidates:
        if c and os.path.isfile(c):
            return c
    return None


class LinearFoldEWorker:
    """Single persistent `linearfold_e` subprocess speaking line-buffered stdin/stdout.

    LinearFold.cpp constructs a fresh BeamCKYParser per line and calls fflush(stdout)
    at the end of parse(), so persistent evaluation is 100% stateless and exact.
    """

    def __init__(self, bin_path: Optional[str] = None):
        self.bin_path = find_linearfold_e(bin_path)
        self._proc: Optional[subprocess.Popen] = None
        self.evals = 0
        self._start()

    def _start(self) -> None:
        self._kill()
        self._proc = subprocess.Popen(
            [self.bin_path],
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=subprocess.DEVNULL,
            text=True,
            bufsize=1,
        )

    def _kill(self) -> None:
        p = self._proc
        self._proc = None
        if p is not None:
            try:
                if p.stdin:
                    p.stdin.close()
            except Exception:
                pass
            try:
                if p.stdout:
                    p.stdout.close()
            except Exception:
                pass
            try:
                if p.poll() is None:
                    p.terminate()
                    p.wait(timeout=2.0)
            except Exception:
                try:
                    p.kill()
                    p.wait(timeout=2.0)
                except Exception:
                    pass

    def close(self) -> None:
        self._kill()

    def fold_batch(self, seqs: Sequence[str], chunk_size: int = 32) -> List[Tuple[str, float]]:
        """Evaluate a batch of ACGU sequences on the persistent worker.

        Writes up to `chunk_size` sequences in a single write+flush to pipeline I/O
        while staying well below OS pipe buffer limits.
        """
        if not seqs:
            return []
        results: List[Tuple[str, float]] = []
        n = len(seqs)
        pos = 0
        while pos < n:
            chunk = seqs[pos : pos + chunk_size]
            for sq in chunk:
                if not sq or (set(sq) - _VALID_BASES):
                    raise ValueError(f"Invalid RNA sequence (len={len(sq)}): {sq[:30]!r}")
            # Adaptive chunking for very long sequences to keep pipe buffers safe
            max_len = max(len(s) for s in chunk)
            if max_len > 1500 and len(chunk) > 8:
                chunk = chunk[:8]
            elif max_len > 800 and len(chunk) > 16:
                chunk = chunk[:16]

            attempt_ok = False
            chunk_res: List[Tuple[str, float]] = []
            for attempt in range(2):
                if self._proc is None or self._proc.poll() is not None:
                    self._start()
                p = self._proc
                assert p is not None and p.stdin is not None and p.stdout is not None
                try:
                    payload = "\n".join(chunk) + "\n"
                    p.stdin.write(payload)
                    p.stdin.flush()
                    chunk_res = []
                    for sq in chunk:
                        echo = p.stdout.readline()
                        pred = p.stdout.readline()
                        if not echo or not pred:
                            raise RuntimeError("EOF from linearfold_e")
                        echo_s = echo.strip()
                        if echo_s != sq:
                            raise RuntimeError(f"Protocol desync: echoed len={len(echo_s)} != expected len={len(sq)}")
                        m = _RESULT_RE.match(pred.strip())
                        if not m or len(m.group(1)) != len(sq):
                            raise RuntimeError(f"Bad linearfold_e output line: {pred[:120]!r}")
                        chunk_res.append((m.group(1), float(m.group(2))))
                    attempt_ok = True
                    break
                except Exception:
                    self._start()
                    if attempt == 1:
                        # Last resort: one-shot per sequence
                        chunk_res = []
                        for sq in chunk:
                            out = subprocess.run(
                                [self.bin_path],
                                input=sq + "\n",
                                capture_output=True,
                                text=True,
                                check=True,
                            ).stdout
                            lines = [ln.strip() for ln in out.splitlines() if ln.strip()]
                            if len(lines) < 2:
                                raise RuntimeError(f"One-shot linearfold_e failed: {out[:120]!r}")
                            m = _RESULT_RE.match(lines[-1])
                            if not m or len(m.group(1)) != len(sq):
                                raise RuntimeError(f"Bad one-shot output: {lines[-1][:120]!r}")
                            chunk_res.append((m.group(1), float(m.group(2))))
                        attempt_ok = True
            if not attempt_ok:
                raise RuntimeError("linearfold_e evaluation failed")
            results.extend(chunk_res)
            self.evals += len(chunk)
            pos += len(chunk)
        return results

    def fold(self, seq: str) -> Tuple[str, float]:
        return self.fold_batch([seq], chunk_size=1)[0]


def _pool_cleanup(ref: weakref.ReferenceType) -> None:
    pool = ref()
    if pool is not None:
        pool.close()


class LinearFoldEPool:
    """Thread-safe pool of persistent `linearfold_e` workers with LRU result cache."""

    def __init__(
        self,
        workers: int = 1,
        bin_path: Optional[str] = None,
        max_cache: int = 100_000,
    ):
        self.bin_path = find_linearfold_e(bin_path)
        self.num_workers = max(1, int(workers))
        self.max_cache = max(0, int(max_cache))
        self._workers: List[LinearFoldEWorker] = [
            LinearFoldEWorker(self.bin_path) for _ in range(self.num_workers)
        ]
        self._q: "queue.Queue[LinearFoldEWorker]" = queue.Queue()
        for w in self._workers:
            self._q.put(w)
        self._cache: "OrderedDict[str, Tuple[str, float]]" = OrderedDict()
        self._lock = threading.Lock()
        self._exec: Optional[ThreadPoolExecutor] = (
            ThreadPoolExecutor(max_workers=self.num_workers) if self.num_workers > 1 else None
        )
        self.total_folds = 0       # actual binary calls
        self.cache_hits = 0
        self._closed = False
        atexit.register(_pool_cleanup, weakref.ref(self))

    def __enter__(self) -> "LinearFoldEPool":
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        self.close()

    def close(self) -> None:
        if self._closed:
            return
        self._closed = True
        if self._exec is not None:
            self._exec.shutdown(wait=True)
            self._exec = None
        for w in self._workers:
            w.close()
        self._workers.clear()

    def _run_on_worker(self, seqs: List[str]) -> List[Tuple[str, float]]:
        w = self._q.get()
        try:
            return w.fold_batch(seqs)
        finally:
            self._q.put(w)

    def fold(self, seq: str) -> Tuple[str, float]:
        return self.fold_batch([seq])[0]

    def fold_batch(self, seqs: Sequence[str], use_cache: bool = True) -> List[Tuple[str, float]]:
        if not seqs:
            return []
        out: Dict[str, Tuple[str, float]] = {}
        missing: List[str] = []
        seen_missing = set()

        if use_cache and self.max_cache > 0:
            with self._lock:
                for sq in seqs:
                    hit = self._cache.get(sq)
                    if hit is not None:
                        self._cache.move_to_end(sq)
                        out[sq] = hit
                        self.cache_hits += 1
                    elif sq not in seen_missing:
                        seen_missing.add(sq)
                        missing.append(sq)
        else:
            for sq in seqs:
                if sq not in seen_missing:
                    seen_missing.add(sq)
                    missing.append(sq)

        if missing:
            if self.num_workers == 1 or len(missing) == 1 or self._exec is None:
                res = self._run_on_worker(missing)
                pairs = list(zip(missing, res))
            else:
                # Round-robin split for balanced load across lengths
                n_chunks = min(self.num_workers, len(missing))
                # Sort indices by length descending for LPT scheduling across workers
                order = sorted(range(len(missing)), key=lambda i: -len(missing[i]))
                buckets: List[List[str]] = [[] for _ in range(n_chunks)]
                for rank, idx in enumerate(order):
                    buckets[rank % n_chunks].append(missing[idx])
                futs = [self._exec.submit(self._run_on_worker, b) for b in buckets if b]
                pairs = []
                for b, fut in zip((b for b in buckets if b), futs):
                    pairs.extend(zip(b, fut.result()))

            with self._lock:
                self.total_folds += len(missing)
                for sq, val in pairs:
                    out[sq] = val
                    if use_cache and self.max_cache > 0:
                        self._cache[sq] = val
                        self._cache.move_to_end(sq)
                while len(self._cache) > self.max_cache:
                    self._cache.popitem(last=False)

        return [out[sq] for sq in seqs]
