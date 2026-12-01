"""Logs slow server work to stderr, which Posit Connect shows in the content's logs.

Threshold in seconds: SCBROWSER_SLOW_LOG (default 0.5; 0 logs every call). At startup it also logs the
container's CPU/memory limits, the BLAS thread pools and a cold read speed for expr.h5, because those
decide how fast gene-set scores, heatmaps and fate curves run on the host.
"""

from __future__ import annotations

import functools
import os
import sys
import time

THRESHOLD = float(os.environ.get("SCBROWSER_SLOW_LOG", "0.5"))


def log(msg: str) -> None:
    print(f"[timing] {msg}", file=sys.stderr, flush=True)


def _n_genes(args) -> str:
    lists = [a for a in args if isinstance(a, list)]
    return f" ({len(lists[0])} genes)" if lists else ""


def instrument(cls, name: str) -> None:
    fn = getattr(cls, name)

    @functools.wraps(fn)
    def wrapper(*args, **kwargs):
        t0 = time.perf_counter()
        try:
            return fn(*args, **kwargs)
        finally:
            dt = time.perf_counter() - t0
            if dt >= THRESHOLD:
                log(f"slow {cls.__name__}.{name} {dt:.2f}s{_n_genes(args[1:])}")

    setattr(cls, name, wrapper)


def _read(path: str) -> str:
    try:
        return open(path).read().strip()
    except OSError:
        return "n/a"


def warm_page_cache(path, chunk_mb: int = 64) -> None:
    """Reads a file once, sequentially, in a background thread so later random gene reads come from RAM.

    On by default only on Posit Connect (it injects CONNECT_SERVER); SCBROWSER_WARM_CACHE=1/0 overrides.
    Plain file reads only (no pandas/pyarrow in the thread)."""
    flag = os.environ.get("SCBROWSER_WARM_CACHE")
    if not (flag == "1" or (flag is None and "CONNECT_SERVER" in os.environ)):
        return
    import threading

    def run():
        t0, total = time.perf_counter(), 0
        try:
            with open(path, "rb", buffering=0) as f:
                while block := f.read(chunk_mb << 20):
                    total += len(block)
        except OSError as e:
            log(f"cache warm-up failed: {e}")
            return
        dt = time.perf_counter() - t0
        log(f"cache warm-up read {total / 1e9:.1f} GB in {dt:.0f}s ({total / 1e6 / max(dt, 1e-9):.0f} MB/s); "
            f"memory.current now {_read('/sys/fs/cgroup/memory.current')}")

    threading.Thread(target=run, name="warm-page-cache", daemon=True).start()


def environment_report(data) -> None:
    try:
        cpus = len(os.sched_getaffinity(0))
    except AttributeError:
        cpus = os.cpu_count()
    log(f"cpus visible {cpus}, cgroup cpu.max {_read('/sys/fs/cgroup/cpu.max')}, "
        f"memory.max {_read('/sys/fs/cgroup/memory.max')}, memory.current {_read('/sys/fs/cgroup/memory.current')}")
    try:
        from threadpoolctl import threadpool_info
        pools = {f"{p.get('internal_api')}": p.get("num_threads") for p in threadpool_info()}
        log(f"BLAS/OpenMP thread pools {pools}")
    except Exception as e:  # threadpoolctl comes with scikit-learn
        log(f"threadpool info unavailable: {e}")
    try:
        import numpy as np
        rows = np.random.default_rng(0).choice(data.n_genes, size=min(40, data.n_genes), replace=False)
        t0 = time.perf_counter()
        for r in rows:
            data.expression.__wrapped__(data, int(r)) if hasattr(data.expression, "__wrapped__") else data.expression(int(r))
        dt = time.perf_counter() - t0
        log(f"cold expr.h5 read {1000 * dt / len(rows):.1f} ms/gene over {len(rows)} random genes")
    except Exception as e:
        log(f"read probe failed: {e}")
