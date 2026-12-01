"""Baseline timings of the heavy server calls (run on a compute node; compare with the Connect logs)."""
import os, sys, time
from pathlib import Path
os.environ.setdefault("SCBROWSER_SLOW_LOG", "0")
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "app"))
import numpy as np
import app as A          # logs the environment report on import

rng = np.random.default_rng(1)
for n in (200, 3000):
    rows = [int(r) for r in rng.choice(A.DATA.n_genes, size=n, replace=False)]
    t0 = time.perf_counter(); A.SCORER.score(rows); print(f"score {n} genes: {time.perf_counter()-t0:.2f}s", flush=True)
rows = [int(r) for r in rng.choice(A.DATA.n_genes, size=200, replace=False)]
if A.HEATMAP is not None:
    t0 = time.perf_counter(); A.HEATMAP.build(rows, "ch5_tissue", False, None, "z", 6)
    print(f"heatmap 200 genes (cold): {time.perf_counter()-t0:.2f}s", flush=True)
    t0 = time.perf_counter(); A.HEATMAP.build(rows, "ch5_tissue", False, None, "z", 6)
    print(f"heatmap 200 genes (warm): {time.perf_counter()-t0:.2f}s", flush=True)
