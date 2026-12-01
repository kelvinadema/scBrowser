"""Size and build time of one cell-map update (the 'umap-update' message), per point budget."""
import gzip, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "app"))
import plotly.io as pio
import app as A                     # app/app.py: builds DATA, AXES at import
from plotting import PlotSettings, build_figure

ch = A.DATA.annotation_choices(); ann = next(iter(ch)) if isinstance(ch, dict) else ch[0]
row = A.DATA.resolve_gene("MtNIN") or 0
print("annotation used:", repr(ann), "gene row:", row)
for budget in (25_000, 50_000, 100_000, 150_000):
    for mode in ("annotation", "gene"):
        s = PlotSettings(mode=mode, annotation=ann, gene_row=row if mode == "gene" else None, max_points=budget)
        t0 = time.time(); fig = build_figure(A.DATA, s, A.AXES); t1 = time.time()
        js = pio.to_json(fig).encode(); t2 = time.time()
        print(f"{budget:>7} cells  {mode:<10}  JSON {len(js)/1e6:6.1f} MB  gzip {len(gzip.compress(js, 6))/1e6:5.1f} MB  "
              f"build {t1-t0:4.2f}s  to_json {t2-t1:4.2f}s")
