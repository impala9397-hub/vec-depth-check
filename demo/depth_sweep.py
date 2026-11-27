"""How much does measurement depth alone move the official score?

For each task the prediction is REAL cells of the target stage (half A) and the truth is the other half (B),
so the biology is right by construction. Only depth is changed, by thinning counts:
  ratio < 1   the prediction is thinned (shallower than the truth)
  ratio > 1   the truth is thinned (the prediction is deeper than the truth)
Scored with the official veckit scorer on the public sample files. No challenge download is used.

Run:  python demo/depth_sweep.py --samples /path/to/veckit/data --out results/depth_sweep.json
"""
import argparse
import contextlib
import io
import json
import sys
import tempfile
import warnings
from pathlib import Path

import anndata as ad
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from vec_depth.depth import normalise, recover_counts, thin_counts

SETTINGS = {   # name: (task, file whose cells are split, reference file, extra scorer arguments)
    "T1 (RNA, 9.5)": ("T1", "sample_9.5.h5ad", "sample_8.5.h5ad", {}),
    "T2 heart (MERFISH, 9.5)": ("T2", "sample_heart_9.5.h5ad", "sample_wt.h5ad", {"setting": "heart"}),
    "T3 (MERFISH, Mab21l2 KO)": ("T3", "sample_mab21l2_ko.h5ad", "sample_wt.h5ad", {}),
}


def dense(a):
    return (a.X.toarray() if hasattr(a.X, "toarray") else np.asarray(a.X)).astype(np.float32)


def with_x(a, X):
    b = a.copy(); b.X = X
    return b


def score(task, pred, truth, ref_path, extra, tmp):
    import veckit
    p, t = Path(tmp) / "pred.h5ad", Path(tmp) / "truth.h5ad"
    pred.write_h5ad(p); truth.write_h5ad(t)
    kw = dict(extra); kw["wt" if task == "T3" else "reference"] = ref_path
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = veckit.score(task=task, input=p, target=t, **kw)["metrics"]
    return {k: float(v) for k, v in m.items() if isinstance(v, (int, float)) and np.isfinite(v)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--samples", required=True)
    ap.add_argument("--splits", type=int, default=5)
    ap.add_argument("--ratios", type=float, nargs="+", default=[0.2, 0.33, 0.5, 0.75, 1.0, 1.33, 2.0, 3.0, 5.0])
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        for name, (task, fname, ref, extra) in SETTINGS.items():
            cells = ad.read_h5ad(Path(a.samples) / fname)
            counts, depth = recover_counts(dense(cells))
            print(f"{name}: {cells.n_obs} cells, median depth {np.median(depth):.0f}", file=sys.stderr)
            for split in range(a.splits):
                perm = np.random.default_rng(split).permutation(cells.n_obs)
                ia, ib = perm[: len(perm) // 2], perm[len(perm) // 2:]
                for ratio in a.ratios:
                    ca, cb = counts[ia], counts[ib]
                    if ratio < 1:
                        ca = thin_counts(ca, ratio, seed=split)
                    elif ratio > 1:
                        cb = thin_counts(cb, 1 / ratio, seed=split)
                    m = score(task, with_x(cells[ia], normalise(ca)), with_x(cells[ib], normalise(cb)),
                              Path(a.samples) / ref, extra, tmp)
                    rows.append(dict(m, setting=name, task=task, split=split, ratio=ratio))
            sel = [r for r in rows if r["setting"] == name]
            keys = [k for k in sel[0] if k not in ("setting", "task", "split", "ratio")]
            print(f"\n{name}   mean over {a.splits} splits; ratio = prediction depth / truth depth")
            print(f"{'ratio':>6s} " + " ".join(f"{k[:14]:>14s}" for k in keys))
            for ratio in a.ratios:
                rr = [r for r in sel if r["ratio"] == ratio]
                print(f"{ratio:6.2f} " + " ".join(f"{np.mean([r.get(k, np.nan) for r in rr]):14.4f}" for k in keys))
    if a.out:
        Path(a.out).write_text(json.dumps(rows, indent=1))


if __name__ == "__main__":
    main()
