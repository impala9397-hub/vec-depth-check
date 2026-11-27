"""Report the measurement depth of .h5ad files, or thin one to a lower depth.

  python scripts/depth.py report stage_a.h5ad stage_b.h5ad my_prediction.h5ad
  python scripts/depth.py thin --input my_prediction.h5ad --output thinned.h5ad --depth 60
"""
import argparse
import sys
from pathlib import Path

import anndata as ad
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from vec_depth.depth import recover_counts, thin_to_depth


def dense(a):
    return (a.X.toarray() if hasattr(a.X, "toarray") else np.asarray(a.X)).astype(np.float32)


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("report"); r.add_argument("files", nargs="+")
    t = sub.add_parser("thin")
    t.add_argument("--input", required=True); t.add_argument("--output", required=True)
    t.add_argument("--depth", type=float, required=True, help="median counts per cell after thinning")
    t.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    if a.cmd == "report":
        print(f"{'file':40s} {'cells':>7s} {'genes':>6s} {'median depth':>13s} {'10%':>8s} {'90%':>8s}")
        for f in a.files:
            x = ad.read_h5ad(f)
            try:
                _, d = recover_counts(dense(x))
                print(f"{Path(f).name:40s} {x.n_obs:7d} {x.n_vars:6d} {np.median(d):13.0f} {np.quantile(d, .1):8.0f} {np.quantile(d, .9):8.0f}")
            except ValueError:
                print(f"{Path(f).name:40s} {x.n_obs:7d} {x.n_vars:6d}   not integer counts under log1p normalisation; depth cannot be read")
    else:
        x = ad.read_h5ad(a.input)
        x.X = thin_to_depth(dense(x), a.depth, seed=a.seed)
        x.write_h5ad(a.output)
        _, d = recover_counts(dense(x))
        print(f"wrote {a.output}: median depth {np.median(d):.0f}")


if __name__ == "__main__":
    main()
