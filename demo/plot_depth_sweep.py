"""Draw results/depth_sweep.json: three leaderboard metrics per task against the depth ratio."""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

src = Path(sys.argv[1] if len(sys.argv) > 1 else "results/depth_sweep.json")
rows = json.loads(src.read_text())
settings = list(dict.fromkeys(r["setting"] for r in rows))
metrics = [("variogram", "variogram\n(lower is better)"), ("mmd_u", "MMD\n(lower is better)"),
           ("de_direction", "DE direction\n(higher is better)")]
plt.rcParams.update({"font.size": 15, "axes.spines.top": False, "axes.spines.right": False})
fig, axes = plt.subplots(len(metrics), len(settings), figsize=(5.4 * len(settings), 10.5), sharex=True)
for j, s in enumerate(settings):
    sel = [r for r in rows if r["setting"] == s]
    ratios = sorted({r["ratio"] for r in sel})
    for i, (key, label) in enumerate(metrics):
        ax = axes[i, j]
        mean = np.array([np.mean([r[key] for r in sel if r["ratio"] == x]) for x in ratios])
        sd = np.array([np.std([r[key] for r in sel if r["ratio"] == x]) for x in ratios])
        ax.fill_between(ratios, mean - sd, mean + sd, color="#1f5f8b", alpha=0.18, lw=0)
        ax.plot(ratios, mean, "-o", color="#1f5f8b", lw=2.2, ms=6)
        ax.axvline(1.0, color="#8a8f98", ls="--", lw=1.2)
        ax.set_xscale("log"); ax.set_xticks([0.2, 0.5, 1, 2, 5]); ax.set_xticklabels(["0.2", "0.5", "1", "2", "5"])
        ax.minorticks_off()
        if i == 0:
            ax.set_title(s, fontsize=15, loc="left")
        if j == 0:
            ax.set_ylabel(label)
        if i == len(metrics) - 1:
            ax.set_xlabel("prediction depth / truth depth")
fig.suptitle("Same real cells, only the depth differs: the score still moves", fontsize=17, x=0.01, ha="left")
fig.tight_layout(rect=(0, 0, 1, 0.96))
out = src.with_suffix(".png")
fig.savefig(out, dpi=150)
print(out)
