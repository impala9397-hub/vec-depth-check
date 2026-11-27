# Depth first: measurement depth moves the score on every task

*TeamDino, Virtual Embryo Challenge 2026 (Human track)*

## The finding

Measurement depth is the number of molecules counted in a cell. It is set by the experiment, not by biology.
In the Virtual Embryo Challenge it still moves the score on every task. A prediction made of **real cells of
the correct stage** scores clearly worse when its depth differs from the depth of the hidden target, in
either direction.

![Depth sweep](results/depth_sweep.png)

The set-up is deliberately simple. The 150 cells of a public sample are split in half. One half is the
prediction, the other half is the truth, so the biology is right by construction. Then only depth is changed,
by removing counts at random. Left of the dashed line the prediction is shallower than the truth; right of
it the prediction is deeper. Scores come from the official `veckit` scorer, mean and spread over 5 splits.

| Task (public sample) | metric | depth equal | prediction 2x deeper | prediction 2x shallower |
|---|---|---|---|---|
| T1, RNA | variogram (lower is better) | 0.0025 | 0.0060 | 0.0067 |
| T1, RNA | DE direction (higher is better) | 0.366 | 0.305 | 0.303 |
| T1, RNA | DE score (higher is better) | 0.453 | 0.284 | 0.476 |
| T2 heart, MERFISH | variogram | 0.0151 | 0.0292 | 0.0301 |
| T2 heart, MERFISH | DE direction | 0.324 | 0.247 | 0.274 |
| T3, MERFISH | variogram | 0.0147 | 0.0273 | 0.0368 |
| T3, MERFISH | DE direction | 0.667 | 0.576 | 0.571 |

What to read from it:

- A factor of 2 in depth roughly doubles the variogram error on all three tasks and costs 0.05 to 0.10 of
  DE direction. Nothing about the cells' biology changed.
- The loss is not always symmetric. On the two MERFISH samples MMD is best when the prediction is slightly
  deeper than the truth (ratio 1.3 to 2) and gets worse quickly when it is shallower. On T1 the DE score
  collapses when the prediction is too deep (0.45 at equal depth, 0.20 at 3x, below zero at 5x).
- The purely spatial metrics (shape, occupancy, scale) do not move at all. The neighbourhood metric does,
  because it also uses expression. The full tables for every metric are in `results/depth_sweep.txt`.

### The same thing on the real leaderboard

During the validation phase we submitted the Task 1 floor (the latest released cells, copied) five times,
changing only depth:

| depth of the copied cells | x1.25 | x1.0 | x0.8 | x0.6 | x0.45 |
|---|---|---|---|---|---|
| Task 1 validation score (server) | 43.1 | 47.2 | 50.0 | 52.4 | 52.0 |

Five points for a change that carries no biological information. Our first heart file on the test board
failed for the same reason, as far as we could reconstruct it afterwards: it was several times deeper than
the target seems to have been.

### What this does and does not show

- It does show that depth mismatch alone costs score, on all three tasks, with the official scorer.
- It does not tell you the depth of a hidden target. Depth is a technical value and does not change smoothly
  with developmental time; in the public samples the two RNA stages are close (10,771 and 11,466 counts per
  cell) while the MERFISH samples range from 69 to 102.
- 150 cells per sample is small. Read the shaded spread, not single numbers.
- The public sample `sample_heart_9.25.h5ad` is normalised differently, so its counts cannot be read back and
  it is not used.

## What to do about it

1. **Measure depth before you model.** `scripts/depth.py report` prints the depth of every file you have,
   including your own prediction. If your prediction's depth is far from every released stage, expect the
   expression metrics to suffer whatever your model does.
2. **Do not let a local hold-out hide it.** If you build predictions from the same files you score against,
   depth matches by construction and the loss never shows. Thin the hold-out or the prediction on purpose
   and look at how much your score depends on it.
3. **Compare model changes at matched depth.** Otherwise a depth change can look like a modelling gain,
   or hide one.
4. **Thin, do not inflate.** Removing counts at random is what a shallower measurement looks like.
   There is no honest way to add counts, so this tool only lowers depth.

For next year's organisers this may be worth a line in the task description: stating the target's depth, or
scoring after matching depth, would remove a technical guessing game from a biological benchmark.

## Use it

```bash
git clone https://github.com/impala9397-hub/vec-depth-check
cd vec-depth-check
uv sync

# depth of each file (counts per cell on the file's gene panel)
uv run python scripts/depth.py report stage_a.h5ad stage_b.h5ad my_prediction.h5ad

# thin a prediction to a median depth of 60 counts per cell
uv run python scripts/depth.py thin --input my_prediction.h5ad --output thinned.h5ad --depth 60
```

In Python:

```python
from vec_depth.depth import recover_counts, thin_to_depth

counts, depth = recover_counts(X)      # X: cells x genes, log1p(count / depth * 10,000), dense
X_thin = thin_to_depth(X, 60, seed=0)  # same cells, median depth 60, renormalised
```

`recover_counts` works because counts are integers: the smallest non-zero value of a cell is one count
(the code also handles cells whose smallest count is 2 to 8). It raises an error when a matrix is not
integer counts under log1p normalisation, for example after smoothing or averaging. In that case depth has
no exact meaning and the file cannot be thinned this way.

## Reproduce the figure

The public sample files ship with the official scorer (MIT). Nothing from the challenge download is used.

```bash
git clone https://github.com/aristoteleo/veckit
uv run --with veckit python demo/depth_sweep.py --samples veckit/data --out results/depth_sweep.json
uv run python demo/plot_depth_sweep.py
uv run --with pytest python -m pytest -q
```

The sweep takes under a minute on a laptop.

## Related work

Ivan Habib's *Count Recovery* (listed on the challenge's Community resources page) recovers integer counts
from the Task 1 RNA files. This repository is about a different question: how much the score depends on
depth, on all three tasks, and how to thin a prediction to a chosen depth.

## Licence

MIT.
