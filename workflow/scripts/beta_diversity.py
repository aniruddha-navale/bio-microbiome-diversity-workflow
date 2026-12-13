"""Bray-Curtis distances, PCoA ordination plot and PERMANOVA test."""

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

from microdiv.diversity import beta_distance  # noqa: E402
from microdiv.ordination import pcoa  # noqa: E402
from microdiv.plotting import group_colors  # noqa: E402
from microdiv.stats import permanova  # noqa: E402

counts = pd.read_csv(snakemake.input.counts, sep="\t", index_col=0)  # noqa: F821
meta = pd.read_csv(snakemake.input.metadata, sep="\t", index_col=0)  # noqa: F821
cfg = snakemake.config  # noqa: F821
group_col = cfg["group_column"]

dist = beta_distance(counts, metric="braycurtis")
dist.to_csv(snakemake.output.distances, sep="\t")  # noqa: F821

coords, explained = pcoa(dist, n_axes=3)
coords.insert(0, group_col, meta.loc[coords.index, group_col])
coords.index.name = "sample"
coords.to_csv(snakemake.output.coords, sep="\t")  # noqa: F821

result = permanova(
    dist, meta[group_col], permutations=cfg["permutations"], seed=cfg["seed"]
)
with open(snakemake.output.stats, "w") as fh:  # noqa: F821
    json.dump(result, fh, indent=2)

fig, ax = plt.subplots(figsize=(7, 5.5))
colors = group_colors(coords[group_col])
for group, sub in coords.groupby(group_col):
    ax.scatter(sub["PC1"], sub["PC2"], s=45, label=group, color=colors[group], alpha=0.9)
ax.set_xlabel(f"PC1 ({explained['PC1']:.0%} of variation)")
ax.set_ylabel(f"PC2 ({explained['PC2']:.0%} of variation)")
ax.set_title(
    f"Bray-Curtis PCoA (PERMANOVA pseudo-F = {result['pseudo_F']:.1f}, p = {result['p_value']:.3f})"
)
ax.legend(frameon=False, fontsize=8, bbox_to_anchor=(1.01, 1), loc="upper left")
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(snakemake.output.figure, dpi=150)  # noqa: F821
