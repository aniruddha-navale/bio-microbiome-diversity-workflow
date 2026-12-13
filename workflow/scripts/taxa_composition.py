"""Relative abundance of the most common phyla, summarised per group."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

from microdiv.io import parse_lineage  # noqa: E402

counts = pd.read_csv(snakemake.input.counts, sep="\t", index_col=0)  # noqa: F821
taxonomy = pd.read_csv(snakemake.input.taxonomy, sep="\t", index_col=0)["lineage"]  # noqa: F821
meta = pd.read_csv(snakemake.input.metadata, sep="\t", index_col=0)  # noqa: F821
cfg = snakemake.config  # noqa: F821
group_col, top_n = cfg["group_column"], cfg["top_phyla"]

counts.index = counts.index.astype(str)
taxonomy.index = taxonomy.index.astype(str)
phylum = parse_lineage(taxonomy.loc[counts.index], rank="p")

relative = counts / counts.sum(axis=0)
by_phylum = relative.groupby(phylum).sum()

top = by_phylum.mean(axis=1).sort_values(ascending=False).index[:top_n]
collapsed = by_phylum.loc[top]
collapsed.loc["Other"] = by_phylum.drop(index=top).sum()

per_group = collapsed.T.groupby(meta.loc[collapsed.columns, group_col]).mean()
per_group.to_csv(snakemake.output.table, sep="\t")  # noqa: F821

fig, ax = plt.subplots(figsize=(9, 5))
per_group.plot(kind="bar", stacked=True, ax=ax, width=0.8, colormap="tab20")
ax.set_ylabel("Mean relative abundance")
ax.set_xlabel("")
ax.set_ylim(0, 1)
ax.set_title(f"Top {top_n} phyla by {group_col}")
ax.legend(frameon=False, fontsize=8, bbox_to_anchor=(1.01, 1), loc="upper left")
plt.setp(ax.get_xticklabels(), rotation=30, ha="right")
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(snakemake.output.figure, dpi=150)  # noqa: F821
