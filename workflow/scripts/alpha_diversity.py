"""Alpha diversity per sample, a boxplot by group and a Kruskal-Wallis test."""

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

from microdiv.diversity import alpha_table  # noqa: E402
from microdiv.plotting import group_colors  # noqa: E402
from microdiv.stats import kruskal_by_group  # noqa: E402

counts = pd.read_csv(snakemake.input.counts, sep="\t", index_col=0)  # noqa: F821
meta = pd.read_csv(snakemake.input.metadata, sep="\t", index_col=0)  # noqa: F821
group_col = snakemake.config["group_column"]  # noqa: F821

alpha = alpha_table(counts)
alpha.insert(0, group_col, meta.loc[alpha.index, group_col])
alpha.index.name = "sample"
alpha.to_csv(snakemake.output.table, sep="\t")  # noqa: F821

tests = {
    metric: kruskal_by_group(alpha[metric], alpha[group_col])
    for metric in ["observed_features", "shannon", "simpson", "chao1"]
}
with open(snakemake.output.stats, "w") as fh:  # noqa: F821
    json.dump(tests, fh, indent=2)

order = alpha.groupby(group_col)["shannon"].median().sort_values().index
fig, ax = plt.subplots(figsize=(8, 4.5))
data = [alpha.loc[alpha[group_col] == g, "shannon"] for g in order]
ax.boxplot(data, showfliers=False)
colors = group_colors(alpha[group_col])
for i, (group, values) in enumerate(zip(order, data), start=1):
    ax.scatter([i] * len(values), values, s=22, color=colors[group], zorder=3)
ax.set_xticks(range(1, len(order) + 1), order, rotation=30, ha="right")
ax.set_ylabel("Shannon diversity (nats)")
ax.set_title(f"Alpha diversity by {group_col} (Kruskal-Wallis p = {tests['shannon']['p_value']:.2g})")
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(snakemake.output.figure, dpi=150)  # noqa: F821
