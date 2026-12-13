"""Write a short Markdown report that summarises the run."""

import json
from datetime import date

import pandas as pd

cfg = snakemake.config  # noqa: F821
group_col = cfg["group_column"]

qc = pd.read_csv(snakemake.input.qc_summary, sep="\t", index_col=0)  # noqa: F821
rarefied = pd.read_csv(snakemake.input.rarefied, sep="\t", index_col=0)  # noqa: F821
alpha = pd.read_csv(snakemake.input.alpha, sep="\t", index_col=0)  # noqa: F821
alpha_stats = json.load(open(snakemake.input.alpha_stats))  # noqa: F821
beta_stats = json.load(open(snakemake.input.beta_stats))  # noqa: F821

kept = int(qc["kept"].sum())
depth = int(rarefied.sum(axis=0).iloc[0])
shannon_by_group = (
    alpha.groupby(group_col)["shannon"].median().sort_values(ascending=False).round(2)
)

lines = [
    "# Microbiome diversity report",
    "",
    f"Generated on {date.today().isoformat()} by the microbiome-diversity-workflow.",
    "",
    "## Data and quality control",
    "",
    f"- Samples in input: {len(qc)}; kept after QC: {kept}",
    f"- Features (OTUs) after QC: {rarefied.shape[0]}",
    f"- Rarefaction depth: {depth} reads per sample (seed {cfg['seed']})",
    "",
    "## Alpha diversity",
    "",
    f"Median Shannon diversity per {group_col}:",
    "",
    "| Group | Median Shannon |",
    "| --- | --- |",
    *[f"| {g} | {v} |" for g, v in shannon_by_group.items()],
    "",
    f"Kruskal-Wallis test on Shannon: H = {alpha_stats['shannon']['H']:.2f}, "
    f"p = {alpha_stats['shannon']['p_value']:.3g}",
    "",
    "![Alpha diversity](figures/alpha_shannon.png)",
    "",
    "## Beta diversity",
    "",
    f"PERMANOVA on Bray-Curtis distances by {group_col}: pseudo-F = "
    f"{beta_stats['pseudo_F']:.2f}, p = {beta_stats['p_value']:.3f} "
    f"({beta_stats['permutations']} permutations).",
    "",
    "![PCoA](figures/pcoa_braycurtis.png)",
    "",
    "## Taxonomic composition",
    "",
    "![Phyla](figures/taxa_phylum.png)",
    "",
]

with open(snakemake.output.report, "w") as fh:  # noqa: F821
    fh.write("\n".join(lines))
