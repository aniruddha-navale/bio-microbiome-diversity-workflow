"""Rarefy all samples to an even sequencing depth."""

import pandas as pd

from microdiv.diversity import rarefy

counts = pd.read_csv(snakemake.input.counts, sep="\t", index_col=0)  # noqa: F821
depth = snakemake.config["rarefaction"]["depth"]  # noqa: F821
seed = snakemake.config["seed"]  # noqa: F821

if depth == "auto":
    depth = int(counts.sum(axis=0).min())

rarefied = rarefy(counts, depth=int(depth), seed=seed)
rarefied.to_csv(snakemake.output.counts, sep="\t")  # noqa: F821
