"""Parse the raw OTU table and mapping file, then apply quality control filters."""

import pandas as pd

from microdiv.io import read_mapping, read_qiime_otu_table

cfg = snakemake.config["qc"]  # noqa: F821  (injected by Snakemake)

counts, taxonomy = read_qiime_otu_table(snakemake.input.otu_table)  # noqa: F821
meta = read_mapping(snakemake.input.mapping)  # noqa: F821

# Keep only samples that have metadata, and metadata rows that have counts.
shared = [s for s in counts.columns if s in meta.index]
counts, meta = counts[shared], meta.loc[shared]

reads_before = counts.sum(axis=0)

# Remove rare features, then shallow samples.
counts = counts[counts.sum(axis=1) >= cfg["min_feature_count"]]
counts = counts.loc[:, counts.sum(axis=0) >= cfg["min_sample_reads"]]
meta = meta.loc[counts.columns]
taxonomy = taxonomy.loc[counts.index]

summary = pd.DataFrame(
    {
        "reads_raw": reads_before,
        "reads_after_qc": counts.sum(axis=0).reindex(reads_before.index).fillna(0).astype(int),
        "kept": reads_before.index.isin(counts.columns),
    }
)
summary.index.name = "sample"

counts.to_csv(snakemake.output.counts, sep="\t")  # noqa: F821
taxonomy.to_frame().to_csv(snakemake.output.taxonomy, sep="\t")  # noqa: F821
meta.to_csv(snakemake.output.metadata, sep="\t")  # noqa: F821
summary.to_csv(snakemake.output.qc_summary, sep="\t")  # noqa: F821
