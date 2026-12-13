"""Reading and writing of OTU tables and sample metadata."""

from __future__ import annotations

import gzip
from pathlib import Path

import pandas as pd


def _open_text(path: str | Path):
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return open(path, "r")


def read_qiime_otu_table(path: str | Path) -> tuple[pd.DataFrame, pd.Series]:
    """Read a classic QIIME 1 tab-separated OTU table.

    Returns
    -------
    counts : DataFrame
        Integer counts with OTUs as rows and samples as columns.
    taxonomy : Series
        Consensus lineage string per OTU (empty if the column is absent).
    """
    with _open_text(path) as handle:
        lines = [line.rstrip("\n") for line in handle]

    header_line = next(line for line in lines if line.startswith("#OTU ID"))
    header = header_line.lstrip("#").split("\t")
    rows = [line.split("\t") for line in lines if line and not line.startswith("#")]

    table = pd.DataFrame(rows, columns=header).set_index("OTU ID")
    table.index = table.index.astype(str)

    lineage_col = "Consensus Lineage"
    if lineage_col in table.columns:
        taxonomy = table.pop(lineage_col)
    else:
        taxonomy = pd.Series("", index=table.index)
    taxonomy.name = "lineage"

    counts = table.apply(pd.to_numeric).round().astype(int)
    return counts, taxonomy


def read_mapping(path: str | Path) -> pd.DataFrame:
    """Read a QIIME mapping file (tab-separated, first column '#SampleID')."""
    meta = pd.read_csv(path, sep="\t", dtype=str)
    meta = meta.rename(columns={meta.columns[0]: "SampleID"}).set_index("SampleID")
    meta.index = meta.index.str.strip()
    return meta


def parse_lineage(lineage: pd.Series, rank: str = "p") -> pd.Series:
    """Extract one taxonomic rank (e.g. 'p' for phylum) from Greengenes lineages."""

    def pick(text: str) -> str:
        for part in str(text).split(";"):
            part = part.strip()
            if part.startswith(f"{rank}__"):
                name = part[3:].strip()
                return name if name else "Unassigned"
        return "Unassigned"

    return lineage.map(pick)
