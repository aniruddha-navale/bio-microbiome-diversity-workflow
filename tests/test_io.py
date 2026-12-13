import gzip

import pandas as pd

from microdiv.io import parse_lineage, read_mapping, read_qiime_otu_table

OTU_TABLE = (
    "# QIIME v1 OTU table\n"
    "#OTU ID\tS1\tS2\tConsensus Lineage\n"
    "1\t5\t0\tk__Bacteria;p__Firmicutes;c__Clostridia\n"
    "2\t0\t3\tk__Bacteria;p__;c__\n"
)


def test_read_qiime_otu_table_gz(tmp_path):
    path = tmp_path / "otu.txt.gz"
    with gzip.open(path, "wt") as fh:
        fh.write(OTU_TABLE)
    counts, taxonomy = read_qiime_otu_table(path)
    assert counts.shape == (2, 2)
    assert counts.loc["1", "S1"] == 5
    assert taxonomy.loc["1"].startswith("k__Bacteria")


def test_read_mapping(tmp_path):
    path = tmp_path / "map.txt"
    path.write_text("#SampleID\tSampleType\nS1\tSoil\nS2\tFeces\n")
    meta = read_mapping(path)
    assert meta.loc["S2", "SampleType"] == "Feces"


def test_parse_lineage_handles_missing_rank():
    lineage = pd.Series(["k__Bacteria;p__Firmicutes", "k__Bacteria;p__", "garbage"])
    assert parse_lineage(lineage, "p").tolist() == ["Firmicutes", "Unassigned", "Unassigned"]
