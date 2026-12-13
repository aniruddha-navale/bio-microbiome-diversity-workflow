"""Alpha and beta diversity metrics.

All functions take a counts table with features (OTUs) as rows and
samples as columns, the usual orientation of QIIME and BIOM tables.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist, squareform


def rarefy(counts: pd.DataFrame, depth: int, seed: int = 42) -> pd.DataFrame:
    """Subsample every sample to the same sequencing depth without replacement.

    Samples with fewer reads than ``depth`` are dropped.
    """
    rng = np.random.default_rng(seed)
    kept = {}
    for sample in counts.columns:
        column = counts[sample].to_numpy()
        if column.sum() < depth:
            continue
        reads = np.repeat(np.arange(column.size), column)
        chosen = rng.choice(reads, size=depth, replace=False)
        kept[sample] = np.bincount(chosen, minlength=column.size)
    return pd.DataFrame(kept, index=counts.index)


def observed_features(counts: pd.DataFrame) -> pd.Series:
    """Number of features with at least one read in each sample."""
    return (counts > 0).sum(axis=0)


def shannon(counts: pd.DataFrame, base: float = np.e) -> pd.Series:
    """Shannon entropy H = -sum(p * log(p)) per sample."""
    proportions = counts / counts.sum(axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        terms = np.where(proportions > 0, proportions * np.log(proportions), 0.0)
    return pd.Series(-terms.sum(axis=0) / np.log(base), index=counts.columns)


def simpson(counts: pd.DataFrame) -> pd.Series:
    """Gini-Simpson index 1 - sum(p^2) per sample."""
    proportions = counts / counts.sum(axis=0)
    return 1.0 - (proportions**2).sum(axis=0)


def chao1(counts: pd.DataFrame) -> pd.Series:
    """Bias-corrected Chao1 richness estimate per sample."""
    observed = (counts > 0).sum(axis=0)
    singles = (counts == 1).sum(axis=0)
    doubles = (counts == 2).sum(axis=0)
    return observed + singles * (singles - 1) / (2 * (doubles + 1))


def alpha_table(counts: pd.DataFrame) -> pd.DataFrame:
    """All alpha diversity metrics in one table, one row per sample."""
    return pd.DataFrame(
        {
            "observed_features": observed_features(counts),
            "shannon": shannon(counts),
            "simpson": simpson(counts),
            "chao1": chao1(counts),
        }
    )


def beta_distance(counts: pd.DataFrame, metric: str = "braycurtis") -> pd.DataFrame:
    """Pairwise distances between samples.

    ``braycurtis`` works on relative abundances; ``jaccard`` on presence/absence.
    """
    if metric == "braycurtis":
        data = (counts / counts.sum(axis=0)).T.to_numpy()
    elif metric == "jaccard":
        data = (counts > 0).T.to_numpy()
    else:
        raise ValueError(f"Unsupported metric: {metric}")
    matrix = squareform(pdist(data, metric=metric))
    return pd.DataFrame(matrix, index=counts.columns, columns=counts.columns)
