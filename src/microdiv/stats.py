"""Statistical tests for group differences."""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import kruskal


def permanova(
    distances: pd.DataFrame,
    groups: pd.Series,
    permutations: int = 999,
    seed: int = 42,
) -> dict:
    """PERMANOVA (Anderson 2001) on a distance matrix.

    Tests whether sample groups differ in their centroid location,
    using the pseudo-F statistic and a permutation p-value.
    """
    groups = groups.loc[distances.index]
    labels = groups.to_numpy()
    d2 = distances.to_numpy(dtype=float) ** 2
    n = len(labels)
    unique = np.unique(labels)
    k = len(unique)
    if k < 2 or n <= k:
        raise ValueError("PERMANOVA needs at least two groups and more samples than groups")

    total_ss = d2[np.triu_indices(n, 1)].sum() / n

    def pseudo_f(lab: np.ndarray) -> float:
        within = 0.0
        for g in unique:
            idx = np.where(lab == g)[0]
            if idx.size > 1:
                sub = d2[np.ix_(idx, idx)]
                within += sub[np.triu_indices(idx.size, 1)].sum() / idx.size
        between = total_ss - within
        return (between / (k - 1)) / (within / (n - k))

    observed = pseudo_f(labels)
    rng = np.random.default_rng(seed)
    exceed = sum(pseudo_f(rng.permutation(labels)) >= observed for _ in range(permutations))
    return {
        "test": "PERMANOVA",
        "pseudo_F": float(observed),
        "p_value": (exceed + 1) / (permutations + 1),
        "permutations": permutations,
        "groups": int(k),
        "samples": int(n),
    }


def kruskal_by_group(values: pd.Series, groups: pd.Series) -> dict:
    """Kruskal-Wallis test of one alpha metric across groups."""
    groups = groups.loc[values.index]
    samples = [values[groups == g].to_numpy() for g in sorted(groups.unique())]
    samples = [s for s in samples if s.size > 0]
    statistic, p_value = kruskal(*samples)
    return {"test": "Kruskal-Wallis", "H": float(statistic), "p_value": float(p_value)}
