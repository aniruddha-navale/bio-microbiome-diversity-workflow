"""Principal Coordinates Analysis (classical multidimensional scaling)."""

from __future__ import annotations

import numpy as np
import pandas as pd


def pcoa(distances: pd.DataFrame, n_axes: int = 3) -> tuple[pd.DataFrame, pd.Series]:
    """Run PCoA on a square distance matrix.

    Returns
    -------
    coords : DataFrame
        Sample coordinates on the first ``n_axes`` axes (PC1, PC2, ...).
    explained : Series
        Proportion of variance explained by each returned axis.
    """
    d = distances.to_numpy(dtype=float)
    n = d.shape[0]
    centering = np.eye(n) - np.ones((n, n)) / n
    gower = -0.5 * centering @ (d**2) @ centering

    eigvals, eigvecs = np.linalg.eigh(gower)
    order = np.argsort(eigvals)[::-1]
    eigvals, eigvecs = eigvals[order], eigvecs[:, order]

    positive = eigvals > 1e-10
    coords = eigvecs[:, :n_axes] * np.sqrt(np.clip(eigvals[:n_axes], 0, None))
    explained = eigvals[:n_axes] / eigvals[positive].sum()

    names = [f"PC{i + 1}" for i in range(n_axes)]
    return (
        pd.DataFrame(coords, index=distances.index, columns=names),
        pd.Series(explained, index=names, name="proportion_explained"),
    )
