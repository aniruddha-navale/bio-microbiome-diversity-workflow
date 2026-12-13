import numpy as np
import pandas as pd
import pytest

from microdiv.ordination import pcoa
from microdiv.stats import kruskal_by_group, permanova


def euclidean_points():
    pts = np.array([[0, 0], [1, 0], [0, 1], [10, 10], [11, 10], [10, 11]], dtype=float)
    names = [f"s{i}" for i in range(len(pts))]
    d = np.sqrt(((pts[:, None, :] - pts[None, :, :]) ** 2).sum(-1))
    return pd.DataFrame(d, index=names, columns=names)


def test_pcoa_recovers_euclidean_distances():
    dist = euclidean_points()
    coords, explained = pcoa(dist, n_axes=2)
    rebuilt = np.sqrt(((coords.values[:, None, :] - coords.values[None, :, :]) ** 2).sum(-1))
    assert np.allclose(rebuilt, dist.values, atol=1e-8)
    assert explained.sum() == pytest.approx(1.0)


def test_permanova_detects_separated_groups():
    dist = euclidean_points()
    groups = pd.Series(["a", "a", "a", "b", "b", "b"], index=dist.index)
    result = permanova(dist, groups, permutations=199, seed=0)
    assert result["pseudo_F"] > 10
    assert result["p_value"] < 0.2  # only 10 distinct splits of 6 samples into 3+3


def test_permanova_needs_two_groups():
    dist = euclidean_points()
    with pytest.raises(ValueError):
        permanova(dist, pd.Series(["a"] * 6, index=dist.index))


def test_kruskal_by_group():
    values = pd.Series([1, 2, 3, 10, 11, 12], index=list("abcdef"))
    groups = pd.Series(["x", "x", "x", "y", "y", "y"], index=list("abcdef"))
    result = kruskal_by_group(values, groups)
    assert result["p_value"] < 0.1
