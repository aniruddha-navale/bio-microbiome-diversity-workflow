import numpy as np
import pandas as pd
import pytest

from microdiv.diversity import (
    alpha_table,
    beta_distance,
    chao1,
    observed_features,
    rarefy,
    shannon,
    simpson,
)


@pytest.fixture
def toy_counts():
    # 4 features x 3 samples; sample C is perfectly even.
    return pd.DataFrame(
        {"A": [10, 0, 0, 0], "B": [5, 5, 0, 0], "C": [3, 3, 3, 3]},
        index=["otu1", "otu2", "otu3", "otu4"],
    )


def test_observed_features(toy_counts):
    assert observed_features(toy_counts).tolist() == [1, 2, 4]


def test_shannon_known_values(toy_counts):
    h = shannon(toy_counts)
    assert h["A"] == pytest.approx(0.0)
    assert h["B"] == pytest.approx(np.log(2))
    assert h["C"] == pytest.approx(np.log(4))


def test_simpson_known_values(toy_counts):
    s = simpson(toy_counts)
    assert s["A"] == pytest.approx(0.0)
    assert s["B"] == pytest.approx(0.5)
    assert s["C"] == pytest.approx(0.75)


def test_chao1_with_singletons():
    counts = pd.DataFrame({"S": [1, 1, 2, 5]})
    # observed 4, singletons 2, doubletons 1 -> 4 + 2*1 / (2*2) = 4.5
    assert chao1(counts)["S"] == pytest.approx(4.5)


def test_rarefy_reaches_exact_depth(toy_counts):
    out = rarefy(toy_counts, depth=10, seed=1)
    assert list(out.columns) == ["A", "B", "C"]  # all samples have >= 10 reads
    assert (out.sum(axis=0) == 10).all()


def test_rarefy_drops_shallow_samples(toy_counts):
    out = rarefy(toy_counts, depth=11, seed=1)
    assert list(out.columns) == ["C"]  # A and B have only 10 reads
    assert out["C"].sum() == 11


def test_rarefy_is_reproducible(toy_counts):
    a = rarefy(toy_counts, depth=8, seed=7)
    b = rarefy(toy_counts, depth=8, seed=7)
    pd.testing.assert_frame_equal(a, b)


def test_braycurtis_properties(toy_counts):
    d = beta_distance(toy_counts, "braycurtis")
    assert np.allclose(np.diag(d), 0)
    assert np.allclose(d, d.T)
    assert ((d.to_numpy() >= 0) & (d.to_numpy() <= 1)).all()


def test_jaccard_identical_samples_have_zero_distance():
    counts = pd.DataFrame({"X": [1, 0, 4], "Y": [9, 0, 2]})
    assert beta_distance(counts, "jaccard").loc["X", "Y"] == pytest.approx(0.0)


def test_unknown_metric_raises(toy_counts):
    with pytest.raises(ValueError):
        beta_distance(toy_counts, "euclid")


def test_alpha_table_columns(toy_counts):
    table = alpha_table(toy_counts)
    assert list(table.columns) == ["observed_features", "shannon", "simpson", "chao1"]
    assert list(table.index) == ["A", "B", "C"]
