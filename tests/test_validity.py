import numpy as np
import pandas as pd
import pytest
from scipy import stats

from hillstrom.validity import (
    balance_table,
    covariate_r2,
    joint_balance_test,
    smd_binary,
    smd_continuous,
    srm_by_level,
    srm_test,
)


def test_srm_test_matches_scipy():
    counts = [21306, 21307, 21387]
    expected = np.array([1, 1, 1]) / 3 * sum(counts)
    ref = stats.chisquare(counts, f_exp=expected)
    result = srm_test(counts, [1 / 3, 1 / 3, 1 / 3])
    assert result["chi2"] == pytest.approx(ref.statistic)
    assert result["p_value"] == pytest.approx(ref.pvalue)
    assert result["dof"] == 2


def test_srm_test_detects_clear_mismatch():
    assert srm_test([5000, 4500], [0.5, 0.5])["p_value"] < 1e-6


def test_srm_test_unequal_design():
    # A 90/10 design observed exactly as intended has chi2 = 0.
    result = srm_test([900, 100], [0.9, 0.1])
    assert result["chi2"] == pytest.approx(0.0)
    assert result["p_value"] == pytest.approx(1.0)


def test_srm_by_level_matches_srm_test_on_subset():
    df = pd.DataFrame({
        "channel": ["Web"] * 6 + ["Phone"] * 4,
        "arm": ["a", "a", "b", "b", "b", "b", "a", "a", "b", "b"],
    })
    out = srm_by_level(df, ["channel"], "arm", ["a", "b"], [0.5, 0.5]).set_index("level")
    web = srm_test([2, 4], [0.5, 0.5])
    assert out.loc["Web", "chi2"] == pytest.approx(web["chi2"])
    assert out.loc["Web", "n_a"] == 2 and out.loc["Web", "n_b"] == 4
    assert out["bonferroni_alpha"].iloc[0] == pytest.approx(0.001 / 2)


def test_smd_continuous_known_value():
    # Means differ by 1, both sample variances are 1, so SMD = 1.
    assert smd_continuous([1, 2, 3], [0, 1, 2]) == pytest.approx(1.0)


def test_smd_binary_known_value():
    expected = 0.2 / np.sqrt((0.5 * 0.5 + 0.3 * 0.7) / 2)
    assert smd_binary(0.5, 0.3) == pytest.approx(expected)


def test_balance_table_rows():
    df = pd.DataFrame({
        "arm": ["t", "t", "t", "c", "c", "c"],
        "x": [1.0, 2.0, 3.0, 0.0, 1.0, 2.0],
        "flag": [1, 1, 0, 1, 0, 0],
        "channel": ["Web", "Web", "Phone", "Web", "Phone", "Phone"],
    })
    out = balance_table(df, "arm", "t", "c", ["x"], ["flag"], ["channel"]).set_index("covariate")
    assert out.loc["x", "smd"] == pytest.approx(1.0)
    assert out.loc["x", "variance_ratio"] == pytest.approx(1.0)
    assert out.loc["flag", "smd"] == pytest.approx(smd_binary(2 / 3, 1 / 3))
    assert out.loc["channel=Web", "smd"] == pytest.approx(smd_binary(2 / 3, 1 / 3))
    assert set(out.index) == {"x", "flag", "channel=Phone", "channel=Web"}


def _synthetic(assignment_depends_on_x: bool, n=4000, seed=1):
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    group = rng.choice(["A", "B"], size=n)
    if assignment_depends_on_x:
        treated = rng.random(n) < 1 / (1 + np.exp(-x))
    else:
        treated = rng.random(n) < 0.5
    return pd.DataFrame({"x": x, "group": group, "arm": np.where(treated, "t", "c")})


def test_joint_balance_test_random_assignment_not_rejected():
    result = joint_balance_test(_synthetic(False), "arm", "t", "c", ["x"], ["group"])
    assert result["dof"] == 2
    assert result["p_value"] > 0.01


def test_joint_balance_test_detects_dependence():
    result = joint_balance_test(_synthetic(True), "arm", "t", "c", ["x"], ["group"])
    assert result["p_value"] < 1e-6


def test_covariate_r2_single_numeric_equals_squared_correlation():
    rng = np.random.default_rng(2)
    df = pd.DataFrame({"x": rng.normal(size=500)})
    df["y"] = 0.5 * df["x"] + rng.normal(size=500)
    r = stats.pearsonr(df["x"], df["y"]).statistic
    assert covariate_r2(df, "y", ["x"], []) == pytest.approx(r**2)


def test_covariate_r2_two_level_categorical_equals_squared_correlation():
    df = pd.DataFrame({"g": ["a", "a", "b", "b", "b"], "y": [1.0, 2.0, 2.0, 4.0, 5.0]})
    r = stats.pearsonr((df["g"] == "b").astype(float), df["y"]).statistic
    assert covariate_r2(df, "y", [], ["g"]) == pytest.approx(r**2)
