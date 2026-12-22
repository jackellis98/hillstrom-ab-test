import numpy as np
import pandas as pd
import pytest
from scipy import stats
from statsmodels.stats.multitest import multipletests
from statsmodels.stats import proportion as sm_proportion

from hillstrom.inference import (
    bootstrap_diff_means_ci,
    classify_effect,
    diff_proportions,
    holm,
    mean_family,
    proportion_family,
    welch_diff_means,
)

CI_ALPHA = 0.05 / 3


# --- diff_proportions --------------------------------------------------------

@pytest.mark.parametrize("x_a, n_a, x_b, n_b", [(3300, 21000, 2300, 21000), (190, 21300, 120, 21300)])
def test_diff_proportions_matches_statsmodels_wald(x_a, n_a, x_b, n_b):
    result = diff_proportions(x_a, n_a, x_b, n_b, CI_ALPHA)
    low, high = sm_proportion.confint_proportions_2indep(x_a, n_a, x_b, n_b, method="wald", compare="diff", alpha=CI_ALPHA)
    ref = sm_proportion.test_proportions_2indep(x_a, n_a, x_b, n_b, method="wald", compare="diff")
    assert result["estimate"] == pytest.approx(x_a / n_a - x_b / n_b)
    assert result["ci_low"] == pytest.approx(low)
    assert result["ci_high"] == pytest.approx(high)
    assert result["statistic"] == pytest.approx(ref.statistic)
    assert result["p_value"] == pytest.approx(ref.pvalue)


def test_diff_proportions_test_and_ci_agree_at_same_alpha():
    # With the unpooled SE for both (J1), p < alpha exactly when the CI excludes 0.
    for x_b in range(2000, 2400, 20):
        r = diff_proportions(2300, 21000, x_b, 21000, CI_ALPHA)
        assert (r["p_value"] < CI_ALPHA) == (r["ci_low"] > 0 or r["ci_high"] < 0)


# --- welch_diff_means --------------------------------------------------------

def test_welch_matches_scipy():
    rng = np.random.default_rng(0)
    a = rng.exponential(2.0, size=300) * (rng.random(300) < 0.2)
    b = rng.exponential(1.5, size=250) * (rng.random(250) < 0.2)
    result = welch_diff_means(a, b, CI_ALPHA)
    ref = stats.ttest_ind(a, b, equal_var=False)
    ci = ref.confidence_interval(confidence_level=1 - CI_ALPHA)
    assert result["estimate"] == pytest.approx(a.mean() - b.mean())
    assert result["statistic"] == pytest.approx(ref.statistic)
    assert result["p_value"] == pytest.approx(ref.pvalue)
    assert result["dof"] == pytest.approx(ref.df)
    assert result["ci_low"] == pytest.approx(ci.low)
    assert result["ci_high"] == pytest.approx(ci.high)


# --- bootstrap_diff_means_ci -------------------------------------------------

def _skewed_samples(seed=1):
    rng = np.random.default_rng(seed)
    a = rng.lognormal(4, 0.8, size=600) * (rng.random(600) < 0.1)
    b = rng.lognormal(4, 0.8, size=600) * (rng.random(600) < 0.08)
    return a, b


def test_bootstrap_matches_scipy_percentile():
    a, b = _skewed_samples()
    ours = bootstrap_diff_means_ci(a, b, CI_ALPHA, n_resamples=10_000, seed=20261222)
    ref = stats.bootstrap(
        (a, b), lambda x, y, axis: x.mean(axis=axis) - y.mean(axis=axis),
        confidence_level=1 - CI_ALPHA, n_resamples=10_000, method="percentile",
        vectorized=True, random_state=np.random.default_rng(7),
    ).confidence_interval
    # Different random draws, so agreement is up to Monte Carlo error: within 10% of the SE.
    se = welch_diff_means(a, b)["se"]
    assert ours["ci_low"] == pytest.approx(ref.low, abs=0.1 * se)
    assert ours["ci_high"] == pytest.approx(ref.high, abs=0.1 * se)


def test_bootstrap_is_reproducible_with_seed():
    a, b = _skewed_samples()
    first = bootstrap_diff_means_ci(a, b, CI_ALPHA, n_resamples=500, seed=20261222)
    second = bootstrap_diff_means_ci(a, b, CI_ALPHA, n_resamples=500, seed=20261222)
    assert first == second


def test_bootstrap_ci_contains_observed_difference():
    a, b = _skewed_samples()
    ci = bootstrap_diff_means_ci(a, b, CI_ALPHA, n_resamples=2000, seed=3)
    assert ci["ci_low"] < a.mean() - b.mean() < ci["ci_high"]


# --- holm --------------------------------------------------------------------

@pytest.mark.parametrize("p", [[0.01, 0.04, 0.03], [0.001, 0.2, 0.0249], [0.5, 0.6, 0.9], [0.04, 0.001, 0.02]])
def test_holm_matches_statsmodels(p):
    reject, adjusted = holm(p, 0.05)
    ref_reject, ref_adjusted, _, _ = multipletests(p, alpha=0.05, method="holm")
    assert adjusted == pytest.approx(ref_adjusted)
    assert list(reject) == list(ref_reject)


def test_holm_stops_at_first_failure():
    # Smallest 0.01 < 0.05/3 is rejected; next 0.03 > 0.05/2 fails, so 0.04 < 0.05 is NOT rejected.
    reject, _ = holm([0.01, 0.03, 0.04], 0.05)
    assert list(reject) == [True, False, False]


def test_holm_rejection_is_strict_at_boundary():
    reject, adjusted = holm([0.05 / 3, 0.5, 0.9], 0.05)
    assert adjusted[0] == pytest.approx(0.05)
    assert not reject[0]


def test_holm_adjusted_capped_at_one():
    _, adjusted = holm([0.6, 0.7, 0.8])
    assert adjusted.max() == 1.0


# --- classify_effect (deviation D-1, J3), delta = 1 --------------------------

@pytest.mark.parametrize("low, high, expected", [
    # 1. meaningful positive: L >= delta
    (1.5, 2.5, "meaningful positive"),
    (1.0, 2.0, "meaningful positive"),                         # L exactly at delta
    # 2. positive, possibly smaller than meaningful: 0 < L < delta <= U
    (0.3, 1.8, "positive, possibly smaller than meaningful"),
    (0.3, 1.0, "positive, possibly smaller than meaningful"),  # U exactly at delta
    # 3. positive, ruled out as meaningful: 0 < L and U < delta
    (0.2, 0.8, "positive, ruled out as meaningful"),
    # 4. no meaningful effect: -delta < L <= 0 <= U < delta
    (-0.4, 0.6, "no meaningful effect"),
    (0.0, 0.6, "no meaningful effect"),                        # L exactly at 0 includes 0
    (-0.6, 0.0, "no meaningful effect"),                       # U exactly at 0 includes 0
    # 5. inconclusive: includes 0, and L <= -delta or U >= delta
    (-0.4, 1.4, "inconclusive"),
    (-1.4, 0.4, "inconclusive"),
    (0.0, 1.0, "inconclusive"),                                # U exactly at delta
    (-1.0, 0.0, "inconclusive"),                               # L exactly at -delta
    # 6. negative, ruled out as meaningful: -delta < L and U < 0
    (-0.8, -0.2, "negative, ruled out as meaningful"),
    # 7. negative, possibly smaller than meaningful: L <= -delta < U < 0
    (-1.8, -0.3, "negative, possibly smaller than meaningful"),
    (-1.0, -0.3, "negative, possibly smaller than meaningful"),  # L exactly at -delta
    # 8. meaningful negative: U <= -delta
    (-2.5, -1.5, "meaningful negative"),
    (-2.0, -1.0, "meaningful negative"),                       # U exactly at -delta
])
def test_classify_effect(low, high, expected):
    assert classify_effect(low, high, delta=1.0) == expected


def test_classify_effect_is_symmetric():
    # Flipping the sign of an interval mirrors its category (J3: C3 is read the same either way).
    for low, high in [(1.5, 2.5), (0.3, 1.8), (0.2, 0.8), (-0.4, 0.6), (-0.4, 1.4)]:
        pos = classify_effect(low, high, 1.0)
        neg = classify_effect(-high, -low, 1.0)
        assert neg == pos.replace("positive", "negative")


def test_classify_effect_rejects_reversed_interval():
    with pytest.raises(ValueError):
        classify_effect(1.0, 0.0, delta=1.0)


# --- families on synthetic data ----------------------------------------------

COMPARISONS = [("C1", "mens", "control"), ("C2", "womens", "control"), ("C3", "mens", "womens")]


def _synthetic_experiment(n=3000, seed=5):
    rng = np.random.default_rng(seed)
    arm = np.repeat(["control", "mens", "womens"], n)
    visit_rate = np.select([arm == "mens", arm == "womens"], [0.20, 0.16], 0.12)
    visit = (rng.random(3 * n) < visit_rate).astype(int)
    spend = np.where(rng.random(3 * n) < 0.05, rng.lognormal(4, 0.8, 3 * n), 0.0)
    return pd.DataFrame({"arm": arm, "visit": visit, "spend": spend})


def test_proportion_family_columns_and_values():
    df = _synthetic_experiment()
    table = proportion_family(df, "visit", COMPARISONS, CI_ALPHA)
    assert list(table["comparison"]) == ["C1", "C2", "C3"]
    c1 = table.iloc[0]
    expected = diff_proportions(
        df.loc[df.arm == "mens", "visit"].sum(), 3000, df.loc[df.arm == "control", "visit"].sum(), 3000, CI_ALPHA)
    assert c1["estimate"] == pytest.approx(expected["estimate"])
    assert c1["relative_lift"] == pytest.approx(c1["estimate"] / c1["mean_b"])
    _, adjusted = holm(table["p_value"])
    assert table["p_holm"].to_numpy() == pytest.approx(adjusted)
    for col in ["significant_holm", "ci_excludes_0", "holm_ci_conflict"]:
        assert col in table.columns


def test_mean_family_flags_and_bootstrap():
    df = _synthetic_experiment()
    table = mean_family(df, "spend", COMPARISONS, CI_ALPHA, n_resamples=500, seed=20261222)
    assert {"boot_ci_low", "boot_ci_high", "welch_bootstrap_disagree", "p_holm", "dof"} <= set(table.columns)
    for _, row in table.iterrows():
        welch_excludes = row["ci_low"] > 0 or row["ci_high"] < 0
        boot_excludes = row["boot_ci_low"] > 0 or row["boot_ci_high"] < 0
        assert row["welch_bootstrap_disagree"] == (welch_excludes != boot_excludes)


def test_mean_family_uses_seed_plus_index_per_comparison():
    df = _synthetic_experiment()
    table = mean_family(df, "spend", COMPARISONS, CI_ALPHA, n_resamples=300, seed=20261222)
    for i, (label, arm_a, arm_b) in enumerate(COMPARISONS):
        expected = bootstrap_diff_means_ci(
            df.loc[df.arm == arm_a, "spend"].to_numpy(), df.loc[df.arm == arm_b, "spend"].to_numpy(),
            CI_ALPHA, n_resamples=300, seed=20261222 + i)
        row = table.iloc[i]
        assert (row["boot_ci_low"], row["boot_ci_high"]) == (expected["ci_low"], expected["ci_high"])
