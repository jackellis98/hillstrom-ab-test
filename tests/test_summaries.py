import numpy as np
import pandas as pd
import pytest
from scipy import stats

from hillstrom.summaries import mean_se, pooled_outcome_rates, proportion_se, spend_profile


def test_proportion_se_known_value():
    # sqrt(0.5 * 0.5 / 100) = 0.05
    assert proportion_se(0.5, 100) == pytest.approx(0.05)


def test_proportion_se_zero_rate():
    assert proportion_se(0.0, 100) == 0.0


def test_mean_se_matches_scipy():
    x = np.array([1.0, 2.0, 4.0, 8.0, 16.0])
    assert mean_se(x) == pytest.approx(stats.sem(x))


def test_pooled_outcome_rates():
    df = pd.DataFrame({
        "visit": [1, 0, 1, 0],
        "conversion": [1, 0, 0, 0],
        "spend": [10.0, 0.0, 0.0, 0.0],
    })
    out = pooled_outcome_rates(df).set_index("outcome")
    assert out.loc["visit", "mean"] == pytest.approx(0.5)
    assert out.loc["visit", "se"] == pytest.approx(np.sqrt(0.25 / 4))
    assert out.loc["conversion", "mean"] == pytest.approx(0.25)
    assert out.loc["spend", "mean"] == pytest.approx(2.5)
    assert out.loc["spend", "se"] == pytest.approx(stats.sem([10.0, 0.0, 0.0, 0.0]))


def test_spend_profile():
    spend = np.array([0, 0, 0, 0, 0, 0, 10.0, 20.0, 30.0, 100.0])
    prof = spend_profile(spend)
    assert prof["share_zero"] == pytest.approx(0.6)
    assert prof["n_spenders"] == 4
    assert prof["mean_spenders"] == pytest.approx(40.0)
    assert prof["median_spenders"] == pytest.approx(25.0)
    assert prof["max_spenders"] == pytest.approx(100.0)
    assert prof["skew_all"] == pytest.approx(stats.skew(spend))
