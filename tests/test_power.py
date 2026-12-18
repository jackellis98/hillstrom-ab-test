import numpy as np
import pytest
from statsmodels.stats.power import NormalIndPower

from hillstrom.power import mde_mean, mde_proportion, power_at_effect


def test_mde_proportion_known_value():
    # (1.959964 + 0.841621) * sqrt(2 * 0.25 / 100) = 2.801585 * 0.0707107
    assert mde_proportion(0.5, 100) == pytest.approx(0.198102, rel=1e-5)


@pytest.mark.parametrize("alpha", [0.05, 0.025, 0.05 / 3])
def test_mde_mean_matches_statsmodels(alpha):
    sd, n = 15.0, 21306
    standardized = NormalIndPower().solve_power(nobs1=n, alpha=alpha, power=0.8, ratio=1)
    assert mde_mean(sd, n, alpha) == pytest.approx(standardized * sd, rel=1e-4)


def test_mde_proportion_equals_mde_mean_with_bernoulli_sd():
    p = 0.15
    assert mde_proportion(p, 5000) == pytest.approx(mde_mean(np.sqrt(p * (1 - p)), 5000))


@pytest.mark.parametrize("effect", [0.0, 0.005, 0.01, -0.01])
def test_power_at_effect_matches_statsmodels(effect):
    sd, n, alpha = np.sqrt(0.15 * 0.85), 21306, 0.05 / 3
    expected = NormalIndPower().power(effect_size=effect / sd, nobs1=n, alpha=alpha, ratio=1)
    assert power_at_effect(effect, sd, n, alpha) == pytest.approx(expected)


def test_power_at_zero_effect_equals_alpha():
    assert power_at_effect(0.0, 1.0, 1000, alpha=0.05) == pytest.approx(0.05)


def test_power_at_mde_is_target_power():
    sd, n, alpha = 2.0, 500, 0.05
    assert power_at_effect(mde_mean(sd, n, alpha), sd, n, alpha) == pytest.approx(0.8, abs=1e-3)
