import numpy as np
from scipy.stats import norm


def mde_mean(sd: float, n_per_arm: int, alpha: float = 0.05, power: float = 0.8) -> float:
    """Minimum detectable difference in means, two-sided test, two equal arms.

    MDE = (z_{1-alpha/2} + z_{power}) * sd * sqrt(2 / n)
    """
    se_diff = sd * np.sqrt(2 / n_per_arm)
    return float((norm.ppf(1 - alpha / 2) + norm.ppf(power)) * se_diff)


def mde_proportion(p: float, n_per_arm: int, alpha: float = 0.05, power: float = 0.8) -> float:
    """Minimum detectable difference in proportions: the SD of a 0/1 outcome is sqrt(p(1-p))."""
    return mde_mean(np.sqrt(p * (1 - p)), n_per_arm, alpha, power)


def power_at_effect(effect: float, sd: float, n_per_arm: int, alpha: float = 0.05) -> float:
    """Power of a two-sided z-test to detect a true difference `effect`, two equal arms.

    Counts rejections in both tails: Phi(effect/se - z) + Phi(-effect/se - z).
    """
    se_diff = sd * np.sqrt(2 / n_per_arm)
    z_crit = norm.ppf(1 - alpha / 2)
    return float(norm.cdf(effect / se_diff - z_crit) + norm.cdf(-effect / se_diff - z_crit))
