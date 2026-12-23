import numpy as np
import pandas as pd
from scipy import stats


def diff_proportions(x_a: int, n_a: int, x_b: int, n_b: int, alpha: float = 0.05) -> dict:
    """Difference in proportions p_a - p_b: Wald interval and z-test, both with the unpooled SE.

    SE = sqrt(p_a(1-p_a)/n_a + p_b(1-p_b)/n_b)
    """
    p_a, p_b = x_a / n_a, x_b / n_b
    diff = p_a - p_b
    se = np.sqrt(p_a * (1 - p_a) / n_a + p_b * (1 - p_b) / n_b)
    z = diff / se
    z_crit = stats.norm.ppf(1 - alpha / 2)
    return {
        "estimate": float(diff), "se": float(se),
        "ci_low": float(diff - z_crit * se), "ci_high": float(diff + z_crit * se),
        "statistic": float(z), "p_value": float(2 * stats.norm.sf(abs(z))),
    }


def welch_diff_means(a, b, alpha: float = 0.05) -> dict:
    """Difference in means mean(a) - mean(b): Welch t-test and interval (unequal variances).

    SE = sqrt(s_a^2/n_a + s_b^2/n_b); degrees of freedom from the Welch-Satterthwaite formula.
    """
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    var_a = a.var(ddof=1) / len(a)
    var_b = b.var(ddof=1) / len(b)
    se = np.sqrt(var_a + var_b)
    dof = (var_a + var_b) ** 2 / (var_a**2 / (len(a) - 1) + var_b**2 / (len(b) - 1))
    diff = a.mean() - b.mean()
    t = diff / se
    t_crit = stats.t.ppf(1 - alpha / 2, dof)
    return {
        "estimate": float(diff), "se": float(se), "dof": float(dof),
        "ci_low": float(diff - t_crit * se), "ci_high": float(diff + t_crit * se),
        "statistic": float(t), "p_value": float(2 * stats.t.sf(abs(t), dof)),
    }


def bootstrap_diff_means_ci(a, b, alpha: float = 0.05, n_resamples: int = 10_000, seed: int = 0) -> dict:
    """Percentile bootstrap interval for mean(a) - mean(b).

    Each group is resampled with replacement on its own, keeping its size.
    """
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    rng = np.random.default_rng(seed)
    diffs = np.empty(n_resamples)
    for i in range(n_resamples):
        diffs[i] = rng.choice(a, size=len(a)).mean() - rng.choice(b, size=len(b)).mean()
    low, high = np.quantile(diffs, [alpha / 2, 1 - alpha / 2])
    return {"ci_low": float(low), "ci_high": float(high)}


def holm(p_values, alpha: float = 0.05) -> tuple[np.ndarray, np.ndarray]:
    """Holm step-down correction. Returns (reject, adjusted p-values), in the input order.

    Sorted ascending, the k-th smallest p-value (k = 0, 1, ...) is multiplied by (m - k);
    adjusted p-values are made non-decreasing with a running maximum and capped at 1.
    Reject where adjusted p < alpha (strict, as in the pre-registration).
    """
    p = np.asarray(p_values, dtype=float)
    m = len(p)
    adjusted = np.empty(m)
    running_max = 0.0
    for k, idx in enumerate(np.argsort(p)):
        running_max = max(running_max, (m - k) * p[idx])
        adjusted[idx] = min(1.0, running_max)
    return adjusted < alpha, adjusted


def classify_effect(ci_low: float, ci_high: float, delta: float) -> str:
    """Place an interval [ci_low, ci_high] in one of the eight categories of deviation D-1, J3.

    Intervals are closed: an end exactly at 0 includes 0, an end exactly at +/-delta reaches delta.
    """
    if ci_low > ci_high:
        raise ValueError(f"ci_low ({ci_low}) is greater than ci_high ({ci_high})")
    if ci_low > 0:
        if ci_low >= delta:
            return "meaningful positive"
        if ci_high >= delta:
            return "positive, possibly smaller than meaningful"
        return "positive, ruled out as meaningful"
    if ci_high < 0:
        if ci_high <= -delta:
            return "meaningful negative"
        if ci_low <= -delta:
            return "negative, possibly smaller than meaningful"
        return "negative, ruled out as meaningful"
    if ci_low > -delta and ci_high < delta:
        return "no meaningful effect"
    return "inconclusive"


def _add_holm(table: pd.DataFrame, alpha: float) -> pd.DataFrame:
    reject, adjusted = holm(table["p_value"], alpha)
    table["p_holm"] = adjusted
    table["significant_holm"] = reject
    table["ci_excludes_0"] = (table["ci_low"] > 0) | (table["ci_high"] < 0)
    table["holm_ci_conflict"] = table["significant_holm"] != table["ci_excludes_0"]
    table["relative_lift"] = table["estimate"] / table["mean_b"]
    return table


def proportion_family(df, metric, comparisons, ci_alpha, alpha=0.05, arm_col="arm") -> pd.DataFrame:
    """Difference in proportions for each (label, arm_a, arm_b) comparison, with Holm across them."""
    rows = []
    for label, arm_a, arm_b in comparisons:
        y_a = df.loc[df[arm_col] == arm_a, metric]
        y_b = df.loc[df[arm_col] == arm_b, metric]
        result = diff_proportions(int(y_a.sum()), len(y_a), int(y_b.sum()), len(y_b), ci_alpha)
        rows.append({"comparison": label, "arm_a": arm_a, "arm_b": arm_b,
                     "n_a": len(y_a), "n_b": len(y_b), "mean_a": y_a.mean(), "mean_b": y_b.mean(),
                     **result})
    return _add_holm(pd.DataFrame(rows), alpha)


def mean_family(df, metric, comparisons, ci_alpha, alpha=0.05, n_resamples=10_000, seed=0,
                arm_col="arm") -> pd.DataFrame:
    """Welch difference in means with a bootstrap check for each comparison, Holm across them.

    Comparison i is bootstrapped with seed + i, so the comparisons use different resampling sequences.
    welch_bootstrap_disagree is True when exactly one of the two intervals excludes 0.
    """
    rows = []
    for i, (label, arm_a, arm_b) in enumerate(comparisons):
        y_a = df.loc[df[arm_col] == arm_a, metric].to_numpy()
        y_b = df.loc[df[arm_col] == arm_b, metric].to_numpy()
        welch = welch_diff_means(y_a, y_b, ci_alpha)
        boot = bootstrap_diff_means_ci(y_a, y_b, ci_alpha, n_resamples, seed + i)
        rows.append({"comparison": label, "arm_a": arm_a, "arm_b": arm_b,
                     "n_a": len(y_a), "n_b": len(y_b), "mean_a": y_a.mean(), "mean_b": y_b.mean(),
                     **welch, "boot_ci_low": boot["ci_low"], "boot_ci_high": boot["ci_high"]})
    table = _add_holm(pd.DataFrame(rows), alpha)
    boot_excludes_0 = (table["boot_ci_low"] > 0) | (table["boot_ci_high"] < 0)
    table["welch_bootstrap_disagree"] = table["ci_excludes_0"] != boot_excludes_0
    return table
