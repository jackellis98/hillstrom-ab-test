import numpy as np
import pandas as pd
from scipy import stats


def proportion_se(p: float, n: int) -> float:
    """Standard error of a sample proportion: sqrt(p(1-p)/n)."""
    return float(np.sqrt(p * (1 - p) / n))


def mean_se(x) -> float:
    """Standard error of a sample mean: s / sqrt(n), with s the sample SD (ddof=1)."""
    x = np.asarray(x, dtype=float)
    return float(x.std(ddof=1) / np.sqrt(len(x)))


def pooled_outcome_rates(df: pd.DataFrame) -> pd.DataFrame:
    """Mean and standard error of each outcome over all rows, ignoring arm."""
    n = len(df)
    rows = []
    for col in ["visit", "conversion"]:
        p = df[col].mean()
        rows.append({"outcome": col, "n": n, "mean": p, "se": proportion_se(p, n)})
    rows.append({"outcome": "spend", "n": n, "mean": df["spend"].mean(), "se": mean_se(df["spend"])})
    return pd.DataFrame(rows)


def spend_profile(spend) -> dict:
    """Describe a zero-inflated spend variable: share of zeros, and the shape among spenders."""
    spend = np.asarray(spend, dtype=float)
    positive = spend[spend > 0]
    return {
        "n": len(spend),
        "share_zero": float(np.mean(spend == 0)),
        "n_spenders": len(positive),
        "mean_all": float(spend.mean()),
        "skew_all": float(stats.skew(spend)),
        "mean_spenders": float(positive.mean()),
        "median_spenders": float(np.median(positive)),
        "p90_spenders": float(np.quantile(positive, 0.90)),
        "max_spenders": float(positive.max()),
        "skew_spenders": float(stats.skew(positive)),
    }
