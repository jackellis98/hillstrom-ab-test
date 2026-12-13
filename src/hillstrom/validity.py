import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats


def srm_test(counts, expected_shares) -> dict:
    """Chi-square goodness-of-fit test of observed arm counts against the intended split."""
    counts = np.asarray(counts, dtype=float)
    shares = np.asarray(expected_shares, dtype=float)
    expected = counts.sum() * shares / shares.sum()
    chi2 = float(np.sum((counts - expected) ** 2 / expected))
    dof = len(counts) - 1
    return {"chi2": chi2, "dof": dof, "p_value": float(stats.chi2.sf(chi2, dof))}


def srm_by_level(df, columns, arm_col, arms, expected_shares, alpha=0.001) -> pd.DataFrame:
    """SRM test within each level of each column, with a Bonferroni-corrected threshold."""
    rows = []
    for col in columns:
        for level, group in df.groupby(col, observed=True):
            counts = group[arm_col].value_counts().reindex(arms, fill_value=0)
            row = {"variable": col, "level": str(level)}
            row.update({f"n_{arm}": int(counts[arm]) for arm in arms})
            row.update(srm_test(counts.values, expected_shares))
            rows.append(row)
    out = pd.DataFrame(rows)
    out["bonferroni_alpha"] = alpha / len(out)
    out["flagged"] = out["p_value"] < out["bonferroni_alpha"]
    return out


def smd_continuous(x_t, x_c) -> float:
    """(mean_t - mean_c) / sqrt((var_t + var_c) / 2), with sample variances (ddof=1)."""
    x_t = np.asarray(x_t, dtype=float)
    x_c = np.asarray(x_c, dtype=float)
    pooled_sd = np.sqrt((x_t.var(ddof=1) + x_c.var(ddof=1)) / 2)
    return float((x_t.mean() - x_c.mean()) / pooled_sd)


def smd_binary(p_t: float, p_c: float) -> float:
    """(p_t - p_c) / sqrt((p_t(1-p_t) + p_c(1-p_c)) / 2)."""
    pooled_sd = np.sqrt((p_t * (1 - p_t) + p_c * (1 - p_c)) / 2)
    return float((p_t - p_c) / pooled_sd)


def _binary_row(name, ind_t, ind_c) -> dict:
    p_t, p_c = float(np.mean(ind_t)), float(np.mean(ind_c))
    return {"covariate": name, "type": "binary", "mean_treated": p_t, "mean_control": p_c,
            "smd": smd_binary(p_t, p_c), "variance_ratio": np.nan}


def balance_table(df, arm_col, treated, control, continuous, binary, categorical) -> pd.DataFrame:
    """SMD of each covariate (and each level of each categorical) for one treated arm vs control."""
    t = df[df[arm_col] == treated]
    c = df[df[arm_col] == control]
    rows = []
    for col in continuous:
        rows.append({
            "covariate": col, "type": "continuous",
            "mean_treated": t[col].mean(), "mean_control": c[col].mean(),
            "smd": smd_continuous(t[col], c[col]),
            "variance_ratio": t[col].var() / c[col].var(),
        })
    for col in binary:
        rows.append(_binary_row(col, t[col], c[col]))
    for col in categorical:
        for level in sorted(df[col].unique()):
            rows.append(_binary_row(f"{col}={level}", t[col] == level, c[col] == level))
    out = pd.DataFrame(rows)
    out.insert(0, "treated", treated)
    return out


def design_matrix(df, numeric, categorical) -> pd.DataFrame:
    """Numeric columns plus dummy columns (first level dropped), with an intercept."""
    X = df[numeric].astype(float)
    if categorical:
        dummies = pd.get_dummies(df[categorical], drop_first=True, dtype=float)
        X = pd.concat([X, dummies], axis=1)
    return sm.add_constant(X, has_constant="add")


def joint_balance_test(df, arm_col, treated, control, numeric, categorical) -> dict:
    """Likelihood-ratio test of whether the covariates jointly predict treated vs control.

    Fits a logistic regression of the arm indicator on the covariates and compares it
    with an intercept-only model. Under successful randomization we expect no rejection.
    """
    sub = df[df[arm_col].isin([treated, control])]
    y = (sub[arm_col] == treated).astype(float)
    fit = sm.Logit(y, design_matrix(sub, numeric, categorical)).fit(disp=0)
    return {"treated": treated, "lr_stat": float(fit.llr), "dof": int(fit.df_model),
            "p_value": float(fit.llr_pvalue)}


def covariate_r2(df, outcome, numeric, categorical) -> float:
    """R-squared of an OLS regression of the outcome on the given covariates."""
    y = df[outcome].astype(float)
    return float(sm.OLS(y, design_matrix(df, numeric, categorical)).fit().rsquared)
