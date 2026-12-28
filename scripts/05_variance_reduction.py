"""Milestone 5: variance reduction (secondary), as pre-registered in section 8.

Plan: docs/preregistration.md, section 8, with the clarifications in deviation D-2.
This script is run ONCE on the real data. The milestone 4 (unadjusted) results stay primary (D-2/K7).

Order:
  0. Data check: SHA-256 of the data file and arm counts must match the plan (D-1, D-2/K9).
  1. Lin (2013) regression adjustment with HC2 SEs for visit, conversion and spend, C1-C3,
     each comparison fitted on its two arms (K1-K4). Holm within each metric (K8).
  2. Check that the unadjusted fits reproduce milestone 4.
  3. Observed CI narrowing vs the prediction from milestone 2's control-arm R² (K6).
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from hillstrom.data import ARMS, hillstrom_csv_path, load_hillstrom, sha256_file
from hillstrom.inference import classify_effect, lin_family
from hillstrom.report import BLUE, ORANGE, TEXT, TEXT_MUTED, save_table, style_axes
from hillstrom.validity import design_matrix

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "m5"
M4 = ROOT / "results" / "m4"
M2_R2 = ROOT / "results" / "m2" / "r2_control.csv"

EXPECTED_SHA256 = "bab6578f60db5d792f1c2372c502f029152a5249cf5ea84390f3b7f885d7234f"
EXPECTED_COUNTS = {"control": 21306, "mens": 21307, "womens": 21387}

ALPHA = 0.05            # family-wise, two-sided, Holm within each metric (section 4, D-2/K8)
CI_ALPHA = 0.05 / 3     # 98.33% Bonferroni intervals (section 4)
DELTA_VISIT = 0.01      # smallest meaningful visit effect: 1.0 pp (section 6)

# Section 8 covariates (D-2/K2). mens and womens here are past-purchase flags, not arms.
NUMERIC = ["recency", "log_history", "mens", "womens", "newbie"]
CATEGORICAL = ["zip_code", "channel"]

COMPARISONS = [  # effect = arm_a - arm_b (D-1/J8)
    ("C1", "mens", "control"),
    ("C2", "womens", "control"),
    ("C3", "mens", "womens"),
]
LABELS = {"C1": "C1  mens − control", "C2": "C2  womens − control", "C3": "C3  mens − womens"}
METRICS = [("visit", 100, "pp"), ("conversion", 100, "pp"), ("spend", 1, "$")]


def check_data(df: pd.DataFrame) -> pd.DataFrame:
    path = hillstrom_csv_path()
    digest = sha256_file(path)
    if digest != EXPECTED_SHA256:
        raise RuntimeError(f"Data file hash {digest} does not match the pre-registered {EXPECTED_SHA256}")
    counts = {arm: int(n) for arm, n in df["arm"].value_counts().items()}
    if counts != EXPECTED_COUNTS:
        raise RuntimeError(f"Arm counts {counts} do not match the pre-registered {EXPECTED_COUNTS}")
    rows = [("data_file", path.name), ("sha256", digest), ("sha256_matches_preregistration", True)]
    rows += [(f"n_{arm}", counts[arm]) for arm in ARMS]
    rows += [("arm_counts_match_preregistration", True)]
    return pd.DataFrame(rows, columns=["item", "value"])


def build_covariates(df: pd.DataFrame) -> pd.DataFrame:
    assert (df["history"] > 0).all(), "history must be positive to take its log"
    df = df.assign(log_history=np.log(df["history"]))
    return design_matrix(df, NUMERIC, CATEGORICAL).drop(columns="const")


def predicted_narrowing() -> dict:
    """1 - sqrt(1 - R²) from milestone 2, all covariates with log(history), control arm (D-2/K6)."""
    r2 = pd.read_csv(M2_R2).set_index("covariates").loc["all (log_history)"]
    return {metric: float(r2[f"ci_shrink_{metric}"]) for metric, _, _ in METRICS}


def check_reproduces_m4(metric: str, table: pd.DataFrame, m4: pd.DataFrame) -> pd.DataFrame:
    """Unadjusted HC2 must give M4's estimates exactly; its SE equals Welch for spend and is
    within a factor sqrt(n/(n-1)) of the Wald SE for visit and conversion."""
    se_tolerance = 1e-9 if metric == "spend" else 1e-3
    out = pd.DataFrame({
        "metric": metric, "comparison": table["comparison"],
        "estimate_m4": m4["estimate"], "estimate_unadj": table["estimate_unadj"],
        "se_m4": m4["se"], "se_unadj": table["se_unadj"],
    })
    out["estimate_matches"] = np.isclose(out["estimate_unadj"], out["estimate_m4"], rtol=1e-9, atol=0)
    out["se_matches"] = np.isclose(out["se_unadj"], out["se_m4"], rtol=se_tolerance, atol=0)
    if not (out["estimate_matches"] & out["se_matches"]).all():
        raise RuntimeError(f"{metric}: unadjusted fit does not reproduce milestone 4\n{out}")
    return out


def notes(row) -> str:
    """D-2/K7: report differences from milestone 4; milestone 4 stands."""
    parts = []
    if row["holm_ci_conflict"]:
        parts.append("significant (Holm); the 98.33% interval includes 0 because Bonferroni intervals "
                     "are conservative" if row["significant_holm"]
                     else "not significant (Holm) although the 98.33% interval excludes 0")
    differs = []
    if row["significant_holm"] != row["significant_holm_m4"]:
        differs.append("Holm decision")
    if row["ci_excludes_0"] != row["ci_excludes_0_m4"]:
        differs.append("whether the interval excludes 0")
    if "category" in row and row["category"] != row["category_m4"]:
        differs.append("visit category")
    if differs:
        parts.append(f"adjusted analysis differs ({', '.join(differs)}); milestone 4 result stands")
    return "; ".join(parts)


def summary_table(metric: str, table: pd.DataFrame, scale: float, unit: str) -> pd.DataFrame:
    out = pd.DataFrame({
        "metric": metric,
        "comparison": table["comparison"].map(LABELS),
        f"m4 estimate ({unit})": table["estimate_m4"] * scale,
        f"m4 ci_low ({unit})": table["ci_low_m4"] * scale,
        f"m4 ci_high ({unit})": table["ci_high_m4"] * scale,
        f"adjusted estimate ({unit})": table["estimate"] * scale,
        f"adjusted ci_low ({unit})": table["ci_low"] * scale,
        f"adjusted ci_high ({unit})": table["ci_high"] * scale,
        f"shift ({unit})": table["shift"] * scale,
        "shift (in SEs)": table["shift_in_se"],
        "narrowing observed (%)": table["narrowing"] * 100,
        "narrowing predicted (%)": table["narrowing_predicted"] * 100,
        "adjusted p_holm": table["p_holm"],
        "adjusted significant_holm": table["significant_holm"],
    })
    if "category" in table:
        out["m4 category"] = table["category_m4"]
        out["adjusted category (comparison only)"] = table["category"]
    out["notes"] = table.apply(notes, axis=1)
    return out


def plot_forest(tables: dict, out_dir: Path) -> None:
    panels = [("visit", "Visit (pp)", 100), ("conversion", "Conversion (pp)", 100),
              ("spend", "Spend ($ per customer)", 1)]
    fig, axes = plt.subplots(1, 3, figsize=(11, 4.1), sharey=True)
    y = np.array([2, 1, 0])
    offset = 0.14
    for ax, (metric, title, scale) in zip(axes, panels):
        t = tables[metric]
        if metric == "visit":
            ax.axvspan(-DELTA_VISIT * 100, DELTA_VISIT * 100, color="#f4f4f4", zorder=0)
            for x in [-DELTA_VISIT * 100, DELTA_VISIT * 100]:
                ax.axvline(x, color=TEXT_MUTED, linewidth=0.8, linestyle="--")
        ax.axvline(0, color=TEXT_MUTED, linewidth=0.8)
        for shift, color, suffix, label in [(offset, BLUE, "_m4", "Unadjusted (milestone 4)"),
                                            (-offset, ORANGE, "", "Lin-adjusted, HC2")]:
            ax.hlines(y + shift, t[f"ci_low{suffix}"] * scale, t[f"ci_high{suffix}"] * scale,
                      color=color, linewidth=2, label=label)
            ax.scatter(t[f"estimate{suffix}"] * scale, y + shift, color=color, s=36, zorder=3,
                       edgecolors="white", linewidths=1.5)
        style_axes(ax, grid_axis="x")
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", length=0)
        ax.set_title(title, color=TEXT, loc="left", fontsize=10)
    axes[0].set_yticks(y, [LABELS[c] for c in tables["visit"]["comparison"]])
    axes[0].set_ylim(-0.6, 2.6)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=2, frameon=False, fontsize=9, labelcolor=TEXT)
    fig.suptitle("Unadjusted vs regression-adjusted effects, 98.33% intervals; "
                 "shaded band on visit = ±1.0 pp smallest meaningful effect",
                 color=TEXT, fontsize=10, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    fig.savefig(out_dir / "forest_adjusted_vs_unadjusted.png", dpi=150)
    plt.close(fig)


def analyze(df: pd.DataFrame, out_dir: Path, m4_dir: Path = M4) -> dict:
    covariates = build_covariates(df)
    predicted = predicted_narrowing()
    tables, checks, narrowing = {}, [], []
    for metric, scale, unit in METRICS:
        table = lin_family(df, metric, COMPARISONS, covariates, CI_ALPHA, ALPHA)
        m4 = pd.read_csv(m4_dir / f"{metric}_full.csv")
        if list(m4["comparison"]) != list(table["comparison"]):
            raise RuntimeError(f"{metric}: milestone 4 comparisons are not C1, C2, C3 in order")
        checks.append(check_reproduces_m4(metric, table, m4))

        for col in ["estimate", "ci_low", "ci_high", "significant_holm", "ci_excludes_0"]:
            table[f"{col}_m4"] = m4[col]
        table["narrowing_predicted"] = predicted[metric]
        if metric == "visit":
            table["category_m4"] = m4["category"]
            table["category"] = [classify_effect(lo, hi, DELTA_VISIT)
                                 for lo, hi in zip(table["ci_low"], table["ci_high"])]

        table.to_csv(out_dir / f"{metric}_full.csv", index=False)
        save_table(summary_table(metric, table, scale, unit), out_dir, f"{metric}_summary")
        narrowing.append(pd.DataFrame({
            "metric": metric, "comparison": table["comparison"].map(LABELS),
            "se_unadjusted": table["se_unadj"] * scale, "se_adjusted": table["se"] * scale,
            "narrowing observed (%)": table["narrowing"] * 100,
            "narrowing predicted (%)": table["narrowing_predicted"] * 100,
        }))
        tables[metric] = table

    save_table(pd.concat(checks, ignore_index=True), out_dir, "m4_reproduction")
    save_table(pd.concat(narrowing, ignore_index=True), out_dir, "narrowing")
    plot_forest(tables, out_dir)
    return tables


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    df = load_hillstrom()
    save_table(check_data(df), OUT, "data_check")
    tables = analyze(df, OUT)

    for metric, table in tables.items():
        cols = ["comparison", "estimate_m4", "estimate", "ci_low", "ci_high", "narrowing",
                "narrowing_predicted", "p_holm", "significant_holm"]
        if metric == "visit":
            cols.append("category")
        print(f"\n{metric}")
        print(table[cols].to_string(index=False))
    print(f"\nOutputs written to {OUT}")


if __name__ == "__main__":
    main()
