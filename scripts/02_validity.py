"""Milestone 2: validity checks.

1. Sample ratio mismatch (SRM): overall (alpha = 0.001) and within each covariate
   level (Bonferroni-corrected, diagnostic only).
2. Covariate balance: SMDs for each email arm vs control (primary criterion |SMD| < 0.1),
   variance ratios, and a joint likelihood-ratio test per comparison.
3. Covariate-outcome R-squared on the CONTROL ARM ONLY, to inform the M5 covariate
   choice. Outcomes are never split by arm here.
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from hillstrom.data import ARMS, load_hillstrom
from hillstrom.report import BLUE, ORANGE, TEXT, TEXT_MUTED, save_table, style_axes
from hillstrom.validity import (
    balance_table,
    covariate_r2,
    joint_balance_test,
    srm_by_level,
    srm_test,
)

OUT = Path(__file__).resolve().parents[1] / "results" / "m2"

SRM_ALPHA = 0.001
SMD_THRESHOLD = 0.1
EXPECTED_SHARES = [1 / 3, 1 / 3, 1 / 3]

CONTINUOUS = ["recency", "history", "log_history"]
BINARY = ["mens", "womens", "newbie"]
CATEGORICAL = ["zip_code", "channel", "history_segment"]

# Joint test and "all covariates" R-squared use log_history and drop history_segment,
# which is a bucketed copy of the same information.
JOINT_NUMERIC = ["recency", "log_history", "mens", "womens", "newbie"]
JOINT_CATEGORICAL = ["zip_code", "channel"]


def run_srm(df: pd.DataFrame) -> None:
    counts = df["arm"].value_counts().reindex(ARMS)
    overall = srm_test(counts.values, EXPECTED_SHARES)
    table = pd.DataFrame([{
        **{f"n_{arm}": int(counts[arm]) for arm in ARMS},
        "expected_each": len(df) / 3,
        **overall,
        "alpha": SRM_ALPHA,
        "srm_detected": overall["p_value"] < SRM_ALPHA,
    }])
    save_table(table, OUT, "srm")

    by_level = srm_by_level(
        df, ["history_segment", "zip_code", "channel", "mens", "womens", "newbie"],
        "arm", ARMS, EXPECTED_SHARES, alpha=SRM_ALPHA,
    )
    save_table(by_level, OUT, "srm_by_level")
    print(f"SRM overall: chi2={overall['chi2']:.3f}, p={overall['p_value']:.4f}")
    print(f"SRM by level: {int(by_level['flagged'].sum())} of {len(by_level)} levels flagged")


def run_balance(df: pd.DataFrame) -> pd.DataFrame:
    tables = [balance_table(df, "arm", arm, "control", CONTINUOUS, BINARY, CATEGORICAL)
              for arm in ["mens", "womens"]]
    balance = pd.concat(tables, ignore_index=True)
    balance["balanced"] = balance["smd"].abs() < SMD_THRESHOLD
    save_table(balance, OUT, "balance")

    joint = pd.DataFrame([
        joint_balance_test(df, "arm", arm, "control", JOINT_NUMERIC, JOINT_CATEGORICAL)
        for arm in ["mens", "womens"]
    ])
    save_table(joint, OUT, "joint_balance")

    print(f"Max |SMD|: {balance['smd'].abs().max():.4f}; all balanced: {balance['balanced'].all()}")
    print(joint.to_string(index=False))
    return balance


def plot_love(balance: pd.DataFrame) -> None:
    covariates = list(dict.fromkeys(balance["covariate"]))[::-1]
    y = {name: i for i, name in enumerate(covariates)}

    fig, ax = plt.subplots(figsize=(7, 7))
    ax.axvspan(-SMD_THRESHOLD, SMD_THRESHOLD, color="#f4f4f4", zorder=0)
    ax.axvline(0, color=TEXT_MUTED, linewidth=0.8)
    for x in [-SMD_THRESHOLD, SMD_THRESHOLD]:
        ax.axvline(x, color=TEXT_MUTED, linewidth=0.8, linestyle="--")

    series = [("mens", "Mens email vs control", BLUE, "o", 0.15),
              ("womens", "Womens email vs control", ORANGE, "s", -0.15)]
    for arm, label, color, marker, offset in series:
        rows = balance[balance["treated"] == arm]
        ax.scatter(rows["smd"], [y[c] + offset for c in rows["covariate"]],
                   color=color, marker=marker, s=40, label=label,
                   edgecolors="white", linewidths=1.5, zorder=3)

    # Escape "$" so matplotlib does not read "$0 - $100" as math markup.
    ax.set_yticks(range(len(covariates)), [c.replace("$", r"\$") for c in covariates])
    ax.set_xlim(-0.15, 0.15)
    style_axes(ax, grid_axis="x")
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("Standardized mean difference (treated − control)", color=TEXT)
    ax.set_title("Covariate balance: all SMDs inside ±0.1 band" if balance["balanced"].all()
                 else "Covariate balance: some SMDs outside ±0.1 band",
                 color=TEXT, loc="left")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.16), ncol=2, frameon=False,
              labelcolor=TEXT)
    ax.spines["left"].set_visible(False)
    fig.tight_layout()
    fig.savefig(OUT / "love_plot.png", dpi=150)
    plt.close(fig)


def run_r2_control(df: pd.DataFrame) -> None:
    control = df[df["arm"] == "control"]
    covariate_sets = {
        "recency": (["recency"], []),
        "history": (["history"], []),
        "log_history": (["log_history"], []),
        "history_segment": ([], ["history_segment"]),
        "mens": (["mens"], []),
        "womens": (["womens"], []),
        "newbie": (["newbie"], []),
        "zip_code": ([], ["zip_code"]),
        "channel": ([], ["channel"]),
        "all (log_history)": (JOINT_NUMERIC, JOINT_CATEGORICAL),
        "all (history)": (["recency", "history", "mens", "womens", "newbie"], JOINT_CATEGORICAL),
        "all (history_segment)": (["recency", "mens", "womens", "newbie"],
                                  JOINT_CATEGORICAL + ["history_segment"]),
    }
    rows = []
    for name, (numeric, categorical) in covariate_sets.items():
        row = {"covariates": name}
        for outcome in ["visit", "conversion", "spend"]:
            r2 = covariate_r2(control, outcome, numeric, categorical)
            row[f"r2_{outcome}"] = r2
            row[f"ci_shrink_{outcome}"] = 1 - np.sqrt(1 - r2)
        rows.append(row)
    table = pd.DataFrame(rows)
    save_table(table, OUT, "r2_control")
    print(f"R-squared on control arm (n={len(control):,}):")
    print(table[["covariates", "r2_visit", "r2_conversion", "r2_spend"]].to_string(index=False))


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    df = load_hillstrom()
    assert (df["history"] > 0).all(), "history must be positive to take its log"
    df["log_history"] = np.log(df["history"])

    run_srm(df)
    balance = run_balance(df)
    plot_love(balance)
    run_r2_control(df)
    print(f"Outputs written to {OUT}")


if __name__ == "__main__":
    main()
