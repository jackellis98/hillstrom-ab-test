"""Milestone 3: power, MDE and the smallest effect of interest for the pre-registration.

Uses POOLED outcome statistics only (all arms together) and arm sizes. Outcomes are
never split by arm, and control-arm rates are not computed: together with the pooled
rate they would reveal the average treatment effect.
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from hillstrom.data import load_hillstrom
from hillstrom.power import mde_mean, power_at_effect
from hillstrom.report import BLUE, TEXT, TEXT_MUTED, save_table, style_axes

OUT = Path(__file__).resolve().parents[1] / "results" / "m3"

POWER = 0.8
CONFIRMATORY_ALPHA = 0.05 / 3  # Holm's first step over 3 comparisons = Bonferroni bound
ALPHAS = {"0.05 (single test)": 0.05, "0.025 (2 tests)": 0.025, "0.0167 (3 tests)": CONFIRMATORY_ALPHA}
SESOI_VISIT = 0.01  # smallest visit lift we consider meaningful: 1 percentage point


def pooled_baselines(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for metric in ["visit", "conversion"]:
        p = df[metric].mean()
        rows.append({"metric": metric, "baseline": p, "sd": np.sqrt(p * (1 - p))})
    rows.append({"metric": "spend", "baseline": df["spend"].mean(), "sd": df["spend"].std(ddof=1)})
    return pd.DataFrame(rows)


def mde_table(baselines: pd.DataFrame, n_per_arm: int) -> pd.DataFrame:
    table = baselines.copy()
    for label, alpha in ALPHAS.items():
        mde = [mde_mean(sd, n_per_arm, alpha, POWER) for sd in table["sd"]]
        table[f"mde_abs alpha={label}"] = mde
        table[f"mde_rel alpha={label}"] = np.array(mde) / table["baseline"]
    return table


def sesoi_table(df: pd.DataFrame, visit_sd: float, n_per_arm: int) -> pd.DataFrame:
    revenue_per_visit = df["spend"].sum() / df["visit"].sum()
    return pd.DataFrame([{
        "sesoi_visit_abs": SESOI_VISIT,
        "sesoi_visit_rel": SESOI_VISIT / df["visit"].mean(),
        "mde_visit_confirmatory": mde_mean(visit_sd, n_per_arm, CONFIRMATORY_ALPHA, POWER),
        "power_at_sesoi_alpha_0.0167": power_at_effect(SESOI_VISIT, visit_sd, n_per_arm, CONFIRMATORY_ALPHA),
        "power_at_sesoi_alpha_0.05": power_at_effect(SESOI_VISIT, visit_sd, n_per_arm, 0.05),
        "pooled_revenue_per_visit": revenue_per_visit,
        "implied_revenue_per_email_at_sesoi": SESOI_VISIT * revenue_per_visit,
    }])


def plot_power_curve(visit_sd: float, n_per_arm: int) -> None:
    lifts = np.linspace(0, 0.02, 201)
    power = [power_at_effect(d, visit_sd, n_per_arm, CONFIRMATORY_ALPHA) for d in lifts]
    mde = mde_mean(visit_sd, n_per_arm, CONFIRMATORY_ALPHA, POWER)
    sesoi_power = power_at_effect(SESOI_VISIT, visit_sd, n_per_arm, CONFIRMATORY_ALPHA)

    fig, ax = plt.subplots(figsize=(7, 4))
    ax.plot(lifts * 100, power, color=BLUE, linewidth=2)
    ax.axhline(POWER, color=TEXT_MUTED, linewidth=0.8, linestyle="--")
    for x in [SESOI_VISIT, mde]:
        ax.axvline(x * 100, color=TEXT_MUTED, linewidth=0.8, linestyle=":")
    ax.annotate(f"Smallest meaningful lift: 1.00 pp\npower {sesoi_power:.0%}",
                xy=(SESOI_VISIT * 100, sesoi_power), xytext=(0.15, 0.88),
                color=TEXT, fontsize=9, arrowprops={"arrowstyle": "-", "color": TEXT_MUTED})
    ax.annotate(f"MDE at 80% power: {mde * 100:.2f} pp",
                xy=(mde * 100, POWER), xytext=(1.35, 0.55),
                color=TEXT, fontsize=9, arrowprops={"arrowstyle": "-", "color": TEXT_MUTED})
    style_axes(ax)
    ax.set_xlim(0, 2)
    ax.set_ylim(0, 1.02)
    ax.set_xlabel("True visit lift vs control (percentage points)", color=TEXT)
    ax.set_ylabel("Power", color=TEXT)
    ax.set_title(f"Power to detect a visit lift (n = {n_per_arm:,} per arm, two-sided α = 0.05/3)",
                 color=TEXT, loc="left", fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT / "visit_power_curve.png", dpi=150)
    plt.close(fig)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    df = load_hillstrom()
    n_per_arm = int(df["arm"].value_counts().min())

    baselines = pooled_baselines(df)
    visit_sd = float(baselines.loc[baselines["metric"] == "visit", "sd"].iloc[0])

    mde = mde_table(baselines, n_per_arm)
    save_table(mde, OUT, "mde")
    sesoi = sesoi_table(df, visit_sd, n_per_arm)
    save_table(sesoi.T.rename(columns={0: "value"}), OUT, "sesoi", index=True)
    plot_power_curve(visit_sd, n_per_arm)

    print(f"n per arm (smallest arm): {n_per_arm:,}")
    print(mde.T.to_string(header=False))
    print(sesoi.T.to_string(header=False))
    print(f"Outputs written to {OUT}")


if __name__ == "__main__":
    main()
