"""Milestone 4: primary analysis, exactly as pre-registered.

Plan: docs/preregistration.md (tag prereg-v1), with the clarifications in deviation D-1.
This script is run ONCE on the real data. Changes after that run are logged as deviations.

Order:
  0. Data check: SHA-256 of the data file and arm counts must match the plan.
  1. Visit (primary): C1-C3, unpooled Wald 98.33% CIs and z-tests, Holm, D-1/J3 categories.
  2. Conversion (secondary): as visit, without categories (J9).
  3. Spend (secondary + guardrail): Welch 98.33% CIs, Holm, bootstrap check (J4), guardrail (J5).
"""
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

from hillstrom.data import ARMS, hillstrom_csv_path, load_hillstrom, sha256_file
from hillstrom.inference import classify_effect, mean_family, proportion_family
from hillstrom.report import BLUE, TEXT, TEXT_MUTED, save_table, style_axes

OUT = Path(__file__).resolve().parents[1] / "results" / "m4"

EXPECTED_SHA256 = "bab6578f60db5d792f1c2372c502f029152a5249cf5ea84390f3b7f885d7234f"
EXPECTED_COUNTS = {"control": 21306, "mens": 21307, "womens": 21387}

ALPHA = 0.05            # family-wise, two-sided, Holm within each metric (section 4)
CI_ALPHA = 0.05 / 3     # 98.33% Bonferroni intervals (section 4)
DELTA_VISIT = 0.01      # smallest meaningful visit effect: 1.0 pp (section 6)
N_RESAMPLES = 10_000    # bootstrap (section 7, D-1/J4)
SEED = 20261222         # bootstrap seed; comparison i uses SEED + i (D-1/J4, J10)
MIN_EVENTS = 10         # Newcombe fallback condition (D-1/J7)

COMPARISONS = [  # effect = arm_a - arm_b (D-1/J8)
    ("C1", "mens", "control"),
    ("C2", "womens", "control"),
    ("C3", "mens", "womens"),
]
LABELS = {"C1": "C1  mens − control", "C2": "C2  womens − control", "C3": "C3  mens − womens"}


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


def check_min_events(df: pd.DataFrame) -> None:
    """D-1/J7: stop rather than silently switch to Newcombe's interval."""
    for metric in ["visit", "conversion"]:
        events = df.groupby("arm", observed=True)[metric].sum()
        if (events < MIN_EVENTS).any():
            raise RuntimeError(f"{metric}: fewer than {MIN_EVENTS} events in an arm; Newcombe interval required")


def notes(row) -> str:
    parts = []
    if row["holm_ci_conflict"]:
        parts.append("significant (Holm); the 98.33% interval includes 0 because Bonferroni intervals "
                     "are conservative" if row["significant_holm"]
                     else "not significant (Holm) although the 98.33% interval excludes 0")
    disagree = row.get("welch_bootstrap_disagree", False)
    if row.get("guardrail_breached", False):
        # D-1/J10: Welch + Holm decides the guardrail; a bootstrap disagreement is shown, not used to unflag.
        parts.append("guardrail breached (Welch); bootstrap interval disagrees" if disagree
                     else "GUARDRAIL BREACHED: spend significantly below control")
    elif disagree:
        parts.append("spend inconclusive: Welch and bootstrap intervals disagree on excluding 0")
    return "; ".join(parts)


def summary_table(metric: str, table: pd.DataFrame, scale: float, unit: str) -> pd.DataFrame:
    out = pd.DataFrame({
        "metric": metric,
        "comparison": table["comparison"].map(LABELS),
        f"mean_a ({unit})": table["mean_a"] * scale,
        f"mean_b ({unit})": table["mean_b"] * scale,
        f"estimate ({unit})": table["estimate"] * scale,
        f"ci_low 98.33% ({unit})": table["ci_low"] * scale,
        f"ci_high 98.33% ({unit})": table["ci_high"] * scale,
        "relative_lift": table["relative_lift"],
        "p_value": table["p_value"],
        "p_holm": table["p_holm"],
        "significant_holm": table["significant_holm"],
    })
    if "category" in table:
        out["category"] = table["category"]
    if "boot_ci_low" in table:
        out[f"boot_ci_low ({unit})"] = table["boot_ci_low"] * scale
        out[f"boot_ci_high ({unit})"] = table["boot_ci_high"] * scale
    out["notes"] = table.apply(notes, axis=1)
    return out


def plot_forest(tables: dict, out_dir: Path) -> None:
    panels = [("visit", "Visit (pp)", 100), ("conversion", "Conversion (pp)", 100),
              ("spend", "Spend ($ per customer)", 1)]
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.4), sharey=True)
    y = [2, 1, 0]
    for ax, (metric, title, scale) in zip(axes, panels):
        t = tables[metric]
        if metric == "visit":
            ax.axvspan(-DELTA_VISIT * 100, DELTA_VISIT * 100, color="#f4f4f4", zorder=0)
            for x in [-DELTA_VISIT * 100, DELTA_VISIT * 100]:
                ax.axvline(x, color=TEXT_MUTED, linewidth=0.8, linestyle="--")
        ax.axvline(0, color=TEXT_MUTED, linewidth=0.8)
        ax.hlines(y, t["ci_low"] * scale, t["ci_high"] * scale, color=BLUE, linewidth=2)
        ax.scatter(t["estimate"] * scale, y, color=BLUE, s=40, zorder=3, edgecolors="white", linewidths=1.5)
        style_axes(ax, grid_axis="x")
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", length=0)
        ax.set_title(title, color=TEXT, loc="left", fontsize=10)
    axes[0].set_yticks(y, [LABELS[c] for c in tables["visit"]["comparison"]])
    axes[0].set_ylim(-0.6, 2.6)
    fig.suptitle("Effects with 98.33% confidence intervals (Bonferroni, 3 comparisons); "
                 "shaded band on visit = ±1.0 pp smallest meaningful effect",
                 color=TEXT, fontsize=10, x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(out_dir / "forest_plot.png", dpi=150)
    plt.close(fig)


def analyze(df: pd.DataFrame, out_dir: Path) -> dict:
    visit = proportion_family(df, "visit", COMPARISONS, CI_ALPHA, ALPHA)
    visit["category"] = [classify_effect(lo, hi, DELTA_VISIT) for lo, hi in zip(visit["ci_low"], visit["ci_high"])]

    conversion = proportion_family(df, "conversion", COMPARISONS, CI_ALPHA, ALPHA)

    spend = mean_family(df, "spend", COMPARISONS, CI_ALPHA, ALPHA, N_RESAMPLES, SEED)
    spend["guardrail_breached"] = (spend["comparison"].isin(["C1", "C2"])
                                   & spend["significant_holm"] & (spend["estimate"] < 0))

    tables = {"visit": visit, "conversion": conversion, "spend": spend}
    for metric, table in tables.items():
        table.to_csv(out_dir / f"{metric}_full.csv", index=False)

    save_table(summary_table("visit (primary)", visit, 100, "pp"), out_dir, "visit_summary")
    save_table(summary_table("conversion (secondary)", conversion, 100, "pp"), out_dir, "conversion_summary")
    save_table(summary_table("spend (secondary, guardrail)", spend, 1, "$"), out_dir, "spend_summary")

    plot_forest(tables, out_dir)
    return tables


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    df = load_hillstrom()
    save_table(check_data(df), OUT, "data_check")
    check_min_events(df)
    tables = analyze(df, OUT)

    for metric, table in tables.items():
        cols = ["comparison", "estimate", "ci_low", "ci_high", "p_value", "p_holm", "significant_holm"]
        if metric == "visit":
            cols.append("category")
        print(f"\n{metric}")
        print(table[cols].to_string(index=False))
    print(f"\nOutputs written to {OUT}")


if __name__ == "__main__":
    main()
