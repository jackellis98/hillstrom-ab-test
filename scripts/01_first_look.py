"""Milestone 1: first look at the Hillstrom data.

Outcomes are summarised pooled across arms only. Outcomes by arm are not
looked at until the pre-registration (milestone 3) is written.
"""
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

from hillstrom.data import load_hillstrom
from hillstrom.summaries import pooled_outcome_rates, spend_profile

OUT = Path(__file__).resolve().parents[1] / "results" / "m1"

BLUE = "#257de0"
TEXT = "#191919"
TEXT_MUTED = "#666666"
GRID = "#e5e5e5"


def save_table(df: pd.DataFrame, name: str, index: bool = False) -> None:
    df.to_csv(OUT / f"{name}.csv", index=index)
    (OUT / f"{name}.md").write_text(df.to_markdown(index=index, floatfmt=".4g") + "\n")


def style_axes(ax) -> None:
    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)
    for side in ["left", "bottom"]:
        ax.spines[side].set_color(GRID)
    ax.tick_params(colors=TEXT_MUTED)
    ax.yaxis.grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)


def column_overview(df: pd.DataFrame) -> pd.DataFrame:
    return pd.DataFrame({
        "column": df.columns,
        "dtype": [str(t) for t in df.dtypes],
        "n_unique": [df[c].nunique() for c in df.columns],
        "n_missing": [int(df[c].isna().sum()) for c in df.columns],
        "example": [df[c].iloc[0] for c in df.columns],
    })


def arm_sizes(df: pd.DataFrame) -> pd.DataFrame:
    counts = df["arm"].value_counts().reindex(df["arm"].cat.categories)
    return pd.DataFrame({"arm": counts.index, "n": counts.values, "share": counts.values / len(df)})


def categorical_shares(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for col in ["history_segment", "zip_code", "channel", "mens", "womens", "newbie"]:
        shares = df[col].value_counts(normalize=True).sort_index()
        rows += [{"variable": col, "level": str(level), "share": share} for level, share in shares.items()]
    return pd.DataFrame(rows)


def plot_history(df: pd.DataFrame) -> None:
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.hist(df["history"], bins=60, color=BLUE, edgecolor="white", linewidth=0.5)
    style_axes(ax)
    ax.set_xlabel("Spend in the past year ($)", color=TEXT)
    ax.set_ylabel("Customers", color=TEXT)
    ax.set_title("Pre-period spend (history), all customers", color=TEXT, loc="left")
    fig.tight_layout()
    fig.savefig(OUT / "history_hist.png", dpi=150)
    plt.close(fig)


def plot_spenders(df: pd.DataFrame) -> None:
    positive = df.loc[df["spend"] > 0, "spend"]
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.hist(positive, bins=40, color=BLUE, edgecolor="white", linewidth=0.5)
    style_axes(ax)
    ax.set_xlabel("Spend in the 2-week window ($)", color=TEXT)
    ax.set_ylabel("Customers", color=TEXT)
    share_zero = (df["spend"] == 0).mean()
    ax.set_title(
        f"Spend among the {len(positive):,} spenders, all arms pooled "
        f"({share_zero:.1%} of customers spent $0)",
        color=TEXT, loc="left", fontsize=10,
    )
    fig.tight_layout()
    fig.savefig(OUT / "spend_spenders_hist.png", dpi=150)
    plt.close(fig)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    df = load_hillstrom()

    save_table(column_overview(df), "columns")
    save_table(arm_sizes(df), "arm_sizes")
    save_table(df[["recency", "history"]].describe().T, "numeric_covariates", index=True)
    save_table(categorical_shares(df), "categorical_covariates")
    save_table(pooled_outcome_rates(df), "pooled_outcomes")
    profile = spend_profile(df["spend"])
    save_table(pd.DataFrame([profile]).T.rename(columns={0: "value"}), "spend_profile", index=True)

    plot_history(df)
    plot_spenders(df)

    print(f"Rows: {len(df):,}")
    print(arm_sizes(df).to_string(index=False))
    print(pooled_outcome_rates(df).to_string(index=False))
    print(f"Share of customers with spend = 0: {profile['share_zero']:.4f}")
    print(f"Outputs written to {OUT}")


if __name__ == "__main__":
    main()
