from pathlib import Path

import pandas as pd

BLUE = "#257de0"
ORANGE = "#f47230"
TEXT = "#191919"
TEXT_MUTED = "#666666"
GRID = "#e5e5e5"


def save_table(df: pd.DataFrame, out_dir: Path, name: str, index: bool = False) -> None:
    """Write a table as both CSV and markdown."""
    df.to_csv(out_dir / f"{name}.csv", index=index)
    (out_dir / f"{name}.md").write_text(df.to_markdown(index=index, floatfmt=".4g") + "\n")


def style_axes(ax, grid_axis: str = "y") -> None:
    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)
    for side in ["left", "bottom"]:
        ax.spines[side].set_color(GRID)
    ax.tick_params(colors=TEXT_MUTED)
    getattr(ax, f"{grid_axis}axis").grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
