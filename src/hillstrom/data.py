import pandas as pd
from sklift.datasets import fetch_hillstrom

ARM_LABELS = {
    "No E-Mail": "control",
    "Mens E-Mail": "mens",
    "Womens E-Mail": "womens",
}
ARMS = ["control", "mens", "womens"]

COVARIATES = ["recency", "history_segment", "history", "mens", "womens", "zip_code", "newbie", "channel"]
OUTCOMES = ["visit", "conversion", "spend"]


def build_frame(data: pd.DataFrame, target: pd.DataFrame, treatment: pd.Series) -> pd.DataFrame:
    df = pd.concat([data, target], axis=1)
    df["arm"] = pd.Categorical(treatment.map(ARM_LABELS), categories=ARMS)

    if df["arm"].isna().any():
        unknown = sorted(set(treatment) - set(ARM_LABELS))
        raise ValueError(f"Unknown treatment labels: {unknown}")

    # The source CSV misspells "Suburban" as "Surburban".
    df["zip_code"] = df["zip_code"].replace("Surburban", "Suburban")
    for col in ["history_segment", "zip_code", "channel"]:
        df[col] = df[col].astype("category")

    return df[COVARIATES + ["arm"] + OUTCOMES]


def load_hillstrom() -> pd.DataFrame:
    bunch = fetch_hillstrom(target_col="all")
    return build_frame(bunch.data, bunch.target, bunch.treatment)
