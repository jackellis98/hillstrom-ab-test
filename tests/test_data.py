import pandas as pd
import pytest

from hillstrom.data import ARMS, COVARIATES, OUTCOMES, build_frame, load_hillstrom, sha256_file


def test_sha256_file_known_value(tmp_path):
    path = tmp_path / "abc.txt"
    path.write_bytes(b"abc")
    assert sha256_file(path) == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"


def _raw_sample():
    data = pd.DataFrame({
        "recency": [10, 6, 7],
        "history_segment": ["2) $100 - $200", "3) $200 - $350", "2) $100 - $200"],
        "history": [142.44, 329.08, 180.65],
        "mens": [1, 1, 0],
        "womens": [0, 1, 1],
        "zip_code": ["Surburban", "Rural", "Urban"],
        "newbie": [0, 1, 1],
        "channel": ["Phone", "Web", "Web"],
    })
    target = pd.DataFrame({"visit": [0, 1, 0], "conversion": [0, 1, 0], "spend": [0.0, 29.99, 0.0]})
    treatment = pd.Series(["Womens E-Mail", "No E-Mail", "Mens E-Mail"], name="segment")
    return data, target, treatment


def test_build_frame_maps_arms():
    df = build_frame(*_raw_sample())
    assert list(df["arm"]) == ["womens", "control", "mens"]
    assert list(df["arm"].cat.categories) == ARMS


def test_build_frame_fixes_suburban_typo():
    df = build_frame(*_raw_sample())
    assert "Surburban" not in set(df["zip_code"])
    assert "Suburban" in set(df["zip_code"])


def test_build_frame_column_order():
    df = build_frame(*_raw_sample())
    assert list(df.columns) == COVARIATES + ["arm"] + OUTCOMES


def test_build_frame_rejects_unknown_arm():
    data, target, treatment = _raw_sample()
    treatment[0] = "Kids E-Mail"
    with pytest.raises(ValueError, match="Kids E-Mail"):
        build_frame(data, target, treatment)


@pytest.mark.data
def test_load_hillstrom_full_dataset():
    df = load_hillstrom()
    assert df.shape == (64_000, len(COVARIATES) + 1 + len(OUTCOMES))
    assert df.isna().sum().sum() == 0
    assert set(df["arm"]) == set(ARMS)
    for col in ["visit", "conversion", "mens", "womens", "newbie"]:
        assert set(df[col].unique()) <= {0, 1}
    assert (df["spend"] >= 0).all()
    assert df["recency"].between(1, 12).all()
    # Anyone who converted must have visited, and spend > 0 exactly when converted.
    assert (df["conversion"] <= df["visit"]).all()
    assert ((df["spend"] > 0) == (df["conversion"] == 1)).all()
