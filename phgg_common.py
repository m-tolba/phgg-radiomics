"""Shared helpers for the pHGG radiomics survival pipeline (train.py / validate.py).

All column access is BY NAME (not position), so external datasets only need the
required columns present, in any order. See README -> "Use with your own data".
"""

import json
import os

import numpy as np
import pandas as pd

# Columns with a reserved meaning in the cohort table. Everything else that is
# numeric is treated as a candidate radiomics feature by train.py.
TIME_COL = "os"        # overall survival, months
EVENT_COL = "status"   # 1 = deceased (event), 0 = alive / censored
CLINICAL_COLS = ["age", "sex"]
RESERVED_COLS = [
    "id", "sex", "age", "status", "os", "location", "path", "peds",
    "institution", "risk_score",
]

STATUS_MAP = {
    "Deceased": 1, "deceased": 1,
    "Alive": 0, "alive": 0,
    "Unknown": 0, "unknown": 0,
}
SEX_MAP = {"M": 0, "m": 0, "Male": 0, "male": 0,
           "F": 1, "f": 1, "Female": 1, "female": 1}


def load_table(path):
    """Load a patient table from .csv or .xlsx and normalize the label columns.

    Requires columns `os` (survival time in months) and `status` (event
    indicator). String labels ("Deceased"/"Alive", "M"/"F") are converted to
    the numeric encoding used throughout the pipeline; numeric columns pass
    through unchanged.
    """
    ext = os.path.splitext(path)[1].lower()
    if ext in (".xlsx", ".xls"):
        df = pd.read_excel(path)
    elif ext == ".csv":
        df = pd.read_csv(path)
    else:
        raise ValueError(f"Unsupported file type '{ext}' (use .csv or .xlsx)")

    # Drop a spreadsheet index column if present (unnamed first column).
    df = df.loc[:, ~df.columns.astype(str).str.startswith("Unnamed")]

    for col in (TIME_COL, EVENT_COL):
        if col not in df.columns:
            raise ValueError(
                f"Input file is missing required column '{col}'. "
                f"Expected '{TIME_COL}' (overall survival, months) and "
                f"'{EVENT_COL}' (1 = deceased, 0 = alive/censored)."
            )

    df[EVENT_COL] = (
        df[EVENT_COL].map(lambda v: STATUS_MAP.get(str(v).strip(), v))
        .astype(float)
    )
    if not df[EVENT_COL].isin([0.0, 1.0]).all():
        bad = sorted(df.loc[~df[EVENT_COL].isin([0.0, 1.0]), EVENT_COL].unique())
        raise ValueError(f"Column '{EVENT_COL}' must be 0/1 (or Alive/Deceased); got {bad}")
    df[TIME_COL] = df[TIME_COL].astype(float)

    if "sex" in df.columns:
        df["sex"] = df["sex"].map(lambda v: SEX_MAP.get(str(v).strip(), v)).astype(float)
    if "age" in df.columns:
        df["age"] = df["age"].astype(float)
    return df


def radiomics_columns(df):
    """All non-reserved numeric columns = candidate radiomics features."""
    cols = []
    for c in df.columns:
        if c in RESERVED_COLS:
            continue
        if pd.api.types.is_numeric_dtype(df[c]):
            cols.append(c)
    return cols


def check_features(df, features, context=""):
    """Raise a readable error listing any missing feature columns."""
    missing = [f for f in features if f not in df.columns]
    if missing:
        raise ValueError(
            f"Input file is missing {len(missing)} required feature column(s)"
            f"{' for ' + context if context else ''}:\n  - "
            + "\n  - ".join(missing)
            + "\nFeature names must exactly match the PyRadiomics output names "
            "prefixed with the MRI sequence ('t1_' or 't2_'); see README -> "
            "'Use with your own data'."
        )


def risk_score(df, coefficients):
    """Cox linear predictor: sum_i coef_i * feature_i (uncentered, as in the paper)."""
    features = list(coefficients.keys())
    check_features(df, features)
    coefs = pd.Series(coefficients)
    return df[features].astype(float).mul(coefs).sum(axis=1)


def save_model(path, model):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w") as f:
        json.dump(model, f, indent=2)


def load_model(path):
    with open(path) as f:
        model = json.load(f)
    for key in ("features", "coefficients"):
        if key not in model:
            raise ValueError(f"Model file {path} is missing '{key}'")
    return model
