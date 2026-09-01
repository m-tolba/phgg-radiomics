"""Externally validate the paper's frozen Cox model on YOUR cohort.

No patient data from the original study is needed: the model (feature names +
Cox coefficients) is read from model/paper_model.json, which ships with the
repository.

Your input table (.csv or .xlsx) needs one row per patient and, by NAME (any
column order; extra columns are ignored):
  - os      overall survival in months
  - status  1 = deceased (event), 0 = alive / censored  (or "Deceased"/"Alive")
  - the model's five radiomics feature columns (see model/paper_model.json or
    example_data/input_template.csv), extracted with the settings in
    pyradiomics_params.yaml and prefixed with the sequence ('t1_'/'t2_')
  - additionally 'age' (months) and 'sex' (0 = M, 1 = F) for --model combined

What it reports (see README -> "Testing the published model on your data"):
  1. Discrimination: censored concordance index (Harrell's C) of the frozen
     risk score on your cohort.
  2. Risk stratification: Kaplan-Meier curves + log-rank test, splitting your
     cohort at (a) the published training-cohort median risk score and
     (b) your own cohort's median (a mild recalibration of the cutoff).
  3. Calibration slope: coefficient of a univariable Cox fit of your data on
     the frozen linear predictor. ~1.0 means the published effect sizes
     transfer; <1 means they are too extreme for your population.

Usage:
  python validate.py your_cohort.csv
  python validate.py your_cohort.xlsx --model combined --plot my_km.png
"""

import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import logrank_test
from sksurv.metrics import concordance_index_censored

from phgg_common import EVENT_COL, TIME_COL, load_model, load_table, risk_score


def km_split(df, lp, threshold, label, ax=None):
    """KM curves + log-rank for a high/low split of lp at threshold."""
    high = df[lp > threshold]
    low = df[lp <= threshold]
    if len(high) == 0 or len(low) == 0:
        print(f"  [{label}] threshold {threshold:.4f} puts all patients in one "
              f"group (high={len(high)}, low={len(low)}) - skipping.")
        return None
    lr = logrank_test(
        high[TIME_COL], low[TIME_COL],
        event_observed_A=high[EVENT_COL], event_observed_B=low[EVENT_COL],
    )
    print(f"  [{label}] high-risk n={len(high)}, low-risk n={len(low)}, "
          f"log-rank p = {lr.p_value:.4f}")
    if ax is not None:
        for sub, name in ((high, f"> threshold ({label})"),
                          (low, f"<= threshold ({label})")):
            kmf = KaplanMeierFitter()
            kmf.fit(sub[TIME_COL], event_observed=sub[EVENT_COL], label=name)
            kmf.plot(ax=ax)
    return lr.p_value


def main():
    ap = argparse.ArgumentParser(
        description="Externally validate the published pHGG radiomics Cox model.")
    ap.add_argument("data", help="your cohort table (.csv or .xlsx)")
    ap.add_argument("--model-file", default="model/paper_model.json",
                    help="frozen model JSON (default: the published model)")
    ap.add_argument("--model", choices=["radiomics", "combined"],
                    default="radiomics",
                    help="model variant: 'radiomics' (5 radiomics features; "
                         "default) or 'combined' (age + sex + radiomics, the "
                         "published Fig. 1 model)")
    ap.add_argument("--plot", default="results/validate_KM.png",
                    help="output path for the Kaplan-Meier figure")
    args = ap.parse_args()

    model = load_model(args.model_file)
    is_paper_model = "variants" in model
    variant = model.get("variants", {}).get(args.model, model)
    coefficients = variant["coefficients"]
    train_threshold = variant.get("training_median_risk_score")
    train_label = ("published median" if is_paper_model
                   else "model's training median")

    df = load_table(args.data)
    n_events = int(df[EVENT_COL].sum())
    print(f"Cohort: {len(df)} patients, {n_events} events "
          f"({n_events / len(df):.0%})")
    print(f"Model:  '{args.model}' variant, {len(coefficients)} features "
          f"(from {args.model_file})")
    if n_events < 10:
        print("  WARNING: fewer than 10 events - all estimates below will be "
              "unstable.")

    # --- 1. Discrimination -------------------------------------------------
    lp = risk_score(df, coefficients)
    c_index = concordance_index_censored(
        df[EVENT_COL].astype(bool), df[TIME_COL], lp)[0]
    print(f"\n1. Discrimination - concordance index: {c_index:.3f}")
    if is_paper_model:
        print("   (published cross-validated concordance: radiomics 0.75, "
              "combined 0.78, clinical 0.61)")

    # --- 2. Risk stratification (Kaplan-Meier) -----------------------------
    print("\n2. Risk stratification (Kaplan-Meier + log-rank):")
    fig, ax = plt.subplots(figsize=(7, 5))
    if train_threshold is not None:
        km_split(df, lp, train_threshold, train_label, ax=None)
    km_split(df, lp, float(lp.median()), "your cohort median", ax=ax)
    ax.set_title(f"External validation - risk-stratified survival "
                 f"({args.model} model, n={len(df)})")
    ax.set_xlabel("Time (months)")
    ax.set_ylabel("Overall survival")
    import os
    os.makedirs(os.path.dirname(args.plot) or ".", exist_ok=True)
    fig.savefig(args.plot, dpi=300, bbox_inches="tight")
    print(f"   KM figure written to {args.plot}")

    # --- 3. Calibration slope ---------------------------------------------
    cal = pd.DataFrame({TIME_COL: df[TIME_COL], EVENT_COL: df[EVENT_COL],
                        "lp": lp})
    try:
        cph = CoxPHFitter()
        cph.fit(cal, duration_col=TIME_COL, event_col=EVENT_COL)
        slope = float(cph.params_["lp"])
        lo, hi = cph.confidence_intervals_.loc["lp"]
        print(f"\n3. Calibration slope: {slope:.2f} (95% CI {lo:.2f}-{hi:.2f})")
        print("   ~1.0: published effect sizes transfer to your cohort; "
              "<1: too extreme (consider recalibration / re-estimation, "
              "see README).")
    except Exception as e:  # e.g. convergence failure on tiny cohorts
        print(f"\n3. Calibration slope could not be estimated: {e}")

    print("\nDone. To go beyond validation (recalibrate or retrain on your "
          "data), see train.py and README -> 'Building a new or updated model'.")


if __name__ == "__main__":
    main()
