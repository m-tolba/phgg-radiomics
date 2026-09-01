"""Train a pHGG radiomics Cox survival model on YOUR cohort.

Runs the exact procedure from the paper's Methods on an arbitrary input table:

  1. Outer 5-fold cross-validation (train ~80% / test ~20%, every fold tested
     once) to estimate out-of-sample concordance honestly.
  2. Inside each training fold, mRMR feature selection (pymRMRe ensemble
     survival mode) repeated over an inner 5-fold split; the most frequently
     selected features are kept.
  3. A Cox proportional-hazards model fit on the selected features, scored on
     the held-out fold (censored concordance index).
  4. A FINAL model refit on the full dataset with the overall most-selected
     features, exported as JSON in the same format as model/paper_model.json -
     so others can run validate.py against YOUR model.

Input table (.csv or .xlsx): one row per patient with columns, by NAME
(any order; non-numeric extras are ignored):
  - os      overall survival in months
  - status  1 = deceased (event), 0 = alive / censored  (or "Deceased"/"Alive")
  - radiomics feature columns (any number), extracted per
    pyradiomics_params.yaml and prefixed with the sequence ('t1_'/'t2_')
  - optionally 'age' (months) and 'sex' (0 = M, 1 = F) for --clinical

Usage:
  python train.py your_cohort.csv
  python train.py your_cohort.xlsx --clinical --num-features 5 --output model/my_model.json

To RE-ESTIMATE the published model's coefficients on your cohort (keep the
paper's five features, skip feature selection):
  python train.py your_cohort.csv --fixed-features model/paper_model.json
"""

import argparse
from collections import Counter

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from sklearn.model_selection import KFold
from sksurv.linear_model import CoxPHSurvivalAnalysis
from sksurv.metrics import concordance_index_censored
from sksurv.util import Surv

import pymrmre

from phgg_common import (CLINICAL_COLS, EVENT_COL, TIME_COL, check_features,
                         load_model, load_table, radiomics_columns, risk_score,
                         save_model)


def select_features_mrmr(X_train, y_train, num_folds, num_features):
    """mRMR ensemble survival selection over an inner K-fold split.

    Mirrors the paper: run mRMR on each inner training subset, then keep the
    `num_features` most frequently selected features.
    """
    best_features = []
    kf_inner = KFold(n_splits=num_folds)
    for train_inner_index, _ in kf_inner.split(X_train):
        X_inner = X_train.iloc[train_inner_index].astype(float)
        y_inner = y_train.iloc[train_inner_index].astype(float)
        solutions = pymrmre.mrmr.mrmr_ensemble_survival(
            features=X_inner, targets=y_inner,
            solution_length=num_features, solution_count=num_features,
        )
        flat = [item for sublist in solutions.iloc[0] for item in sublist]
        flat = [f for f in flat if f not in ("time", EVENT_COL)]
        best_features.append(flat)

    flat_features = [item for sublist in best_features for item in sublist]
    return [f for f, _ in Counter(flat_features).most_common(num_features)]


def cross_validate(X, y, num_folds, num_features, fixed_features=None):
    """Outer K-fold CV: (mRMR selection unless fixed) + Cox + concordance."""
    Cs, feats = [], []
    kf_outer = KFold(n_splits=num_folds)
    for fold_idx, (train_index, test_index) in enumerate(kf_outer.split(X)):
        X_train, X_test = X.iloc[train_index], X.iloc[test_index]
        y_train = y.iloc[train_index].astype(float)
        y_test = y.iloc[test_index].astype(float)

        if fixed_features is not None:
            chosen = list(fixed_features)
        else:
            chosen = select_features_mrmr(X_train, y_train, num_folds,
                                          num_features)

        y_surv = Surv.from_arrays(y_train[EVENT_COL].values,
                                  y_train[TIME_COL].values)
        est = CoxPHSurvivalAnalysis().fit(X_train[chosen].values, y_surv)
        pred = est.predict(X_test[chosen].values)
        C = concordance_index_censored(
            y_test[EVENT_COL].astype(bool), y_test[TIME_COL], pred)[0]
        Cs.append(C)
        feats.append(chosen)
        print(f"  fold {fold_idx + 1}/{num_folds}: concordance {C:.3f}   "
              f"features: {chosen}")

    avg = float(np.mean(Cs))
    se = float(np.std(Cs) / np.sqrt(num_folds))
    return Cs, feats, avg, avg - 1.96 * se, avg + 1.96 * se


def main():
    ap = argparse.ArgumentParser(
        description="Train a radiomics Cox survival model on your own cohort.")
    ap.add_argument("data", help="your cohort table (.csv or .xlsx)")
    ap.add_argument("--clinical", action="store_true",
                    help="also include age + sex as candidate features "
                         "(the paper's 'combined' model)")
    ap.add_argument("--num-features", type=int, default=5,
                    help="number of radiomics features to select (default 5)")
    ap.add_argument("--folds", type=int, default=5,
                    help="number of cross-validation folds (default 5)")
    ap.add_argument("--seed", type=int, default=42,
                    help="random seed (row shuffle + mRMR tie-breaking)")
    ap.add_argument("--fixed-features", metavar="MODEL_JSON",
                    help="skip feature selection: re-estimate Cox coefficients "
                         "for the feature list in this model file (e.g. "
                         "model/paper_model.json) on your cohort")
    ap.add_argument("--output", default="model/my_model.json",
                    help="where to write the trained model JSON")
    args = ap.parse_args()

    np.random.seed(args.seed)

    df = load_table(args.data)
    n_events = int(df[EVENT_COL].sum())
    print(f"Cohort: {len(df)} patients, {n_events} events "
          f"({n_events / len(df):.0%})")
    if len(df) < 2 * args.folds:
        raise SystemExit(f"Need at least {2 * args.folds} patients for "
                         f"{args.folds}-fold cross-validation.")
    if n_events < 10:
        print("  WARNING: fewer than 10 events - the fitted model will be "
              "very unstable.")

    fixed = None
    if args.fixed_features:
        fixed = load_model(args.fixed_features)["features"]
        fixed = [f for f in fixed if f not in CLINICAL_COLS] \
            + ([f for f in fixed if f in CLINICAL_COLS] if args.clinical else [])
        check_features(df, fixed, context="--fixed-features")
        feature_cols = list(fixed)
        print(f"Re-estimating coefficients for {len(fixed)} fixed features "
              f"from {args.fixed_features}")
    else:
        feature_cols = radiomics_columns(df)
        if args.clinical:
            missing = [c for c in CLINICAL_COLS if c not in df.columns]
            if missing:
                raise SystemExit(f"--clinical requires columns {missing}")
            feature_cols = sorted(set(feature_cols) | set(CLINICAL_COLS))
        print(f"Candidate features: {len(feature_cols)} "
              f"(clinical {'included' if args.clinical else 'excluded'})")

    if df[feature_cols].isna().any().any():
        bad = df[feature_cols].columns[df[feature_cols].isna().any()].tolist()
        raise SystemExit(f"Feature columns contain missing values: {bad[:10]}")

    # Shuffle rows once (seeded), then shuffle the feature column order so
    # mRMR tie-breaking is not column-order dependent - as in the paper.
    df = df.sample(frac=1, random_state=args.seed).reset_index(drop=True)
    X = df[list(np.random.permutation(feature_cols))].astype(float)
    y = df[[EVENT_COL, TIME_COL]].astype(float)

    print(f"\n{args.folds}-fold cross-validation "
          f"({'fixed features' if fixed else 'mRMR selection in each fold'}):")
    Cs, feats, avg, lo, hi = cross_validate(
        X, y, args.folds, args.num_features, fixed_features=fixed)
    print(f"\nCross-validated concordance: {avg:.3f} (95% CI {lo:.3f}-{hi:.3f})")

    if fixed:
        final_features = list(fixed)
    else:
        flat = [f for sub in feats for f in sub]
        final_features = [f for f, _ in
                          Counter(flat).most_common(args.num_features)]
    print(f"\nFinal feature set: {final_features}")

    # ---- Final model: refit on the FULL cohort ---------------------------
    cph = CoxPHFitter()
    cph.fit(df[[TIME_COL, EVENT_COL] + final_features].astype(float),
            duration_col=TIME_COL, event_col=EVENT_COL)
    cph.print_summary()

    coefficients = {f: float(cph.params_[f]) for f in final_features}
    lp = risk_score(df, coefficients)
    model = {
        "name": "pHGG radiomics Cox survival model (user-trained)",
        "trained_on": f"{args.data} (n={len(df)}, events={n_events})",
        "procedure": ("re-estimated coefficients for fixed features"
                      if fixed else
                      f"mRMR ({args.num_features} features) + Cox inside "
                      f"{args.folds}-fold CV, refit on full cohort"),
        "seed": args.seed,
        "time_col": TIME_COL,
        "time_units": "months",
        "event_col": EVENT_COL,
        "cross_validated_concordance": {"mean": avg, "ci95": [lo, hi],
                                        "per_fold": [float(c) for c in Cs]},
        "features": final_features,
        "coefficients": coefficients,
        "hazard_ratios": {f: float(v) for f, v in cph.hazard_ratios_.items()},
        "p_values": {f: float(v) for f, v in cph.summary["p"].items()},
        "training_feature_means": {f: float(df[f].astype(float).mean())
                                   for f in final_features},
        "training_median_risk_score": float(lp.median()),
        "training_concordance_in_sample": float(cph.concordance_index_),
    }
    save_model(args.output, model)
    print(f"\nWrote {args.output} - evaluate it on another cohort with:\n"
          f"  python validate.py other_cohort.csv --model-file {args.output}")


if __name__ == "__main__":
    main()
