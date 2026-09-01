"""Export the paper's frozen Cox models to model/paper_model.json.

FOR THE STUDY AUTHORS ONLY: this script needs the patient-level cohort file
(pediatric_all_08-2023.xlsx), which is not distributed. The exported JSON
contains NO patient data — only the model itself (feature names, Cox
coefficients / hazard ratios, cohort-level aggregates such as the median risk
score used as the published stratification threshold) — and IS committed to the
repository so that external groups can run validate.py without any data from us.

Two model variants are exported (both from the paper):
  - "radiomics": Cox on the five selected radiomics features (paper Table 2
    radiomics rows; the risk score behind the Kaplan-Meier analysis).
  - "combined":  Cox on age + sex + the five radiomics features (paper Table 2;
    the model behind the published Fig. 1 risk stratification).

Usage:  python export_paper_model.py [--data pediatric_all_08-2023.xlsx]
"""

import argparse

from lifelines import CoxPHFitter

from phgg_common import EVENT_COL, TIME_COL, load_table, risk_score, save_model

# The five radiomics features reported in the paper (Table 2).
PAPER_FEATURES = [
    "t1_log-sigma-5-mm-3D_firstorder_MeanAbsoluteDeviation",
    "t1_wavelet-LLL_glrlm_HighGrayLevelRunEmphasis",
    "t2_wavelet-HLH_glcm_Idmn",
    "t2_wavelet-LHH_glrlm_LowGrayLevelRunEmphasis",
    "t2_wavelet-HLH_glszm_LowGrayLevelZoneEmphasis",
]


def fit_variant(df, features):
    cph = CoxPHFitter()
    cph.fit(
        df[[TIME_COL, EVENT_COL] + features].astype(float),
        duration_col=TIME_COL,
        event_col=EVENT_COL,
    )
    coefficients = {f: float(cph.params_[f]) for f in features}
    lp = risk_score(df, coefficients)
    return {
        "features": features,
        "coefficients": coefficients,
        "hazard_ratios": {f: float(v) for f, v in cph.hazard_ratios_.items()},
        "p_values": {f: float(v) for f, v in cph.summary["p"].items()},
        "training_feature_means": {
            f: float(df[f].astype(float).mean()) for f in features
        },
        "training_median_risk_score": float(lp.median()),
        "training_concordance_in_sample": float(cph.concordance_index_),
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", default="pediatric_all_08-2023.xlsx",
                    help="analysis-ready cohort table (authors only)")
    ap.add_argument("--output", default="model/paper_model.json")
    args = ap.parse_args()

    df = load_table(args.data)
    print(f"Cohort: {len(df)} patients, {int(df[EVENT_COL].sum())} events")

    model = {
        "name": "pHGG radiomics Cox survival model",
        "paper": "MRI-based Radiomics for Prognosis of Non-Midline, Pediatric "
                 "High-Grade Gliomas, Journal of Neuro-Oncology (2026)",
        "training_cohort": "n=77 pediatric non-midline HGG, five institutions "
                           "(patient data not distributed)",
        "time_col": TIME_COL,
        "time_units": "months",
        "event_col": EVENT_COL,
        "feature_extraction": "PyRadiomics 2.2.0, normalize scale 100, 1 mm "
                              "isotropic resampling (see pyradiomics_params.yaml)",
        "variants": {
            "radiomics": fit_variant(df, PAPER_FEATURES),
            "combined": fit_variant(df, ["age", "sex"] + PAPER_FEATURES),
        },
    }
    # Convenience top-level copy: the radiomics variant is the default in validate.py.
    model.update({k: model["variants"]["radiomics"][k]
                  for k in ("features", "coefficients")})

    save_model(args.output, model)
    print(f"Wrote {args.output}")
    for name, v in model["variants"].items():
        print(f"  {name}: {len(v['features'])} features, in-sample concordance "
              f"{v['training_concordance_in_sample']:.3f}, median risk score "
              f"{v['training_median_risk_score']:.4f}")


if __name__ == "__main__":
    main()
