# MRI-based Radiomics for Prognosis of Non-Midline, Pediatric High-Grade Gliomas

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Python 3.10–3.11](https://img.shields.io/badge/python-3.10--3.11-blue.svg)](https://www.python.org/)

<!-- After Zenodo archival, add a DOI badge:
[![DOI](https://zenodo.org/badge/<github_id>.svg)](https://doi.org/10.5281/zenodo.XXXXXXX) -->

Companion analysis code for the study **“MRI-based Radiomics for Prognosis of Non-Midline,
Pediatric High-Grade Gliomas,”** *Journal of Neuro-Oncology* (2026). This repository contains
the code used to produce the paper's survival-analysis results. It contains **code only** —
no patient data (see [Data availability](#data-availability)).

## What this study does

Using treatment-naïve axial T1- and T2-weighted brain MRI from **77 children across five
pediatric institutions**, we extract 1800 IBSI radiomics features, select an optimal subset
with **minimum-redundancy maximum-relevance (mRMR)** inside k-fold cross-validation, and fit a
**multivariable Cox proportional-hazards model** of overall survival. A per-patient **risk
score** stratifies patients into high-/low-risk groups (Kaplan–Meier, log-rank). The radiomics
model reaches a concordance of **0.75** (vs. 0.61 for age + sex alone).

> Intended for researchers and reviewers reproducing or building on the study.

## Repository structure

```
.
├── pHGG_radiomics_analysis.ipynb   # the analysis pipeline — reproduces the paper end-to-end
├── requirements.txt                # pinned Python dependencies
├── CITATION.cff                    # how to cite this software + the paper
├── LICENSE                         # MIT (code only; see Data availability)
└── pymrmre-1.0.7/                  # vendored mRMR feature-selection package (third-party, MIT)
```

## Requirements

- **Python 3.10–3.11.** The paper reports Python 3.10.0; the pipeline was validated end-to-end
  on Python 3.11.
- Core libraries (full pins in [`requirements.txt`](requirements.txt)): `numpy`, `pandas`,
  `scipy`, `scikit-learn`, **`scikit-survival`** (Cox model, concordance), **`lifelines`**
  (Cox summary, Kaplan–Meier, log-rank), `matplotlib`, `openpyxl`, `ipython`.
- **`pymRMRe` 1.0.7** for feature selection — vendored in [`pymrmre-1.0.7/`](pymrmre-1.0.7/)
  (third-party, MIT-licensed; included for reproducibility because it compiles a C++/Cython
  extension and pins an exact version). A C++ compiler must be available at install time.
- The 1800 radiomics features were extracted upstream with **PyRadiomics 2.2.0** via the
  Quantitative Imaging Feature Pipeline; that step is external to this repository (the notebook
  starts from the precomputed feature table) and is described in the paper's Methods.

## Installation

```bash
git clone https://github.com/m-tolba/phgg-radiomics.git   # rename to taste
cd phgg-radiomics

python3.11 -m venv .venv && source .venv/bin/activate
pip install --upgrade pip
pip install -r requirements.txt
pip install --no-build-isolation ./pymrmre-1.0.7      # vendored mRMR package
```

## Usage / how to reproduce

```bash
jupyter notebook pHGG_radiomics_analysis.ipynb
```

Run it top to bottom. It expects the analysis-ready cohort file `pediatric_all_08-2023.xlsx`
in the repository root (see [Data availability](#data-availability)). Each section maps
directly to the paper:

| Notebook section | Reproduces | Output |
|---|---|---|
| 2. Load the study cohort | Cohort (n = 77) | — |
| 3. Cohort summary | **Table 1** (demographics) | printed |
| 4. Feature selection + model evaluation | **Table 3** (concordance: clinical 0.61 / radiomics 0.75 / combined 0.78) | printed |
| 5. Final multivariable Cox model | **Table 2** (hazard ratios, 95% CI, p) | printed |
| 6. Risk score + Kaplan–Meier | **Fig. 1** (risk-stratified survival) | `results/KM_riskscore.png` |
| 7. Ablation study | Leave-one-out feature importance | printed |
| 8. AA vs. GBM comparison | Grade comparison | `results/KM_AAvsGBM.png` |

**Selected radiomics features (paper Table 2):**
`t1_log-sigma-5-mm-3D_firstorder_MeanAbsoluteDeviation`,
`t1_wavelet-LLL_glrlm_HighGrayLevelRunEmphasis`,
`t2_wavelet-HLH_glcm_Idmn`,
`t2_wavelet-LHH_glrlm_LowGrayLevelRunEmphasis`,
`t2_wavelet-HLH_glszm_LowGrayLevelZoneEmphasis`.

## Data availability

The imaging and clinical datasets analyzed in this study are **not publicly available** because
they contain protected patient information and are governed by the institutional review board
approvals and data-sharing agreements under which they were collected. De-identified data may
be made available **from the corresponding author upon reasonable request**, subject to
institutional approval and a data-use agreement.

To run the pipeline with approved data, provide an Excel file `pediatric_all_08-2023.xlsx` with
one row per patient and columns:

```
id, sex, age, status, os, location, path, peds, institution, risk_score, <1800 radiomics features...>
```

where `status` is the event indicator (1 = deceased, 0 = alive/censored), `os` is overall
survival in months, `path` is histological grade, the clinical features `sex` and `age` are
columns 2–3, and the radiomics features begin at column 11. (See the notebook's Section 2.)

## Reproducibility notes

- **Random seed.** A fixed seed (`SEED = 42`) controls the cross-validation fold partition and
  mRMR feature ordering, so the notebook is deterministic across runs.
- **Difference from the paper.** The original analysis was run *without* a fixed seed, so the
  stochastic mRMR cross-validation in Section 4 may select a slightly different feature set and
  report concordance values (Table 3) that differ from the paper. The **final reported model is
  deterministic**: Section 5 pins the five features from the paper's Table 2 and reproduces its
  hazard ratios and p-values almost exactly, and the risk-score Kaplan–Meier analysis (Fig. 1)
  reproduces as well.
- **Validation.** The notebook was executed end-to-end on Python 3.11 with the pinned
  dependencies: every cell runs without error, Section 5 reproduces Table 2, and the Section 6
  log-rank is significant (p = 0.02). The full notebook runs in a few minutes on a laptop; no
  GPU is required.

## How to cite

Please cite the paper:

```bibtex
@article{tolba2026phgg_radiomics,
  title   = {MRI-based Radiomics for Prognosis of Non-Midline, Pediatric High-Grade Gliomas},
  author  = {Tolba, Mariam and Zhang, Michael and Duh, Jonathan K. and Liverani, Linda and
             Campion, Andrew and Chang, Julia and Supakul, Nucharin and Lober, Robert M. and
             Cheshier, Samuel H. and Mattonen, Sarah and Jaju, Alok and Yeom, Kristen W. and
             Prolo, Laura M.},
  journal = {Journal of Neuro-Oncology},
  year    = {2026},
  note    = {Volume/issue/pages/DOI to be added on publication}
}
```

A machine-readable [`CITATION.cff`](CITATION.cff) is included. To make the code itself citable
with its own DOI, create a tagged GitHub **Release** and archive it via **Zenodo**, then add the
resulting DOI here and in `CITATION.cff`.

## License

[MIT](LICENSE) — for the code only. It does not cover the patient data, which are restricted
(see [Data availability](#data-availability)). `pymrmre-1.0.7/` is third-party software
redistributed under its own MIT license (see `pymrmre-1.0.7/LICENSE`).

## Contact

Corresponding authors: **Kristen W. Yeom** and **Laura M. Prolo**, Department of Neurosurgery,
Stanford University School of Medicine. Code maintainer / first author: **Mariam Tolba**.
Data-access requests should be directed to the corresponding author.
