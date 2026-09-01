# MRI-based Radiomics for Prognosis of Non-Midline, Pediatric High-Grade Gliomas

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Python 3.10–3.11](https://img.shields.io/badge/python-3.10--3.11-blue.svg)](https://www.python.org/)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20986782.svg)](https://doi.org/10.5281/zenodo.20986782)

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
│
│   # Use-with-your-own-data toolkit (see "Use with your own data" below):
├── validate.py                     # test the PUBLISHED model on your cohort (no data from us needed)
├── train.py                        # train a NEW model on your cohort (same procedure as the paper)
├── phgg_common.py                  # shared helpers (name-based column handling, model I/O)
├── model/paper_model.json          # the frozen published model (features + Cox coefficients; NO patient data)
├── export_paper_model.py           # (authors only) regenerates model/paper_model.json from the cohort
├── pyradiomics_params.yaml         # exact PyRadiomics 2.2.0 extraction settings (900 features/sequence)
├── example_data/                   # input-format template (synthetic values) + format docs
│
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

**Working with your own cohort instead?** You don't need the notebook (or our data) at
all — see [Use with your own data](#use-with-your-own-data) for `validate.py` (test the
published model) and `train.py` (build your own).

## Use with your own data

This section is a **step-by-step guide for another institution** to test the published
model — or build a new one — using only free, open-source tools and this repository.
No data or resources from the original study team are required: the published model ships
in [`model/paper_model.json`](model/paper_model.json) (feature names and Cox coefficients
only — no patient data).

### Step 1 — Export the MRI data

Export MRI data from your hospital PACS in **DICOM** format to a desktop or server,
**after anonymization**. To test the current model you need the **axial gadolinium-enhanced
T1-weighted** and **axial T2-weighted** sequences (treatment-naïve). If you intend to build
a new model using additional sequences (e.g., T2-FLAIR, DWI, non-contrast T1), export those
as well — `train.py` accepts any number of feature columns.

### Step 2 — Segment the tumors

Import the DICOM data into free, open-source segmentation software — e.g.
**ITK-SNAP** ([itksnap.org](https://www.itksnap.org/pmwiki/pmwiki.php)) or
**3D Slicer** ([slicer.org](https://www.slicer.org/)) [1, 2] — and manually outline the
macroscopically visible tumor on the T2 image, then replicate the boundary on the
gadolinium-enhanced T1 image. Per the paper's protocol: include solid, cystic, necrotic,
and hemorrhagic components (enhancing and non-enhancing); **exclude** nonspecific
peritumoral T2 hyperintensity suggesting edema. Export each image and its segmentation
mask as **NIfTI** (`.nii.gz`) or **NRRD**.

> Segmentations in the study were performed and confirmed by pediatric neuroradiologists;
> we recommend expert review of tumor boundaries, since radiomics features are computed
> entirely from within the mask.

### Step 3 — Extract radiomics features

Extract IBSI-standardized radiomics features with the open-source **PyRadiomics**
platform ([pyradiomics.readthedocs.io](https://pyradiomics.readthedocs.io/en/latest/)) [3],
using the **exact extraction settings of the study**, which are provided in
[`pyradiomics_params.yaml`](pyradiomics_params.yaml) (intensity normalization scale 100,
resampling to isotropic 1 mm voxels, original + Laplacian-of-Gaussian + wavelet images):

```bash
pip install pyradiomics==2.2.0   # pin the study's version: values differ across versions
pyradiomics t1_image.nii.gz tumor_mask.nii.gz --param pyradiomics_params.yaml -o t1_features.csv -f csv
pyradiomics t2_image.nii.gz tumor_mask.nii.gz --param pyradiomics_params.yaml -o t2_features.csv -f csv
```

This yields 900 features per sequence (1800 per patient). Then assemble **one table with
one row per patient** (`.csv` or `.xlsx`):

- drop PyRadiomics' `diagnostics_*` columns, then prefix the T1-derived feature columns
  with **`t1_`** and the T2-derived ones with **`t2_`**, so names read
  `<seq>_<imagetype>_<class>_<feature>` — e.g. PyRadiomics'
  `wavelet-HLH_glszm_LowGrayLevelZoneEmphasis` from the T2 image becomes
  `t2_wavelet-HLH_glszm_LowGrayLevelZoneEmphasis` (with the provided parameter file the
  rest of the name already matches the study's columns exactly);
- add outcome columns `os` (overall survival, months) and `status` (1 = deceased,
  0 = alive/censored), plus optionally `age` (months) and `sex` (0 = M, 1 = F).

Columns are matched **by name, in any order**; extra columns are ignored. See
[`example_data/input_template.csv`](example_data/input_template.csv) for the format
(synthetic values) and [`example_data/README.md`](example_data/README.md) for details.
**Feature-extraction settings must match** — features extracted with different
normalization, resampling, or PyRadiomics versions are not comparable, and neither
validation nor retraining is meaningful with them.

### Step 4 — Test the published model on your data

```bash
python validate.py your_cohort.csv                    # radiomics model (paper's C = 0.75)
python validate.py your_cohort.csv --model combined   # age + sex + radiomics (Fig. 1 model)
```

`validate.py` applies the **frozen published model** (features + coefficients from
`model/paper_model.json`) to your cohort and reports the three standard external-validation
analyses:

1. **Discrimination** — censored concordance index of the published risk score on your data;
2. **Risk stratification** — Kaplan–Meier curves and log-rank test, splitting at both the
   published median risk score and your own cohort's median;
3. **Calibration slope** — a univariable Cox fit on the frozen linear predictor (~1.0 means
   the published effect sizes transfer; <1 means they are too extreme for your population).

Only the model's five feature columns (plus `os`/`status`, and `age`/`sex` for `--model
combined`) are required, so a targeted five-feature extraction is sufficient for validation.

### Step 5 — Build a new or updated model on your data

For new model development — including radiomics features derived from other MRI sequences
(e.g., T2-FLAIR, DWI) — several statistically established options exist, in increasing
order of how much your data changes the model:

1. **External validation only** (Step 4) — no model change; the strongest test of the
   published model.
2. **Recalibration of the cutoff** — `validate.py` already reports the split at your own
   cohort's median, which adapts the risk-group threshold without touching the model.
3. **Coefficient re-estimation** — keep the paper's five features but refit the Cox
   coefficients on your cohort:
   ```bash
   python train.py your_cohort.csv --fixed-features model/paper_model.json
   ```
4. **Full retraining** — rerun the entire pipeline (mRMR feature selection inside 5-fold
   cross-validation + Cox) on your feature table, exactly as in the paper's Methods:
   ```bash
   python train.py your_cohort.csv                  # radiomics only
   python train.py your_cohort.csv --clinical       # + age and sex
   ```

Either way, `train.py` reports honest cross-validated concordance, prints the final Cox
model (hazard ratios, CIs, p-values), and writes your model to `model/my_model.json` in the
same format as the published one — so the next group can evaluate *your* model with
`python validate.py their_cohort.csv --model-file model/my_model.json`.

Note that a Cox model cannot be incrementally "fine-tuned" the way a neural network can;
combining cohorts requires pooling the patient-level feature tables and running option 4 on
the combined table.

**References for this workflow**

1. ITK-SNAP — <https://www.itksnap.org/pmwiki/pmwiki.php>
2. 3D Slicer — <https://www.slicer.org/>
3. van Griethuysen JJM, Fedorov A, Parmar C, Hosny A, Aucoin N, Narayan V, Beets-Tan RGH,
   Fillion-Robin JC, Pieper S, Aerts HJWL. *Computational Radiomics System to Decode the
   Radiographic Phenotype.* Cancer Research 2017;77(21):e104–e107.
   <https://doi.org/10.1158/0008-5472.CAN-17-0339> (PyRadiomics:
   <https://pyradiomics.readthedocs.io/en/latest/>)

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
columns 2–3, and the radiomics features begin at column 11. (See the notebook's Section 2.
Note the **notebook** selects these columns by position because it targets this exact cohort
file; the `validate.py`/`train.py` scripts select columns **by name** and have no ordering
requirement.)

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
- **Scripts.** The own-data toolkit was validated end-to-end against the study cohort:
  `train.py` (seed 42) reproduces the notebook's Section 4 radiomics cross-validation
  **exactly** (same per-fold concordances, same selected features);
  `model/paper_model.json` reproduces the paper's Table 2 hazard ratios (e.g. the
  GLSZM-feature HR of 23.26 in the combined model) and the notebook's median risk score
  (−0.8884); and `validate.py` run on the training cohort returns a calibration slope of
  exactly 1.00 and the Fig. 1 log-rank result (radiomics p = 0.025, combined p = 0.0065) —
  the expected self-consistency outcomes. Models written by `train.py` are readable by
  `validate.py` (round-trip tested).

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

A machine-readable [`CITATION.cff`](CITATION.cff) is included. The code itself is archived on
**Zenodo**: [10.5281/zenodo.20986782](https://doi.org/10.5281/zenodo.20986782) (cite this DOI
to reference the software specifically; it is also reported in the paper's Code Availability
statement).

## License

[MIT](LICENSE) — for the code only. It does not cover the patient data, which are restricted
(see [Data availability](#data-availability)). `pymrmre-1.0.7/` is third-party software
redistributed under its own MIT license (see `pymrmre-1.0.7/LICENSE`).

## Contact

Corresponding authors: **Kristen W. Yeom** and **Laura M. Prolo**, Department of Neurosurgery,
Stanford University School of Medicine. Code maintainer / first author: **Mariam Tolba**.
Data-access requests should be directed to the corresponding author.
