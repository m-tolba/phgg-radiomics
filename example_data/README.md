# Example input data

`input_template.csv` shows the **expected input format** for `validate.py`:
one row per patient, columns identified **by name** (any order; extra columns
are ignored). All values here are **synthetic** — they are not patients from
the study and produce meaningless results; the file exists only so you can
check that your pipeline runs (`python validate.py example_data/input_template.csv`)
and mirror the format.

Required columns:

| column | meaning |
|---|---|
| `os` | overall survival, **months** |
| `status` | `1` = deceased (event), `0` = alive/censored (or `Deceased`/`Alive`) |
| 5 radiomics columns | the paper's selected features (see `model/paper_model.json`), extracted with `pyradiomics_params.yaml` and prefixed `t1_`/`t2_` |
| `age`, `sex` | only for `--model combined` — age in **months**, sex `0` = M / `1` = F |

For `train.py` (building a new model), supply **all** your radiomics feature
columns (typically the full 1800 = 900 `t1_` + 900 `t2_`), not just these five —
every non-reserved numeric column is treated as a candidate feature.
