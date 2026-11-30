# Persistent leukocytosis on ICU day two and in-hospital mortality in adults with pneumonia

R code for a retrospective cohort study in MIMIC-IV (version 3.1) and eICU-CRD (version 2.0). The two databases are analyzed separately. Every number, table and figure in the manuscript is produced by this code from the PhysioNet source files.

## Study design in brief

- Population: adults in their first ICU stay of a hospitalization with coded pneumonia, a first white blood cell count (WBC) above 12 x 10^9/L in [0, 24) h after ICU admission, and still in the ICU and alive in hospital beyond 48 h (landmark).
- Exposure: first WBC in [24, 48) h above 12 x 10^9/L (persistent) versus 12 x 10^9/L or lower (resolved).
- Primary outcome: in-hospital death. Secondary outcomes: death in the index ICU; in-hospital death within 7 days after the landmark.
- Models: logistic regression with cluster-robust variance (patient in MIMIC-IV, hospital in eICU-CRD), g-computation of standardized risks, sequential confounding control, sensitivity analyses, multiple imputation, competing-risk cumulative incidence, effect modification and E-values.

## Data access

The data cannot be shared. Request credentialed access on PhysioNet, complete the required training and sign the data use agreements:

- MIMIC-IV 3.1: https://doi.org/10.13026/kpb9-mt58
- eICU-CRD 2.0: https://doi.org/10.13026/C2WM1R

Download the csv.gz files. The MIMIC-IV folder must contain `hosp/` and `icu/`; the eICU-CRD folder must contain the csv.gz tables (for example `patient.csv.gz`).

## Requirements

R 4.6.1 (tested) with the packages DBI, duckdb (2.0.0), sandwich (3.1.3), survival (3.8.6), cmprsk (2.2.12), mice (3.19.0), EValue (4.1.4), ggplot2, patchwork, ragg, flextable and officer.

```r
install.packages(c("DBI", "duckdb", "sandwich", "survival", "cmprsk", "mice", "EValue",
                   "ggplot2", "patchwork", "ragg", "flextable", "officer"))
```

## Run

```sh
Rscript run_all.R \
  --mimic /path/to/mimic-iv-3.1 \
  --eicu /path/to/eicu-crd-2.0 \
  --private /secure/folder/private \
  --output /path/to/results
```

Add `--reuse` to skip the extraction step when the private extracts already exist. Keep the private and output folders outside this repository. The full run from the source files took about 3 minutes on a laptop with 16 GB of memory.

## Files

| File | Purpose |
|---|---|
| `run_all.R` | Runs the four steps in order |
| `R/01_extract.R` | Reads the csv.gz files with DuckDB, builds one row per index ICU stay and saves a patient-level extract to the private folder |
| `R/02_analysis.R` | Primary analysis in both databases first; continues only if the lower 95% confidence limit of the adjusted odds ratio exceeds 1 in both; then secondary outcomes, confounding control, sensitivity analyses, exposure gradient, competing-risk and Cox models, effect modification and E-values |
| `R/03_tables.R` | Tables (Word) from the aggregate results |
| `R/04_figures.R` | Figures (TIFF and PNG) from the aggregate results |

## Outputs

Aggregate files only: `estimates.csv`, `primary.csv`, `flow.csv`, `baseline.csv`, `missingness.csv`, `dose_categories.csv`, `trajectory.csv`, `continuous.csv`, `subgroups.csv`, `multiple_imputation.csv`, `cause_specific_cox.csv`, `cif_curves.csv`, `cif_summary.csv`, `evalue.csv`, `session.txt`, `tables.docx` and `figures/`. No patient-level data are written to the output folder.

## License

MIT License (see `LICENSE`).
