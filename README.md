# beijing-pbhms-pmf-ssi
Analysis code for base PMF (ESAT 2025.0.1), rolling-window PMF sensitivity diagnostics, and random-forest source similarity identification (SSI). Companion to the manuscript "Integrating rolling PMF and multidimensional physicochemical fingerprints for source apportionment of PM2.5-bound heavy metals in Beijing

# Source Apportionment of PM2.5-Bound Heavy Metals in Beijing: Base PMF, Rolling PMF and SSI

This repository contains the analysis code accompanying the manuscript:

**Integrating rolling PMF and multidimensional physicochemical fingerprints for source apportionment of PM2.5-bound heavy metals in Beijing**

The workflow combines ESAT-based positive matrix factorization (base PMF), a rolling-window PMF sensitivity diagnostic, and a random-forest-based source similarity identification (SSI). January 2022 is excluded throughout because of the extraordinary emission anomaly during the Spring Festival and COVID-19 control period; all reported results are based on the rerun dataset of 268 daily samples.

## Repository contents

| File | Language | Description |
|---|---|---|
| `01_BasePMF.py` | Python | Base PMF on the full time series with ESAT 2025.0.1 (Python LS-NMF path, `optimized=False`): input audit, factor-number screening (k = 2..7) with 60 random initializations, EPA Qexp diagnostics, DISP and block-bootstrap (BS, 100 runs, block size 10) error analysis, final-k selection, rotation check, and workbook/figure export. |
| `02_RollingPMF.py` | Python | Rolling-PMF sensitivity diagnostic. Nine window/step combinations (30/45/60 days x 10/15/20 days) are evaluated; the 45-day window with a 10-day step is selected by the declared ranking rule (share of windows with valid base-profile matches at cosine >= 0.60, median across-seed stability, median profile similarity to the base solution). Each window is fitted with 12 random initializations from the base profiles, using the base uncertainty matrix restricted to the window samples; windows with fewer than 20 samples are excluded. |
| `03_SSI_RandomForest.R` | R | SSI workflow for source identification: missingness screen (30% cutoff) and missForest imputation of the source-fingerprint library, correlation screen (0.70), random-forest importance ranking (top 10 features by mean decrease in Gini), repeated cross-validation tuning (ntree 100/300/500, mtry 2-5), MICE imputation of monthly ambient aggregates, and stable monthly SSI prediction (ntree = 2000, five independent training runs averaged). |
| `requirements.txt` | - | Python dependencies (pinned), including `esat==2025.0.1`. |
| `R_requirements.txt` | - | R dependencies with tested versions. |

## Usage

Run the scripts in order:

```bash
python3 01_BasePMF.py --input input_data/pmf_input.npz --output base_results \
    --reference-profiles input_data/reference_profiles.csv
python3 02_RollingPMF.py --base base_results/selected_base.npz --output rolling_results
Rscript 03_SSI_RandomForest.R ambient_fingerprints.csv source_fingerprints.csv ssi_results
```

### Inputs

- `pmf_input.npz` — arrays `X` (268 x 15 daily element concentrations, ng m-3), `U` (analytical uncertainty matrix, same shape), `dates`, `species`.
- `reference_profiles.csv` — reference source profiles (species x source) used to name and order the four base factors.
- `ambient_fingerprints.csv` — GB18030-encoded ambient physicochemical fingerprints (47 monthly aggregates; January 2022 absent).
- `source_fingerprints.csv` — UTF-8 encoded source library of 35 fingerprint samples (Motor vehicle 9, Coal combustion 14, Comprehensive dust 12). Must use English headers: `source_type`, `subtype`, `sample_id`, `source_detail`, `sampling_info`, with the factor levels `Motor vehicle` / `Coal combustion` / `Comprehensive dust`.

### Outputs

Each script writes a self-contained output directory with:

- `tables/` — a formatted Excel workbook with run settings, screening diagnostics, error-analysis audits, and daily/monthly contributions (or SSI prediction tables for the R script).
- `figures/` — publication figures (PNG 400 dpi + PDF).
- `quality_report.json` — automated consistency checks; the pipeline aborts if any check fails.
- `cache/` — intermediate seed runs enabling resumable execution (disable with `--no-resume`).

## Methodological notes

- Rolling PMF is used strictly as a time-variation sensitivity diagnostic of the base solution, not as a replacement for it; window profiles are initialized from and matched back to the base profiles (Hungarian assignment on profile cosine).
- SSI is a source-similarity index (class probability), not a mass contribution; comparisons with PMF mass shares are indicative rather than quantitative.
- In `02_RollingPMF.py`, exported monthly masses are within-month sums; percentage shares are identical to mean-based shares.
- The factor-number screen in `01_BasePMF.py` covers k = 2..7; the manuscript text should state the same range.
- The source library used for SSI contains 35 fingerprint samples.

## Environment

- Python 3.12 with the pinned packages in `requirements.txt` (`pip install -r requirements.txt`).
- R >= 4.2.2 with the packages listed in `R_requirements.txt`.

## License and citation

If you use this code, please cite the associated manuscript. Code is released for reproducibility purposes.
