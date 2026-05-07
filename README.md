# MDA replication package — PM2.5 × *EGFR* in NSCLC

This is a self-contained package for replicating the primary
PM2.5 → *EGFR*-mutation association on the MD Anderson NSCLC cohort.

## Quick start

> **Tip:** if a live Zoom walk-through is planned, complete steps 1–2
> *before* the call. Initial clone + conda env build can take 5–15 min
> on a slow institutional network; you don't want to spend the meeting
> downloading.

```bash
# 1. Clone the repo (~104 MB; pre-Zoom)
git clone <repo_url>
cd mda_package

# 2. Set up the R environment (one-time; ~10 min on first install)
conda env create -f environment.yml
conda activate mda-pm25

# 3. Place your curated cohort RDS at data/cohort_mda.rds
#    (or anywhere — point cohort.paths.raw_data in config.yml at it).
#    See VARIABLE_SPEC.md for the expected columns.

# 4. Run the full pipeline + package outputs
./run.sh
```

That produces `mda_outputs_<YYYYMMDD>.tar.gz` in this directory.
**Send that tarball back to the authors. Do not include the raw cohort RDS.**

The repo's `.gitignore` already excludes `data/cohort_mda.rds` and the
`output/` directory, so accidental `git add .` will not leak patient
data — but please double-check with `git status` before any push.

## What's in this package

```
.
├── README.md                        # this file
├── config.yml                       # cohort spec (you edit raw_data path + variable mappings)
├── run.sh                           # one entry point — runs everything, packs outputs
├── pipeline/                        # analysis code (R + shared helpers)
└── data/                            # PM2.5 + SES + 15 component sidecars (~104 MB)
    ├── zip_exposure_2000_2019.rds   # all-years PM2.5 + 15 components per ZIP
    ├── 00-ses2.rds                  # ZIP-level SES (poverty, income, education)
    └── intermediate/                # 15 per-component ZIP × year sidecars
```

## What MDA needs to provide

A patient-level RDS placed at `data/cohort_mda.rds` (or anywhere — adjust
`cohort.paths.raw_data` in `config.yml`). The expected variables and the
6-step cohort filter are documented in **`VARIABLE_SPEC.md`** in this
directory. At minimum the RDS must have:

- `PATIENT_ID`, `EGFR`, `EGFR_L858R`/`DEL19`/`INS20`/`OTHER`, `KRAS`
- `AGE_AT_SEQ`, `SEX`, `RACE`, `ETHNICITY`, `EVER_SMOKER`
- `STAGE_BIN`, `LUAD`, `ZIP`, `TMB`
- `YEAR_TEST`, `YEAR_DIAG`

## What `./run.sh` produces

Six parallel analyses, each writing to its own subdirectory under `output/`. All six share the same `config.yml` (the only file you edit). Sensitivity scenarios are derived at runtime by patching specific fields.

| # | Subdir | What's different from primary |
|---|---|---|
| 1 | `output/primary/`                       | (baseline — no temporal-trend adjustment, full cohort) |
| 2 | `output/sensitivity_year_diag_adj/`     | + `YEAR_DIAG` added to covariates |
| 3 | `output/sensitivity_houston_adj/`       | + `isHouston` added to covariates |
| 4 | `output/stratified_houston/`            | restricted to Houston metro (ZIP 770–775) |
| 5 | `output/stratified_nonhouston/`         | restricted to non-Houston |
| 6 | `output/consistent_n_yd_0_10/`          | restricted to patients with valid yd_0_10 window (consistent N across windows) |

Each subdir has the full pipeline output (one set per scenario). All six share the same config file.

Inside each output directory:

- `harmonized.rds` — patient-level harmonized table (**not** in the tarball)
- `cohort_zip_counts.csv` — ZIP × n (excluded from tarball)
- `01-table1_*.tsv/.rds` — Table 1 stratified by PM2.5 > 9 µg/m³
- `02-egfr_glm_*.tsv/.rds` — primary association (4 exposures × 5 covariate layers × 3 strata × 11 windows ≈ 660 rows)
- `03-subtype_*.tsv/.rds/.jpg` — *EGFR* subtype × stratum heatmap
- `04-egfr_erf_*.tsv/.rds/.jpg` — doubly-robust exposure-response curve
- `05-component_*.tsv/.rds/.jpg` — component marginal ORs + SuSiE PIPs
- `06-delta_*.tsv/.rds` — within-ZIP temporal vs geographic decomposition
- `manifest.tsv` — one row per analysis cell
- `run_<DATE>.log` — full stdout

The packaged tarball excludes `harmonized.rds`, `cohort_zip_counts.csv`,
and the cohort RDS itself. All saved model objects are aggregate-only
(coefficients, formula, deviance, AIC, dfs); patient-level slots are
stripped before write.

## Wall-clock estimate

~30–60 minutes on a 4-CPU node, depending on cohort size. SuSiE
fine-mapping (15-component × 3 strata × 11 windows = 33 fits) is the
slowest step. Re-running is idempotent — safe to interrupt and resume.

## Failure modes to watch in `run_<DATE>.log`

- **Strict-mode harmonize errors** — the pipeline refuses to run windowed
  analyses without component sidecars. If you see "no component panel
  directory found", check that `data/intermediate/` has all 15 RDS files.
- **`Subset variable 'X' not in data`** — your raw RDS is missing a
  required column (typically `ancestry` or a YEAR_DIAG variant). Check
  `VARIABLE_SPEC.md` and your `config.yml` mappings.
- **Sparse cell warnings** (e.g. "skip egfr_ins20 (n_cases=2)") — normal
  for small subtype × stratum cells.

If the run halts early, fix the issue and re-run; idempotent re-runs
overwrite the same date-stamped files.

