# MDA replication package — PM2.5 × *EGFR* in NSCLC

This is a self-contained package for replicating the primary
PM2.5 → *EGFR*-mutation association on the MD Anderson NSCLC cohort.

## Quick start

### Step 1 — Clone the repo (~104 MB, one-time)

```bash
git clone https://github.com/yidingdd/mda-pm25-egfr-replication.git mda_package
cd mda_package
```

### Step 2 — Set up the R environment (~10 min on first install)

Requires Anaconda or [Miniforge3](https://github.com/conda-forge/miniforge).

```bash
conda env create -f environment.yml
conda activate mda-pm25
```

### Step 3 — Curate your patient-level cohort RDS

Build a single patient-level `.rds` file (one row per patient) and
place it at `data/cohort_mda.rds`. The full column spec is in
**`VARIABLE_SPEC.md`**.

### Step 4 — Edit `config.yml` to match your data

Open `config.yml` and update:

- `cohort.paths.raw_data` — leave as `data/cohort_mda.rds` if you
  followed Step 3; otherwise point at your file.
- `cohort.variables` — map each standardized name to your raw column
  name. Defaults assume the column names in `VARIABLE_SPEC.md`
  (`AGE_AT_DIAG`, `EVER_SMOKER`, `STAGE_BIN`, `LUAD`, etc.). Edit any
  whose names differ in your RDS. For example, if your age column is
  named `age_at_first_dx` instead of `AGE_AT_DIAG`:

  ```yaml
  variables:
    age:
      column: "age_at_first_dx"
      type: numeric
  ```

- `cohort.covariate_availability` — flip flags TRUE/FALSE depending
  on which optional fields you can supply (`ancestry`, `pc1`-`pc5`).

You can sanity-check the config by running just the harmonization
step:

```bash
Rscript pipeline/00-harmonize.R config.yml
```

If the message ends with "Harmonized data saved" and a sensible
patient count, the column mappings are correct.

### Step 5 — Run the pipeline

```bash
./run.sh
```

Wall-clock ~45–90 min on a 4-CPU node, depending on cohort size. The
script prints progress and runs 9 analysis scenarios (primary +
8 sensitivities — see "What `./run.sh` produces" below).

### Step 6 — Send results back

`./run.sh` produces `mda_outputs_<YYYYMMDD>.tar.gz`. Send it to the
authors. The tarball auto-excludes `harmonized.rds` and the raw cohort
RDS; all saved model objects are aggregate-only (no patient-level
slots).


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
## What `./run.sh` produces

Nine analyses, each writing to its own subdirectory under `output/`. All nine share the same `config.yml` (the only file you edit). Sensitivity scenarios are derived at runtime by patching specific fields.

| # | Subdir | What's different from primary |
|---|---|---|
| 1 | `output/primary/`                       | (baseline — no temporal-trend adjustment, full cohort) |
| 2 | `output/sensitivity_year_diag_adj/`     | + `YEAR_DIAG` added to covariates |
| 3 | `output/sensitivity_houston_adj/`       | + `isHouston` added to covariates |
| 4 | `output/stratified_houston/`            | restricted to Houston metro (ZIP 770–775) |
| 5 | `output/stratified_nonhouston/`         | restricted to non-Houston |
| 6 | `output/consistent_n_yd_0_10/`          | restricted to patients with valid yd_0_10 window (consistent N across windows) |
| 7 | `output/stratified_texas/`              | restricted to Texas (ZIP 750–799) |
| 8 | `output/stratified_nontexas/`           | restricted to non-Texas |
| 9 | `output/stratified_no_flagship/`        | EXCLUDING patients within 10 miles of the MD Anderson flagship (TMC, ZIP 77030) — the immediate-catchment / relocate-for-treatment patients |



Files per scenario directory (TSV + RDS + JPG):

- `01-table1_*` — Table 1
- `02-egfr_glm_*` — primary association GLM grid
- `03-subtype_*` — *EGFR* subtype × stratum heatmap. Subtype rows: `egfr`,
  `egfr_canonical` (L858R∨del19∨ins20), `egfr_atypical`,
  `egfr_canonical_atypical`, the individual `egfr_l858r/del19/ins20`, and
  `egfr_other_excl_atypical` (all derived in-script from the raw subtype flags)
- `04-egfr_erf_*` — doubly-robust exposure-response curve
- `05-component_*` — 15-component marginal ORs + SuSiE PIPs
- `06-delta_*` — within-ZIP temporal vs geographic decomposition
- `cohort_zip_counts.csv` — per-ZIP counts: `n` (total), `n_egfr` (EGFR+),
  `n_never` (never-smoker), `n_egfr_never` (used for the manuscript Figure 1 map
  and the geographic referral/prevalence figures)
- `manifest.tsv` — one row per analysis cell
- `harmonized.rds` — patient-level (excluded from tarball)


## Failure modes to watch in `output/run_<N>_<scenario>_<DATE>.log`

One log per scenario (e.g. `run_1_primary_20260507.log`,
`run_3_houston_adj_20260507.log`). `run.sh` also prints a per-scenario
exit-code summary at the end.

- **Strict-mode harmonize errors** — the pipeline refuses to run windowed
  analyses without component sidecars. If you see "no component panel
  directory found", check that `data/intermediate/` has all 15 RDS files.
- **`Subset variable 'X' not in data`** — your raw RDS is missing a
  required column (typically `ancestry` or a YEAR_DIAG variant). Check
  `VARIABLE_SPEC.md` and your `config.yml` mappings.
- **Sparse cell warnings** (e.g. "skip egfr_ins20 (n_cases=2)") — normal
  for small subtype × stratum cells.

