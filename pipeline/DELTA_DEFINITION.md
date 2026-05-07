# Delta Analysis — Canonical Definition (for pipeline integration)

**Added 2026-04-15.** This note defines the delta decomposition used to test
whether the primary PM2.5 × EGFR association is driven by geographic
confounding. Source implementation: `process-dfci-clinic/script/06_delta_analysis.R`.

## The definition

For a patient with year anchor `A` (YEAR_TEST or YEAR_DIAG per cohort) and
home ZIP `Z`:

```
pm_all_year      = PM25 column in process-exposure/output/zip_exposure_2000_2019.rds
                 = mean PM2.5 across 2000–2019 at ZIP Z
                 = ZIP-constant (identical for every patient at the same ZIP,
                   regardless of A)
                 = the exposure already used in the primary EGFR ~ PM25 model

pm_window_w      = year-anchored window mean at ZIP Z
                   e.g. pm_0_2 = mean of calendar years [A−2, A−1]
                        pm_2_5 = mean of [A−5, A−3]
                        pm_5_10 = mean of [A−10, A−6]

delta_window_w   = pm_window_w − pm_all_year
```

`delta` is the year-anchored deviation from the ZIP's long-term level. Two
patients at the same ZIP but different A share the same `pm_all_year` but
have different `delta_window_w` (because their window covers different
calendar years).

## The test

For each window, fit **two models** and compare:

```
Model A (primary):  EGFR ~ pm_all_year + covariates
                    → report OR_PM25

Model B (delta):    EGFR ~ pm_all_year + delta_window_w + covariates
                    → report OR_delta_window_w   (one model per window)
```

**Rationale.** `pm_all_year` carries the between-ZIP (geographic) variation.
Any association OR_PM25 > 1 could be geographic confounding. By including
`pm_all_year` and `delta_window_w` jointly in Model B, the delta coefficient
is the effect of year-anchored deviation *after* the ZIP's long-term mean
has been absorbed — a clean within-ZIP temporal effect. If OR_delta_window_w
≈ 1, the primary signal was geographic.

## One model per window

Never fit a joint specification with all three deltas in the same model.
Multicollinearity between adjacent windows inflates SEs and the
interpretation becomes muddled.

## Pipeline integration (implemented)

Implemented as `pipeline/06-delta.R` (per-cohort) and
`meta/05-delta-pool.R` (cross-cohort FE pooling).

Per-cohort step:

- Input: `manuscript/{cohort}/output/harmonized.rds` — already carries the
  ZIP-constant all-years `pm25` column and a `pm25__<window>` column for
  every non-`all_years` entry in `cohort.exposure_windows`.
- For one `window=<name>` × one smoking stratum, `06-delta.R`:
  - derives `pm_all_year = pm25` and `delta_window = pm25__<window> − pm25`;
  - restricts to rows where both are non-NA (strict window-censored sample);
  - fits Model A (`egfr ~ pm_all_year + covars`) and Model B
    (`egfr ~ pm_all_year + delta_window + covars`) on the identical rows;
  - loops outcomes `{egfr, egfr_l858r, egfr_del19, egfr_ins20, egfr_other}`
    and covariate sets `{baseline, baseline_tmb, baseline_tmb_ses}`.
- Output: `06-delta_{outcome}_{window}_{strata}_{date}.tsv` in standard long
  format with extra columns `model_kind ∈ {A_primary, B_delta}` and `term`.

`run.sh` invokes the step for every non-`all_years` window × three smoking
strata. `all_years` is a no-op (no delta defined).

Cross-cohort meta step (`meta/05-delta-pool.R`):

- scrapes `06-delta_*.tsv` from every cohort's output dir;
- applies the same canonical-anchor filter as `01-compile.R`
  (DFCI-Profile / DFCI-Clinic / UCSF → `yd_*`; MSKCC → `yt_*`);
- harmonizes `yd_*`/`yt_*` labels to `w_*` for pooling;
- FE-pools Model A and Model B independently per
  `{outcome × window × stratum × covar_set}`;
- writes `meta_delta.tsv` (wide: A and B side-by-side with attenuation) and
  `meta_delta_long.tsv` (one row per pooled estimate).

## Historically incorrect definitions observed

- `analysis/mskcc/v2/delta_analysis.R`: `baseline = mean(2000 → YEAR_TEST)`
  (not ZIP-constant; DEPRECATED).
- Any "`EGFR ~ delta_window + covariates`" model that omits `pm_all_year`
  from the RHS — this does not adjust for the geographic component and is
  not the decomposition we want.

## Reference

- `process-dfci-clinic/script/06_delta_analysis.R` — current reference.
- `analysis/ucsf/v3/STORY.md` §"Within–between decomposition" — verbal
  description of the same decomposition.
