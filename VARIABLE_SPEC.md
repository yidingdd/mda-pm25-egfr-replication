# MDA NSCLC cohort — variable specification

One row per patient. Save as `data/cohort_mda.rds` (matches the
`cohort.paths.raw_data` default in `config.yml`). Column-name mismatches
can be fixed in YAML; underlying data must be present.

## Required columns

| # | Name | Type | Definition |
|---|---|---|---|
| 1 | `PATIENT_ID` | character | De-identified patient key, unique. |
| 2 | `EGFR` | 0/1 | 1 if any panel reports an *EGFR* driver mutation; 0 if all panels are EGFR-wild-type. |
| 3 | `EGFR_L858R` | 0/1 | 1 if any panel reports L858R. Multi-label. |
| 4 | `EGFR_DEL19` | 0/1 | 1 if any panel reports an in-frame exon-19 deletion. |
| 5 | `EGFR_INS20` | 0/1 | 1 if any panel reports an exon-20 insertion. |
| 6 | `EGFR_OTHER` | 0/1 | 1 if EGFR+ but not L858R/del19/ins20. |
| 7 | `KRAS` | 0/1 | 1 if any *KRAS* driver mutation reported. |
| 8 | `AGE_AT_DIAG` | numeric | Age (years) at first NSCLC diagnosis. |
| 9 | `SEX` | character | "Female" / "Male" (the YAML maps F/M variants). Unknown → `NA`. |
| 10 | `RACE` | character | Self-reported, original strings|
| 11 | `ETHNICITY` | character | Self-reported Hispanic/Latino status |
| 12 | `EVER_SMOKER` | logical | `TRUE` if ever-smoker; `FALSE` if never-smoker; `NA` if unknown. |
| 13 | `STAGE_BIN` | 0/1 | 1 = advanced (stage IV+); 0 = stage I–III; `NA` = unknown. |
| 14 | `LUAD` | 0/1 | 1 = adenocarcinoma; 0 = other NSCLC histology; `NA` = unknown. |
| 15 | `ZIP` | character | 5-digit residential ZIP at sequencing (truncate ZIP+4). |
| 16 | `TMB` | numeric | Tumor mutational burden (mutations/Mb), earliest specimen. |
| 17 | `YEAR_DIAG` | integer | 4-digit year of first NSCLC diagnosis. Anchors `yd_*` exposure windows. |

## Optional columns

| Name | Why | Notes |
|---|---|---|
| `YEAR_TEST` | Enables `yt_*` parallel sensitivity windows. | Uncomment `yt_*` in `config.yml` if supplied. |
| `PACK_YEARS` | Continuous smoking refinement. | 0 for never-smokers if missing. |
| `ANCESTRY` (`EUR`/`EAS`/…) | European-ancestry sub-cohort, parallel to DFCI-PROFILE/MSKCC. | Genetic, not self-reported. |
| `PC1`–`PC5` | Population-structure adjustment. | Germline ancestry PCs. Flip `covariate_availability.pc: true`. |
| `panel_version` | Sequencing-assay batch effects. | Add to `cohort.technical_variables`. |
| any other batch/technical column | Site-specific confounders (collection year, sample type, sequencing center, …) | List the column name(s) under `cohort.technical_variables` in `config.yml` — they will be added to the baseline covariate set. |
