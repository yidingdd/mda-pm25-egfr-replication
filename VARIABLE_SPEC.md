# MDA NSCLC cohort — variable specification for PM2.5 × *EGFR* replication

This is the list of variables we need MDA to assemble into a single
patient-level table (one row per unique patient) that we will treat as the
**raw input** to our replication pipeline. Save the table as an `.rds` file
(R), `.parquet`, or `.tsv` with a header — the YAML config
(`mda_default.yml`) maps each raw column name to the standardized
vocabulary used by the pipeline. Any variable below that MDA cannot
deliver should be present as a column of all-`NA` rather than dropped, so
the schema validator can flag it explicitly.

The cohort definition mirrors what we have implemented for DFCI-CLINIC and
UCSF (the other two self-reported "white" cohorts in the manuscript):
**non-Hispanic / non-Latino white**, **NSCLC**, **with a 5-digit U.S.
residential ZIP code on file at the time of sequencing**, **with at least
one tumor-tissue or cfDNA panel sequencing result for which an *EGFR*
driver-mutation call (positive or negative) is available**.

## Required columns

| # | Standardized name (in YAML) | Suggested raw column | Type | Required? | Definition / coding |
|---|---|---|---|---|---|
| 1 | `PATIENT_ID` | `PATIENT_ID` | character | **yes** | De-identified patient key, unique per row. |
| 2 | `egfr` | `EGFR` | 0/1 integer | **yes** | 1 if any panel ever reports a sensitizing *EGFR* driver mutation (L858R, exon 19 del, exon 20 ins, or any other clinically reported driver SNV/indel). 0 if all panels are *EGFR*-wild-type (i.e., NSCLC sequenced and *EGFR* was assayed). |
| 3 | `egfr_l858r` | `EGFR_L858R` | 0/1 integer | **yes** | 1 if any panel reports L858R; 0 otherwise (multi-label flag — patients with del19 + L858R get 1 in both columns). |
| 4 | `egfr_del19` | `EGFR_DEL19` | 0/1 integer | **yes** | 1 if any panel reports an in-frame exon-19 deletion (`p.E746_A750del` etc.). |
| 5 | `egfr_ins20` | `EGFR_INS20` | 0/1 integer | **yes** | 1 if any panel reports an exon-20 insertion. |
| 6 | `egfr_other` | `EGFR_OTHER` | 0/1 integer | **yes** | 1 if patient is *EGFR*+ but the variant is not L858R/del19/ins20 (e.g., G719X, S768I, L861Q, atypical compound). 0 otherwise. **Subtype columns must sum to ≥ `egfr` for every patient.** |
| 7 | `kras` | `KRAS` | 0/1 integer | **yes** | 1 if any *KRAS* driver mutation is reported. Used as an additional adjustment in the secondary covariate set (the `baseline_tmb_ses_kras` layer in the primary GLM grid). |
| 8 | `AGE_AT_SEQ` | `AGE_AT_SEQ` | numeric | **yes** | Age (years) at the **earliest** sequenced specimen used in this cohort; values ≤ 0 → `NA`. |
| 9 | `SEX` | `SEX` | character | **yes** | "Female"/"Male"/"F"/"M". The YAML maps to `FEMALE`/`MALE`. Unknown → `NA`. |
| 10 | `RACE` | `RACE` | character | **yes** | Self-reported race **as recorded** (we filter to non-Hispanic/Latino white outside the file — see "cohort filter" below). Keep the original strings; do not collapse. |
| 11 | `ETHNICITY` | `ETHNICITY` | character | **yes** | Self-reported Hispanic/Latino status (used only for the cohort filter; not a model covariate). Keep raw values. |
| 12 | `EVER_SMOKER` | `EVER_SMOKER` | logical | **yes** | `TRUE` if ever-smoker (current/former/passive-smoker counted as ever); `FALSE` if never-smoker; `NA` if unknown / never assessed. Pack-years can be supplied separately if available. |
| 13 | `PACK_YEARS` | `PACK_YEARS` | numeric | optional | Cumulative pack-years; set to 0 for never-smokers with missing values. Leave blank if not curated. |
| 14 | `STAGE_BIN` | `STAGE_BIN` | 0/1 integer | **yes** | 1 = advanced (stage IV / metastatic / extensive); 0 = stage I–III; `NA` = unknown. Use the highest stage on record (any TNM substage IV → 1). |
| 15 | `LUAD` | `LUAD` | 0/1 integer | **yes** | 1 = lung adenocarcinoma (any sample); 0 = other NSCLC histology (squamous, adenosquamous, large-cell, NSCLC-NOS); `NA` = unknown. |
| 16 | `ZIP` | `ZIP` | character | **yes** | 5-digit residential ZIP on file at the time of sequencing (current/home ZIP). Truncate ZIP+4 to first 5 digits. We do not need address history. |
| 17 | `TMB` | `TMB` | numeric | optional | Tumor mutational burden (mutations / Mb). Use the value from the earliest sequenced specimen (`tmb_first` convention). If MDA assays produce non-comparable TMB scales, ship the raw score and let us know which assay was used; we can residualize on `panel_version` if needed. |
| 18 | `YEAR_TEST` | `YEAR_TEST` | integer | **yes** | Calendar year of the earliest sequencing specimen used (4-digit). Required for the temporal-window analysis. |
| 19 | `YEAR_DIAG` | `YEAR_DIAG` | integer | **yes** | Calendar year of the earliest NSCLC diagnosis (4-digit). If MDA has only a `DATE_OF_DIAGNOSIS` field, please parse to a 4-digit year. Required because four of the nine exposure windows (`yd_0_2`, `yd_2_5`, `yd_5_10`, `yd_0_10`) are anchored on `YEAR_DIAG` and the manuscript's headline 2–5 yr pre-diagnosis result depends on them. |

## Optional columns (improve the analysis but are not required)

| Standardized name | Why we want it | Notes |
|---|---|---|
| `ANCESTRY` (e.g., EUR/EAS/SAS/AFR/AMR) | Lets us run the European-ancestry sub-cohort that mirrors DFCI-PROFILE / MSKCC. | Genetic-ancestry call from imputed germline genotypes. |
| `PC1`–`PC5` | Adjust the primary model for residual population structure. | Ancestry PCs from imputed germline data. |
| `panel_version` | Captures sequencing-assay batch effects. | Add to `cohort.technical_variables` in YAML. |

## Cohort filter to apply *before* shipping the file

Apply these in order; record n at each step in a small log so we can
populate Table 1.

1. **NSCLC**: keep ICD-O / pathology codes consistent with non-small-cell
   lung cancer (adeno, squamous, adenosquamous, large-cell,
   NSCLC-NOS). Drop SCLC, carcinoid, mesothelioma.
2. **Sequenced**: at least one panel sequencing result with an *EGFR*
   driver-mutation call (positive or negative).
3. **One row per patient**: for patients with multiple sequenced
   specimens, take the **earliest** (`min(YEAR_TEST)`); collapse mutation
   flags as **ever-positive across all specimens** (matches MSKCC and
   UCSF).
4. **Self-reported race / ethnicity = non-Hispanic / non-Latino white**:
   `RACE == "White"` AND `ETHNICITY` is *not* "Hispanic or Latino"
   (consistent with DFCI-CLINIC and UCSF). Patients with multi-race
   coding, "Other", or "Unknown" → drop.
5. **5-digit U.S. residential ZIP on file**: drop patients with missing,
   non-numeric, or P.O. Box ZIPs.
6. **Complete-case key covariates**: at minimum `egfr`, `AGE_AT_SEQ`,
   `SEX`, `EVER_SMOKER`, `STAGE_BIN`, `LUAD`, `ZIP`, `YEAR_TEST` should
   be non-missing. The pipeline will further drop on a per-model basis.

## File-level deliverable

Please ship the curated patient-level table as one of:

* `cohort_mda.rds` (R data file, preferred — `saveRDS()`)
* `cohort_mda.parquet` (Apache Arrow, second preference)
* `cohort_mda.tsv` (tab-separated with header, third preference — please
  also ship a small R / Python script you used to load and type-coerce
  the columns).

Alongside the data, please include a short `cohort_log.txt` that
documents:

* the n at each step of the cohort-filter cascade above,
* any local cohort-specific deviations from the spec (e.g., "TMB only
  available for patients sequenced after 2017", "we treated
  `RACE == 'European'` as `White`").

Source table names and sequencing-assay coverage are captured
automatically by the pipeline (the YAML's `paths.raw_data` field and
the `panel_version` column in your RDS, if applicable).

We will not need any patient-level identifiers, addresses, or
unprocessed clinical free-text. ZIP code is the finest-grained geography
we use; everything else is at patient level.
