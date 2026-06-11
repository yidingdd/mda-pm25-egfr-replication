# Delta decomposition — definition (pipeline step `06-delta.R`)

This note defines the delta decomposition used to test whether the primary
PM2.5 × *EGFR* association is driven by **geographic confounding** rather than
a within-location temporal exposure effect. It documents what
`pipeline/06-delta.R` computes; no action is required from collaborators
beyond running `run.sh`, which invokes the step automatically.

## The definition

For a patient with year anchor `A` (`YEAR_DIAG`) and home ZIP `Z`:

```
pm_all_year      = the `pm25` column in harmonized.rds
                 = mean PM2.5 across 2000–2019 at ZIP Z
                 = ZIP-constant (identical for every patient at the same ZIP,
                   regardless of A)
                 = the exposure already used in the primary EGFR ~ PM25 model

pm_window_w      = year-anchored window mean at ZIP Z
                   e.g. pm_0_2  = mean of calendar years [A−2, A−1]
                        pm_2_5  = mean of [A−5, A−3]
                        pm_5_10 = mean of [A−10, A−6]
                 = the `pm25__<window>` column in harmonized.rds

delta_window_w   = pm_window_w − pm_all_year
```

`delta` is the year-anchored deviation from the ZIP's long-term level. Two
patients at the same ZIP but different `A` share the same `pm_all_year` but
have different `delta_window_w`, because their windows cover different
calendar years.

## The test

For each window, fit **two models** on the **identical window-censored sample**
and compare:

```
Model A (primary):  EGFR ~ pm_all_year + covariates
                    → OR_pm_all_year

Model B (delta):    EGFR ~ pm_all_year + delta_window_w + covariates
                    → OR_delta_window_w   (one model per window)
```

**Rationale.** `pm_all_year` carries the between-ZIP (geographic) variation,
so an elevated `OR_pm_all_year` could reflect geographic confounding. By
including `pm_all_year` and `delta_window_w` jointly in Model B, the delta
coefficient is the effect of the year-anchored deviation *after* the ZIP's
long-term mean has been absorbed — a clean within-ZIP temporal effect. If
`OR_delta_window_w ≈ 1` while `OR_pm_all_year` stays elevated, the primary
signal is geographic; if the delta retains magnitude, a within-ZIP temporal
effect is present.

## One model per window

Never fit a joint specification with all windows' deltas in the same model.
Multicollinearity between adjacent windows inflates standard errors and muddies
interpretation. Each window gets its own Model A / Model B pair.

## What `06-delta.R` produces

For one `window=<name>` (non-`all_years`) × one smoking stratum, the step:

- derives `pm_all_year = pm25` and `delta_window = pm25__<window> − pm25`;
- restricts to rows where **both** are non-NA (the strict window-censored
  sample — Model A and Model B are fit on the same rows so they are directly
  comparable);
- loops outcomes `{egfr, egfr_l858r, egfr_del19, egfr_ins20, egfr_other}`
  and covariate sets `{baseline, baseline_tmb, baseline_tmb_ses}`;
- writes `06-delta_{outcome}_{window}_{strata}_{date}.tsv` in standard long
  format, with extra columns `model_kind ∈ {A_primary, B_delta}` and `term`.

`run.sh` invokes the step for every non-`all_years` window × three smoking
strata (all / ever / never). `window=all_years` is a no-op — no delta is
defined — and the script exits cleanly so the run loops uniformly.

## Common pitfall to avoid

A model of the form `EGFR ~ delta_window + covariates` that **omits**
`pm_all_year` from the right-hand side does **not** adjust for the geographic
component and is *not* the decomposition described here. `pm_all_year` must
remain in the model for the delta coefficient to be interpretable as a
within-ZIP effect.
