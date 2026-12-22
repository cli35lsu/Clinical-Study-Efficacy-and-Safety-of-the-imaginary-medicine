[README.md](https://github.com/user-attachments/files/36726307/README.md)
# Clinical-Study-Efficacy-and-Safety-of-the-imaginary-medicine
The main purpose of this repository is to develop R code for investigating the Efficacy and Safety of new medicine on Simulated clinical data
# Clinical study tables, listings and figures in R

A short, complete series of R programs for a 52-week, two-arm trial in rheumatoid arthritis: efficacy, adverse events and laboratory tests. The main model is a repeated-measures logistic model for responder rate at weeks 36 and 52, the R counterpart to SAS `PROC GENMOD` with a `REPEATED` statement.

**All data is simulated.** There is no real patient, drug or sponsor.

![Responder rate over 52 weeks](tlf/f_14_2_1.png)

## Run it

```r
install.packages(c("dplyr", "tidyr", "ggplot2", "patchwork", "geepack", "emmeans", "r2rtf"))
```

Then, from this folder:

```
Rscript run_all.R
```

Tables and listings are saved as RTF and figures as PNG in `tlf/`. The numbers behind them are saved as CSV in `results/`.

## Programs

| Program | Makes |
|---|---|
| `00_setup.R` | Shared formats, confidence intervals and the RTF writer. The others load it. |
| `01_make_data.R` | Simulated ADSL, ADRS, ADAE and ADLB |
| `02_demographics.R` | Table 14.1.1 Disposition; Table 14.1.2 Demographics |
| `03_responder_gee.R` | **Table 14.2.1 Responder rate at weeks 36 and 52**; Table 14.2.2 All visits; Table 14.2.3 Sensitivity analyses |
| `04_responder_figures.R` | Figure 14.2.1 Response over time; Figure 14.2.2 Subgroups at week 52 |
| `05_adverse_events.R` | Table 14.3.1.1 Overview; Table 14.3.1.2 By organ class and term; Listing 16.2.7.1 Serious events and discontinuations; Figure 14.3.1 Common events |
| `06_laboratory.R` | Table 14.3.4.1 Change from baseline; Table 14.3.4.2 Shift; Table 14.3.4.3 Liver tests; Listing 16.2.8.1 Notable results; Figure 14.3.4.1 Mean change; Figure 14.3.4.2 Liver safety |
| `99_qc.R` | Recalculates key results separately and stops if anything differs |

## The responder model

Each subject is assessed at weeks 4, 12, 24, 36 and 52, so one person's answers are related. A generalized estimating equation (GEE) allows for that.

```r
z <- genZcor(clusz = as.vector(table(d$ID)), waves = d$WAVE, corstrv = 4)   # unstructured
geeglm(Y ~ TRT01P * VISIT + PRIORBIO + BDAS28, data = d, id = ID,
       family = binomial("logit"), corstr = "userdefined", zcor = z)
```

| SAS `PROC GENMOD` | Here |
|---|---|
| `dist=binomial link=logit` | `family = binomial("logit")` |
| `repeated subject=usubjid` | `id = ID` |
| `within=avisitn type=un` | `zcor` built by `genZcor(..., corstrv = 4)` |
| Empirical (robust) standard errors | geepack's default |
| `lsmeans ... / ilink cl` | `emmeans(..., type = "response")` |
| Odds ratio at each visit | `contrast(emmeans(...), "revpairwise")` |

The full matching SAS code is in the header of `03_responder_gee.R`. **It has not been run in SAS.** Expect close results, not identical last digits, because the two programs can estimate the working correlation slightly differently.

**Missing visits.** The main analysis counts a missing visit as a non-response. A sensitivity analysis uses observed visits only. A real study would follow its analysis plan, which may call for multiple imputation.

**A geepack problem to know about.** With geepack 1.3.13, `corstr = "unstructured"` plus `waves =` crashed R when subjects had missing visits. The code above avoids it. `99_qc.R` fits the same model with a GEE written from scratch, and the odds ratios agree to three decimals.

## What the QC program checks

- the GEE odds ratios and intervals at weeks 36 and 52, with and without missing visits
- responder counts, every adverse event row, and the serious event listing
- mean change at week 52 for all six lab tests, and high ALT counts
- that subjects who stopped for an adverse event have that event recorded

It doesn't recheck the demographics, shift or subgroup results.

## Before using this on a real study

This is a sample, not validated software. Definitions such as the treatment-emergent window, lab limits, analysis sets and the order of testing are examples. Replace them with those in your study's analysis plan.
