# Table 14.2.1 Responder rate at weeks 36 and 52 (main analysis)
# Table 14.2.2 Responder rate at every visit
# Table 14.2.3 Sensitivity analyses
#
# MODEL. Each subject is assessed five times, so their answers are related.
# A generalized estimating equation (GEE) handles that. This is what SAS fits with
# PROC GENMOD and a REPEATED statement. The matching SAS code would be:
#
#   proc genmod data=adrs descending;
#     class usubjid trt01p(ref='Placebo') avisitn(ref='4') priorbio(ref='N') / param=glm;
#     model aval = trt01p avisitn trt01p*avisitn priorbio bdas28 / dist=binomial link=logit type3;
#     repeated subject=usubjid / within=avisitn type=un corrw;
#     lsmeans trt01p*avisitn / ilink cl;
#     slice trt01p*avisitn / sliceby=avisitn diff exp cl;
#   run;
#
# MISSING DATA. In the main analysis a missing visit counts as "not a responder"
# (non-responder imputation, NRI). A sensitivity analysis uses observed visits only.
source("00_setup.R"); prog <- "03_responder_gee.R"
adsl <- read_data("adsl")
adrs <- read_data("adrs") |> inner_join(select(adsl, USUBJID, TRT01P, PRIORBIO, BDAS28), by = "USUBJID") |>
  mutate(VISIT = factor(AVISITN, visits), PRIORBIO = factor(PRIORBIO, c("N", "Y")), NRI = ifelse(is.na(AVAL), 0, AVAL),
         ID = as.integer(factor(USUBJID)), WAVE = as.integer(VISIT)) |> arrange(ID, WAVE)   # geeglm needs sorted data
stopifnot(nrow(adrs) == nrow(adsl) * length(visits), !anyDuplicated(adrs[c("ID", "WAVE")]))

fit_gee <- function(d, y, corstr = "unstructured") {
  d$Y <- d[[y]]; d <- d[!is.na(d$Y), ]
  f <- Y ~ TRT01P * VISIT + PRIORBIO + BDAS28
  if (corstr != "unstructured") return(geeglm(f, data = d, id = ID, family = binomial("logit"), corstr = corstr))
  # Unstructured correlation, built from the visit numbers so that gaps are handled
  # correctly. Don't use waves = with corstr = "unstructured" here: geepack 1.3.13
  # crashed R when some subjects had missing visits. 99_qc.R checks this result.
  z <- genZcor(clusz = as.vector(table(d$ID)), waves = d$WAVE, corstrv = 4)
  geeglm(f, data = d, id = ID, family = binomial("logit"), corstr = "userdefined", zcor = z)
}

# Results at each visit: adjusted rates, odds ratio, and adjusted difference in rates
results <- function(fit) {
  em <- emmeans(fit, ~ TRT01P | VISIT, df = Inf)          # z tests, as in PROC GENMOD
  ls <- as.data.frame(summary(em, type = "response", infer = TRUE))
  or <- as.data.frame(summary(contrast(em, "revpairwise"), type = "response", infer = TRUE))
  # Difference in rates: predict everyone on each arm, average, subtract.
  # The delta method turns the model's robust covariance into a standard error.
  base <- distinct(fit$data[c("ID", "PRIORBIO", "BDAS28")]); tt <- delete.response(terms(fit)); V <- vcov(fit)
  rd <- do.call(rbind, lapply(visits, function(v) {
    side <- lapply(arms, function(a) { nd <- transform(base, TRT01P = factor(a, arms), VISIT = factor(v, visits))
      X <- model.matrix(tt, nd); p <- plogis(drop(X %*% coef(fit))); list(p = mean(p), g = colMeans(p * (1 - p) * X)) })
    g <- side[[2]]$g - side[[1]]$g; e <- side[[2]]$p - side[[1]]$p; s <- sqrt(drop(g %*% V %*% g))
    data.frame(VISIT = v, rd = e, rd_lo = e - 1.96 * s, rd_hi = e + 1.96 * s) }))
  wide <- function(a) ls[ls$TRT01P == a, c("prob", "asymp.LCL", "asymp.UCL")]
  data.frame(rd, setNames(wide("Placebo"), c("pbo", "pbo_lo", "pbo_hi")), setNames(wide("Drug A"), c("drug", "drug_lo", "drug_hi")),
             or = or$odds.ratio, or_lo = or$asymp.LCL, or_hi = or$asymp.UCL, p = or$p.value, row.names = NULL)
}
main <- fit_gee(adrs, "NRI"); r <- results(main)
write.csv(r, "results/gee_main.csv", row.names = FALSE)
write.csv(data.frame(term = names(coef(main)), summary(main)$coefficients), "results/gee_coefficients.csv", row.names = FALSE)

obs <- adrs |> group_by(AVISITN, TRT01P) |> summarise(N = n(), x = sum(NRI), seen = sum(!is.na(AVAL)), xo = sum(AVAL, na.rm = TRUE)) |> ungroup()
w <- wilson(obs$x, obs$N); obs$lo <- w[, "lo"]; obs$hi <- w[, "hi"]
write.csv(obs, "results/responder_by_visit.csv", row.names = FALSE)
N <- tapply(obs$N, obs$TRT01P, max)
head <- sprintf(" | Placebo\n(N=%d) | Drug A\n(N=%d)", N[1], N[2]); pct_ci <- function(p, lo, hi) sprintf("%s %s", fmt(100 * p), fmt_ci(100 * lo, 100 * hi))

block <- function(v, full = TRUE) {
  o <- obs[obs$AVISITN == v, ]; g <- r[r$VISIT == v, ]; dif <- newcombe(o$x[2], o$N[2], o$x[1], o$N[1])
  rows <- rbind(c(paste("Week", v), "", ""), c("    Responders, n (%)", n_pct(o$x, o$N)),
    c("    95% CI for %", fmt_ci(100 * o$lo, 100 * o$hi)), c("    Missing, counted as non-responder, n (%)", n_pct(o$N - o$seen, o$N)),
    c("    Unadjusted difference, % (95% CI)", "", pct_ci(dif$diff, dif$lo, dif$hi)),
    c("    GEE adjusted rate, % (95% CI)", pct_ci(g$pbo, g$pbo_lo, g$pbo_hi), pct_ci(g$drug, g$drug_lo, g$drug_hi)),
    c("    GEE adjusted difference, % (95% CI)", "", pct_ci(g$rd, g$rd_lo, g$rd_hi)),
    c("    Odds ratio vs placebo (95% CI)", "", sprintf("%s %s", fmt(g$or, 2), fmt_ci(g$or_lo, g$or_hi, 2))), c("    p-value", "", fmt_p(g$p)))
  as.data.frame(if (full) rows else rows[c(1, 2, 4, 6, 7, 8, 9), ])
}
gee_note <- paste("GEE: logistic model for repeated measures with treatment, visit, treatment by visit, previous biologic use and baseline DAS28;",
                  "unstructured working correlation; robust standard errors.")
save_rtf(bind_rows(block(36), block(52)), "t_14_2_1", "ACR20 Responder Rate at Weeks 36 and 52: Repeated-Measures Logistic Model", "All Randomized Subjects, Non-Responder Imputation",
  head, c(4.4, 2.6, 2.6), c(gee_note, "95% CI for %: Wilson. Unadjusted difference: Newcombe. Adjusted rates hold the biologic groups equal and DAS28 at its mean.",
  "Adjusted difference is averaged over all randomized subjects, so it can differ slightly from the gap between the adjusted rates.",
  "Week 36 is tested first. Week 52 is tested only if week 36 is significant at the two-sided 5% level."), prog)
save_rtf(bind_rows(lapply(visits, block, full = FALSE)), "t_14_2_2", "ACR20 Responder Rate by Visit", "All Randomized Subjects, Non-Responder Imputation",
  head, c(4.4, 2.6, 2.6), c(gee_note, "P-values at weeks 4, 12 and 24 are descriptive and not adjusted for multiple testing."), prog, rows = 35)

# Sensitivity: does the answer depend on missing data or on the correlation structure?
sens <- list("Main: non-responder imputation, unstructured" = main, "Non-responder imputation, exchangeable" = fit_gee(adrs, "NRI", "exchangeable"),
  "Non-responder imputation, independence" = fit_gee(adrs, "NRI", "independence"), "Observed visits only, unstructured" = fit_gee(adrs, "AVAL"))
s <- bind_rows(lapply(names(sens), function(k) cbind(analysis = k, results(sens[[k]])))) |> filter(VISIT %in% c(36, 52))
write.csv(s, "results/gee_sensitivity.csv", row.names = FALSE)
save_rtf(transmute(s, paste("Week", VISIT), analysis, pct_ci(rd, rd_lo, rd_hi), sprintf("%s %s", fmt(or, 2), fmt_ci(or_lo, or_hi, 2)), fmt_p(p)) |> arrange(pick(1)),
  "t_14_2_3", "ACR20 Responder Rate at Weeks 36 and 52: Sensitivity Analyses", "All Randomized Subjects",
  "Visit | Analysis | Adjusted difference, %\n(95% CI) | Odds ratio\n(95% CI) | p-value", c(1, 4.2, 2.4, 2.4, 1.1),
  c("Differences and odds ratios compare Drug A with placebo.", "The observed-visits analysis assumes missing visits are unrelated to response, which is a strong assumption."), prog)
cat("  Working correlation (alpha):", fmt(main$geese$alpha, 2), "\n"); print(r[r$VISIT %in% c(36, 52), ], digits = 3)
