# Table 14.3.4.1 Results and change from baseline. Table 14.3.4.2 Shift from baseline to worst value.
# Table 14.3.4.3 Liver test elevations. Listing 16.2.8.1 Notable abnormal results.
# Figure 14.3.4.1 Mean change over time. Figure 14.3.4.2 Liver safety (eDISH) plot.
source("00_setup.R"); prog <- "06_laboratory.R"
adsl <- read_data("adsl") |> filter(SAFFL == "Y"); N <- table(adsl$TRT01A)
base <- read_data("adlb") |> filter(AVISITN == 0) |> select(USUBJID, PARAMCD, BASE = AVAL)
lb <- read_data("adlb") |> left_join(base, by = c("USUBJID", "PARAMCD")) |>
  mutate(CHG = ifelse(AVISITN > 0, AVAL - BASE, NA), across(c(AVAL, BASE), ~ case_when(is.na(.x) ~ NA, .x < A1LO ~ "Low", .x > A1HI ~ "High", TRUE ~ "Normal"), .names = "{.col}_R"))
post <- filter(lb, AVISITN > 0); dp <- c(ALT = 0, AST = 0, BILI = 1, CREAT = 0, HGB = 0, NEUT = 2)
stopifnot(!anyDuplicated(lb[c("USUBJID", "PARAMCD", "AVISITN")]))

# ---- Results and change from baseline by visit ---------------------------------
stat <- function(x, d) if (sum(!is.na(x)) > 1) sprintf("%s (%s)", fmt(mean(x, na.rm = TRUE), d), fmt(sd(x, na.rm = TRUE), d)) else ""
chg <- bind_rows(lapply(split(lb, lb$PARAM), function(x) { d <- dp[[x$PARAMCD[1]]] + 1
  bind_rows(data.frame(v = x$PARAM[1]), lapply(c(0, visits), function(k) { y <- split(filter(x, AVISITN == k), ~ TRT01A)
    data.frame(v = if (k == 0) "    Baseline" else paste("    Week", k), t(unlist(lapply(y, function(z) c(nrow(z), stat(z$AVAL, d), if (k > 0) stat(z$CHG, d) else ""))))) })) }))
save_rtf(chg, "t_14_3_4_1", "Laboratory Results and Change from Baseline by Visit", "Safety Set",
  c(sprintf(" | Placebo (N=%d) | Drug A (N=%d)", N[1], N[2]), "Test and visit | n | Result | Change | n | Result | Change"), c(3.2, .6, 1.5, 1.5, .6, 1.5, 1.5),
  "Result and Change are mean (SD). Change uses subjects with a baseline and a result at that visit.", prog, head_width = c(3.2, 3.6, 3.6), rows = 28)

# ---- Shift: baseline category against the worst value after baseline -------------
# "Worst" means highest for ALT, AST, bilirubin and creatinine, and lowest for hemoglobin and neutrophils.
low_bad <- c("HGB", "NEUT"); lev <- c("Low", "Normal", "High")
worst <- post |> group_by(TRT01A, USUBJID, PARAMCD, PARAM, BASE_R) |> slice_min(ifelse(PARAMCD %in% low_bad, AVAL, -AVAL), n = 1, with_ties = FALSE) |> ungroup()
shift <- bind_rows(lapply(split(worst, worst$PARAM), function(x) bind_rows(data.frame(v = paste0(x$PARAM[1], if (x$PARAMCD[1] %in% low_bad) ", lowest value" else ", highest value")),
  lapply(lev, function(b) data.frame(v = paste("    Baseline", tolower(b)), t(unlist(lapply(arms, function(a) { y <- filter(x, TRT01A == a)
    n_pct(as.vector(table(factor(y$AVAL_R[y$BASE_R == b], lev))), nrow(y)) }))))))))
save_rtf(shift, "t_14_3_4_2", "Shift in Laboratory Results from Baseline to Worst Value After Baseline", "Safety Set, Subjects with a Baseline and at Least One Later Result",
  c(sprintf(" | Placebo (N=%d) | Drug A (N=%d)", N[1], N[2]), "Test and baseline category | Low | Normal | High | Low | Normal | High"), c(3.6, 1, 1.2, 1, 1, 1.2, 1),
  c("Columns show the category of the worst value. Values are n (%) of subjects with both a baseline and a later result for that test.", "Low and High are relative to the laboratory reference range."), prog, head_width = c(3.6, 3.2, 3.2), rows = 32)

# ---- Liver tests -----------------------------------------------------------------
peak <- post |> filter(PARAMCD %in% c("ALT", "AST", "BILI")) |> mutate(x = AVAL / A1HI) |> group_by(USUBJID, TRT01A, PARAMCD) |> summarise(x = max(x)) |> ungroup() |> pivot_wider(names_from = PARAMCD, values_from = x)
# Both limits must be passed within 30 days of each other
near <- post |> filter(PARAMCD %in% c("ALT", "AST"), AVAL > 3 * A1HI) |> select(USUBJID, d1 = ADT) |>
  inner_join(post |> filter(PARAMCD == "BILI", AVAL > 2 * A1HI) |> select(USUBJID, d2 = ADT), by = "USUBJID", relationship = "many-to-many") |> filter(abs(d1 - d2) <= 30) |> distinct(USUBJID)
peak$both <- peak$USUBJID %in% near$USUBJID; M <- table(peak$TRT01A); write.csv(peak, "results/liver_peaks.csv", row.names = FALSE)
lrow <- function(label, test) data.frame(label, t(n_pct(as.vector(tapply(test, peak$TRT01A, sum)), as.vector(M))))
save_rtf(bind_rows(lapply(c(3, 5, 10), function(k) lrow(sprintf("ALT above %dx ULN", k), peak$ALT > k)), lapply(c(3, 5, 10), function(k) lrow(sprintf("AST above %dx ULN", k), peak$AST > k)),
  lrow("Total bilirubin above 2x ULN", peak$BILI > 2), lrow("ALT or AST above 3x ULN with bilirubin above 2x ULN", peak$both)), "t_14_3_4_3", "Liver Test Elevations at Any Time After Baseline", "Safety Set, Subjects with a Result After Baseline",
  sprintf(" | Placebo\n(N=%d) | Drug A\n(N=%d)", M[1], M[2]), c(5, 2, 2), c("ULN = upper limit of normal. Values are n (%). The rows overlap: a subject above 5x is also above 3x.",
  "Last row: both within 30 days. These are laboratory criteria for a possible Hy's Law case. Confirming one needs medical review, including alkaline phosphatase and other causes."), prog)

# ---- Listing of notable results ---------------------------------------------------
flag <- post |> mutate(why = case_when(PARAMCD %in% c("ALT", "AST") & AVAL > 3 * A1HI ~ "Above 3x ULN", PARAMCD == "BILI" & AVAL > 2 * A1HI ~ "Above 2x ULN",
  PARAMCD == "CREAT" & AVAL > 1.5 * A1HI ~ "Above 1.5x ULN", PARAMCD == "HGB" & AVAL < 100 ~ "Below 100 g/L", PARAMCD == "NEUT" & AVAL < 1.5 ~ "Below 1.5 x 10^9/L")) |> filter(!is.na(why)) |>
  left_join(select(adsl, USUBJID, TRTSDT), by = "USUBJID") |> arrange(TRT01A, USUBJID, AVISITN, PARAMCD)
val <- function(p, x) mapply(function(a, b) fmt(b, dp[[a]]), p, x)
save_rtf(transmute(flag, TRT01A, USUBJID, PARAM, paste("Week", AVISITN), paste0(ADT, " (", as.integer(ADT - TRTSDT) + 1, ")"), val(PARAMCD, BASE), val(PARAMCD, AVAL), paste(A1LO, "-", A1HI), why),
  "l_16_2_8_1", "Notable Abnormal Laboratory Results", "Safety Set, Results After Baseline", "Treatment | Subject | Test | Visit | Date\n(study day) | Baseline | Result | Reference\nrange | Reason listed",
  c(1, 1.3, 2.7, .9, 1.6, .9, .9, 1.1, 1.7), "ULN = upper limit of normal.", prog, listing = TRUE)

# ---- Figures ----------------------------------------------------------------------
m <- post |> group_by(PARAM, TRT01A, AVISITN) |> summarise(n = n(), mean = mean(CHG), se = sd(CHG) / sqrt(n())) |> ungroup()
m <- bind_rows(distinct(m, PARAM, TRT01A) |> mutate(AVISITN = 0, mean = 0, se = 0), m)
save_fig(ggplot(m, aes(AVISITN, mean, colour = TRT01A)) + geom_hline(yintercept = 0, colour = "#9aa5b1") + geom_line(linewidth = 1, position = position_dodge(1.2)) +
  geom_pointrange(aes(ymin = mean - 1.96 * se, ymax = mean + 1.96 * se), position = position_dodge(1.2), size = .45, linewidth = .8) + facet_wrap(~PARAM, scales = "free_y") +
  scale_colour_manual(values = cols) + scale_x_continuous(breaks = c(0, visits)) + theme_tlf + theme(panel.spacing = unit(18, "pt"), strip.text = element_text(size = 12)) +
  labs(title = "Figure 14.3.4.1  Mean change from baseline in laboratory tests", subtitle = "Each panel has its own scale. Bars show 95% confidence intervals.", x = "Week", y = "Mean change from baseline",
    caption = paste0("Safety Set, subjects with a result at each visit.\n", study, ". Program: ", prog)), "f_14_3_4_1")

e <- peak |> mutate(alt = pmax(ALT, .1), bili = pmax(BILI, .1)); lab <- filter(e, ALT > 3 | BILI > 2)
quad <- data.frame(x = c(3.3, .125, 3.3), y = c(5.4, 5.4, .125), t = c("Possible Hy's Law range", "High bilirubin only", "High ALT only"))
save_fig(ggplot(e, aes(alt, bili)) + annotate("rect", xmin = 3, xmax = Inf, ymin = 2, ymax = Inf, fill = "#fde8dc") + geom_vline(xintercept = 3, linetype = 2) + geom_hline(yintercept = 2, linetype = 2) +
  geom_point(aes(colour = TRT01A, shape = TRT01A), size = 2.8, alpha = .75) + geom_text(data = lab, aes(label = USUBJID), vjust = -1, size = 4.2) + geom_text(data = quad, aes(x, y, label = t), hjust = 0, size = 4.6, colour = "#44505f") +
  scale_colour_manual(values = cols) + scale_shape_manual(values = c(16, 17)) + scale_x_log10(breaks = c(.1, .3, 1, 3, 10), limits = c(.12, 12)) + scale_y_log10(breaks = c(.1, .3, 1, 2, 5), limits = c(.12, 6)) + theme_tlf +
  labs(title = "Figure 14.3.4.2  Highest ALT and bilirubin for each subject", subtitle = sprintf("Dashed lines: ALT 3x and bilirubin 2x the upper limit of normal.\nSubjects above both limits within 30 days: %d", sum(peak$both)),
    x = "Highest ALT (multiple of upper limit of normal, log scale)", y = "Highest total bilirubin (multiple of upper limit, log scale)", caption = paste0("Safety Set. Peaks may come from different visits. A point in the shaded area needs medical review before it is called Hy's Law.\n", study, ". Program: ", prog)), "f_14_3_4_2")
