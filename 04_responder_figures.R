# Figure 14.2.1 Responder rate over time. Figure 14.2.2 Subgroups at week 52.
source("00_setup.R")
o <- read.csv("results/responder_by_visit.csv") |> mutate(TRT01P = factor(TRT01P, arms)); g <- read.csv("results/gee_main.csv")
key <- function(v) with(g[g$VISIT == v, ], sprintf("Week %d: odds ratio %.2f (95%% CI %.2f to %.2f), p %s", v, or, or_lo, or_hi, ifelse(p < .0001, "< 0.0001", paste("=", fmt_p(p)))))
end <- filter(o, AVISITN == 52)
save_fig(ggplot(o, aes(AVISITN, 100 * x / N, colour = TRT01P)) +
  geom_line(linewidth = 1.2, position = position_dodge(1)) + geom_pointrange(aes(ymin = 100 * lo, ymax = 100 * hi), position = position_dodge(1), linewidth = .9, size = .7) +
  geom_text(data = end, aes(label = sprintf("%s  %.0f%%", TRT01P, 100 * x / N)), hjust = 0, nudge_x = 1.6, size = 5.2, fontface = "bold", colour = "#1b2430") +
  scale_colour_manual(values = cols, guide = "none") + scale_x_continuous(breaks = visits, limits = c(2, 63)) + scale_y_continuous(limits = c(0, 80), expand = c(0, 0)) + theme_tlf +
  labs(title = "Figure 14.2.1  ACR20 responder rate over 52 weeks", subtitle = paste(key(36), key(52), sep = "\n"), x = "Week", y = "Responders (%)",
    caption = paste0("All randomized subjects; missing visits count as non-response. Bars: 95% Wilson intervals. Odds ratios: repeated-measures GEE.\n", study, ". Program: 04_responder_figures.R")), "f_14_2_1")

d <- read_data("adrs") |> filter(AVISITN == 52) |> inner_join(read_data("adsl"), by = "USUBJID") |>
  mutate(Y = ifelse(is.na(AVAL), 0, AVAL), All = "All subjects", Age = ifelse(AGE < 65, "Under 65", "65 and over"), Sex = ifelse(SEX == "F", "Female", "Male"),
         Biologic = ifelse(PRIORBIO == "Y", "Previous biologic: yes", "Previous biologic: no"), Activity = ifelse(BDAS28 > 5.1, "DAS28 above 5.1", "DAS28 5.1 or below"))
sub <- bind_rows(lapply(c("All", "Age", "Sex", "Biologic", "Activity"), function(v) {
  pint <- if (v == "All") NA else anova(glm(reformulate(c("TRT01P", v), "Y"), binomial, d), glm(reformulate(c("TRT01P", v, paste0("TRT01P:", v)), "Y"), binomial, d), test = "LRT")[2, "Pr(>Chi)"]
  bind_rows(lapply(split(d, d[[v]]), function(s) { m <- summary(glm(Y ~ TRT01P, binomial, s))$coefficients[2, ]
    t <- table(s$TRT01P, factor(s$Y, 0:1)); data.frame(group = v, level = s[[v]][1], x0 = t[1, 2], n0 = sum(t[1, ]), x1 = t[2, 2], n1 = sum(t[2, ]),
      or = exp(m[1]), lo = exp(m[1] - 1.96 * m[2]), hi = exp(m[1] + 1.96 * m[2]), p_interaction = pint) })) }))
write.csv(sub, "results/subgroups_week52.csv", row.names = FALSE)
sub$y <- rev(seq_len(nrow(sub)))
save_fig(ggplot(sub, aes(or, y)) + geom_vline(xintercept = 1, linetype = 2, colour = "#44505f") + geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 1.1, colour = cols[2], orientation = "y") +
  geom_point(aes(size = n0 + n1), shape = 15, colour = cols[2]) + scale_size_area(max_size = 7, guide = "none") +
  geom_text(aes(.012, label = level, fontface = ifelse(group == "All", "bold", "plain")), hjust = 0, size = 4.8) + geom_text(aes(.1, label = sprintf("%d/%d", x1, n1)), size = 4.6) + geom_text(aes(.21, label = sprintf("%d/%d", x0, n0)), size = 4.6) +
  geom_text(aes(14, label = sprintf("%.2f (%.2f, %.2f)", or, lo, hi)), hjust = 0, size = 4.6) +
  annotate("text", c(.012, .1, .21, 14), nrow(sub) + 1, label = c("Subgroup", "Drug A", "Placebo", "Odds ratio (95% CI)"), hjust = c(0, .5, .5, 0), fontface = "bold", size = 4.8) +
  annotate("text", c(.93, 1.08), .2, label = c("Favors placebo", "Favors Drug A"), hjust = c(1, 0), size = 4.4, colour = "#44505f") +
  scale_x_log10(breaks = c(.5, 1, 2, 4, 8), limits = c(.012, 75)) + scale_y_continuous(limits = c(0, nrow(sub) + 1.4), breaks = NULL) + theme_tlf + theme(panel.grid.major = element_blank()) +
  labs(title = "Figure 14.2.2  ACR20 response at week 52 by subgroup", subtitle = "Responders / subjects in each arm, with the odds ratio for Drug A against placebo", x = "Odds ratio (log scale)", y = NULL,
    caption = paste0("Logistic model in each subgroup; missing visits count as non-response. Exploratory: the study was not sized for subgroups.\nInteraction p-values: ",
      paste(sprintf("%s %.2f", c("age", "sex", "previous biologic", "DAS28"), unique(sub$p_interaction[!is.na(sub$p_interaction)])), collapse = ", "), ".\n", study, ". Program: 04_responder_figures.R")), "f_14_2_2")
