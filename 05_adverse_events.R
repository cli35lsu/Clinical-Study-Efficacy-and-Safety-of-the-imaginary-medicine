# Table 14.3.1.1 Overview. Table 14.3.1.2 By system organ class and preferred term.
# Listing 16.2.7.1 Serious events and events leading to discontinuation. Figure 14.3.1 Most common events.
# A treatment-emergent adverse event (TEAE) starts on or after the first dose and
# no later than 28 days after the last dose. Each subject counts once per row.
source("00_setup.R"); prog <- "05_adverse_events.R"
adsl <- read_data("adsl") |> filter(SAFFL == "Y"); N <- table(adsl$TRT01A)
ae <- read_data("adae") |> inner_join(select(adsl, USUBJID, AGE, SEX, TRTSDT, TRTEDT), by = "USUBJID") |>
  mutate(TRTEMFL = ASTDT >= TRTSDT & ASTDT <= TRTEDT + 28, ASTDY = as.integer(ASTDT - TRTSDT) + (ASTDT >= TRTSDT), AENDY = as.integer(AENDT - TRTSDT) + (AENDT >= TRTSDT))
te <- filter(ae, TRTEMFL)
head <- paste(c(" ", sprintf("%s\n(N=%d)", names(N), N)), collapse = " | ")
subjects <- function(d) as.vector(table(distinct(d, USUBJID, TRT01A)$TRT01A))
row <- function(label, d) data.frame(label, t(n_pct(subjects(d), as.vector(N))))

save_rtf(bind_rows(row("Any TEAE", te), row("Any treatment-related TEAE", filter(te, AEREL == "RELATED")), row("Any severe TEAE", filter(te, AESEV == "SEVERE")),
  row("Any serious TEAE", filter(te, AESER == "Y")), row("Any TEAE leading to discontinuation", filter(te, AEACN == "DRUG WITHDRAWN")),
  data.frame(label = "Number of TEAEs", t(as.character(table(te$TRT01A))))),
  "t_14_3_1_1", "Overview of Treatment-Emergent Adverse Events", "Safety Set", head, c(4.5, 2, 2),
  c("TEAE = treatment-emergent adverse event: starts on or after the first dose and within 28 days of the last dose.", "Values are number (%) of subjects, except the last row, which counts events."), prog)

# System organ classes and terms, most common in the Drug A arm first
order_by_drug <- function(d) order(-d$X2, -d$X1, d$term)
count <- function(d, v) bind_rows(lapply(split(d, d[[v]]), function(x) data.frame(term = x[[v]][1], t(subjects(x)))))
soc <- count(te, "AEBODSYS"); soc <- soc[order_by_drug(soc), ]
pt <- lapply(soc$term, function(s) { x <- count(filter(te, AEBODSYS == s), "AEDECOD"); x[order_by_drug(x), ] })
show <- function(d, pad = "") data.frame(label = paste0(pad, d$term), X1 = n_pct(d$X1, N[1]), X2 = n_pct(d$X2, N[2]))
save_rtf(bind_rows(row("Subjects with any TEAE", te), Map(function(i) bind_rows(show(soc[i, ]), show(pt[[i]], "    ")), seq_len(nrow(soc)))),
  "t_14_3_1_2", "Treatment-Emergent Adverse Events by System Organ Class and Preferred Term", "Safety Set", head, c(5, 2, 2),
  "Values are number (%) of subjects. A subject with the same event more than once is counted once.", prog)

lst <- ae |> filter(TRTEMFL, AESER == "Y" | AEACN == "DRUG WITHDRAWN") |> arrange(TRT01A, USUBJID, ASTDT) |>
  transmute(TRT01A, USUBJID, paste0(AGE, "/", SEX), AEDECOD, paste0(ASTDT, " (", ASTDY, ")"), ifelse(is.na(AENDT), "Ongoing", paste0(AENDT, " (", AENDY, ")")),
            tools::toTitleCase(tolower(AESEV)), AESER, ifelse(AEREL == "RELATED", "Y", "N"), ifelse(AEACN == "DRUG WITHDRAWN", "Y", "N"), tools::toTitleCase(tolower(AEOUT)))
save_rtf(lst, "l_16_2_7_1", "Serious Adverse Events and Adverse Events Leading to Discontinuation", "Safety Set, Treatment-Emergent Events",
  "Treatment | Subject | Age/\nSex | Preferred term | Start date\n(study day) | End date\n(study day) | Severity | Serious | Related | Stopped\ndrug | Outcome",
  c(1, 1.3, .7, 2.5, 1.55, 1.55, 1, .8, .8, .8, 1.3), "Study day 1 is the day of the first dose.", prog, listing = TRUE)

p <- count(te, "AEDECOD"); p <- cbind(p, newcombe(p$X2, N[["Drug A"]], p$X1, N[["Placebo"]])); write.csv(p, "results/ae_risk_difference.csv", row.names = FALSE)
p <- p[pmax(p$X1 / N[1], p$X2 / N[2]) >= .05, ] |> arrange(diff); p$term <- factor(p$term, p$term)
long <- bind_rows(transmute(p, term, arm = arms[1], pct = 100 * X1 / N[1]), transmute(p, term, arm = arms[2], pct = 100 * X2 / N[2])) |> mutate(arm = factor(arm, arms))
suppressPackageStartupMessages(library(patchwork)); inner <- theme(plot.title = element_text(size = 14), plot.margin = margin(0, 10, 0, 0))
a <- ggplot(long, aes(pct, term, colour = arm)) + geom_point(size = 4) + scale_colour_manual(values = cols) + scale_x_continuous(limits = c(0, NA), expand = expansion(c(.02, .06))) + theme_tlf + inner + labs(title = "Subjects with the event (%)", x = NULL, y = NULL)
b <- ggplot(p, aes(100 * diff, term)) + geom_vline(xintercept = 0, linetype = 2, colour = "#44505f") + geom_pointrange(aes(xmin = 100 * lo, xmax = 100 * hi), colour = "#1b2430", linewidth = .9, size = .6) + theme_tlf + inner + theme(axis.text.y = element_blank()) + labs(title = "Drug A minus placebo (points, 95% CI)", x = NULL, y = NULL)
save_fig(a + b + plot_annotation(title = "Figure 14.3.1  Most common adverse events", subtitle = "Treatment-emergent events in at least 5% of either arm, ordered by the difference between arms",
  caption = paste0("Newcombe intervals, not adjusted for looking at many events. Safety Set: ", N[2], " on Drug A and ", N[1], " on placebo.\n", study, ". Program: ", prog), theme = theme_tlf), "f_14_3_1")
