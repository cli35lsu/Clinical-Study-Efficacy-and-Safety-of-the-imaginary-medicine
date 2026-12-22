# Table 14.1.1 Subject disposition. Table 14.1.2 Demographics and baseline characteristics.
source("00_setup.R")
adsl <- read_data("adsl"); prog <- "02_demographics.R"
adsl <- bind_rows(adsl, mutate(adsl, TRT01P = "Total")) |> mutate(TRT01P = factor(TRT01P, c(arms, "Total")))
N <- table(adsl$TRT01P)
head <- paste(c(" ", sprintf("%s\n(N=%d)", names(N), N)), collapse = " | ")

count_row <- function(label, test, d = adsl) {
  n <- tapply(test, d$TRT01P, sum, na.rm = TRUE)
  data.frame(label, t(n_pct(as.vector(n), as.vector(N))))
}
reasons <- names(sort(table(adsl$DCSREAS), decreasing = TRUE))
disp <- bind_rows(
  count_row("Randomized", TRUE | adsl$AGE > 0), count_row("Received at least one dose (Safety Set)", adsl$SAFFL == "Y"),
  count_row("Completed week 52", adsl$EOSSTT == "COMPLETED"), count_row("Discontinued early", adsl$EOSSTT == "DISCONTINUED"),
  lapply(reasons, function(r) count_row(paste0("    ", r), adsl$DCSREAS %in% r)))
save_rtf(disp, "t_14_1_1", "Subject Disposition", "All Randomized Subjects", head, c(4, 2, 2, 2),
         "Values are n (%). Percentages use the number of randomized subjects.", prog)

number_rows <- function(label, v, d = 1) {
  s <- lapply(split(adsl[[v]], adsl$TRT01P), function(x) c(as.character(sum(!is.na(x))), sprintf("%s (%s)", fmt(mean(x), d), fmt(sd(x), d + 1)),
    fmt(median(x), d), sprintf("%s, %s", fmt(min(x), d - 1 + (v == "BDAS28")), fmt(max(x), d - 1 + (v == "BDAS28")))))
  data.frame(label = c(label, paste0("    ", c("n", "Mean (SD)", "Median", "Min, Max"))), rbind("", do.call(cbind, s)))
}
class_rows <- function(label, v, levels) bind_rows(setNames(data.frame(label, "", "", ""), names(count_row("", TRUE | adsl$AGE > 0))),
  lapply(names(levels), function(l) count_row(paste0("    ", levels[[l]]), adsl[[v]] == l)))
same <- function(x) setNames(x, c("label", arms, "Total"))
demog <- bind_rows(same(number_rows("Age (years)", "AGE")), same(class_rows("Sex, n (%)", "SEX", c(F = "Female", M = "Male"))),
  same(class_rows("Race, n (%)", "RACE", setNames(nm = c("White", "Black or African American", "Asian", "Other")))),
  same(class_rows("Previous biologic use, n (%)", "PRIORBIO", c(Y = "Yes", N = "No"))), same(number_rows("Baseline DAS28", "BDAS28")))
save_rtf(demog, "t_14_1_2", "Demographics and Baseline Characteristics", "All Randomized Subjects", head, c(4, 2, 2, 2),
         "DAS28 = Disease Activity Score in 28 joints. SD = standard deviation.", prog)
