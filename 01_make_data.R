# SIMULATED 52-week trial in rheumatoid arthritis. No real patients, drug or sponsor.
# Creates four analysis datasets with CDISC ADaM-style names: ADSL, ADRS, ADAE, ADLB.
source("00_setup.R"); set.seed(301)
n <- 320; pick <- function(x, p = NULL, k = n) sample(x, k, TRUE, p)

# ---- ADSL: one row per subject -----------------------------------------------
adsl <- data.frame(USUBJID = sprintf("301-%02d-%03d", pick(1:16), 1:n), TRT01P = sample(rep(arms, n / 2)),
  AGE = round(pmin(pmax(rnorm(n, 54, 12), 19), 80)), SEX = pick(c("F", "M"), c(.76, .24)),
  RACE = pick(c("White", "Black or African American", "Asian", "Other"), c(.68, .12, .14, .06)),
  PRIORBIO = pick(c("N", "Y"), c(.65, .35)), BDAS28 = round(pmin(pmax(rnorm(n, 5.9, .8), 3.8), 8.2), 1),
  RANDDT = as.Date("2023-02-01") + pick(0:270))
drug <- adsl$TRT01P == "Drug A"
adsl$SAFFL <- "Y"; adsl$SAFFL[sample(n, 3)] <- "N"                    # randomized, never dosed
adsl$TRT01A <- ifelse(adsl$SAFFL == "Y", adsl$TRT01P, NA)
adsl$TRTSDT <- as.Date(ifelse(adsl$SAFFL == "Y", adsl$RANDDT + pick(0:2), NA))
stop_early <- runif(n) < ifelse(drug, .15, .24)
adsl$DCSREAS <- ifelse(stop_early, ifelse(drug,
  pick(c("Adverse event", "Lack of efficacy", "Withdrawal by subject", "Lost to follow-up"), c(.40, .15, .30, .15)),
  pick(c("Adverse event", "Lack of efficacy", "Withdrawal by subject", "Lost to follow-up"), c(.18, .42, .27, .13))), NA)
last <- ifelse(stop_early, round(runif(n, 25, 340)), 364 + pick(-3:3))
adsl$DCSREAS[adsl$SAFFL == "N"] <- "Withdrawal by subject"
adsl$TRTEDT <- adsl$TRTSDT + last - 1
adsl$EOSSTT <- ifelse(is.na(adsl$DCSREAS), "COMPLETED", "DISCONTINUED")

# ---- ADRS: ACR20 response at each visit (1 = responder, blank = not assessed) --
# A subject effect makes a person's answers at different visits resemble each other.
person <- rnorm(n, 0, 1.7)
p_drug <- c(.36, .52, .60, .62, .61); p_pbo <- c(.17, .27, .33, .34, .32)
adrs <- do.call(rbind, lapply(seq_along(visits), function(j) {
  eta <- 1.4 * qlogis(ifelse(drug, p_drug[j], p_pbo[j])) + person - .6 * (adsl$PRIORBIO == "Y") + .2
  seen <- adsl$SAFFL == "Y" & last >= visits[j] * 7 - 7 & runif(n) > .025
  data.frame(USUBJID = adsl$USUBJID, PARAMCD = "ACR20", AVISITN = visits[j], AVAL = ifelse(seen, rbinom(n, 1, plogis(eta)), NA))
}))
adrs <- arrange(adrs, USUBJID, AVISITN)

# ---- ADAE: one row per adverse event -------------------------------------------
dict <- read.table(sep = "|", strip.white = TRUE, col.names = c("AEBODSYS", "AEDECOD", "pd", "pp"), text = "
Infections and infestations | Nasopharyngitis | .15 | .12
Infections and infestations | Upper respiratory tract infection | .14 | .10
Infections and infestations | Urinary tract infection | .07 | .06
Infections and infestations | Pneumonia | .025 | .012
Gastrointestinal disorders | Nausea | .12 | .07
Gastrointestinal disorders | Diarrhoea | .08 | .07
Investigations | Alanine aminotransferase increased | .09 | .03
Investigations | Neutrophil count decreased | .07 | .012
Nervous system disorders | Headache | .10 | .10
Nervous system disorders | Dizziness | .04 | .045
Skin and subcutaneous tissue disorders | Rash | .06 | .03
Musculoskeletal and connective tissue disorders | Back pain | .05 | .06
Musculoskeletal and connective tissue disorders | Rheumatoid arthritis | .03 | .10
Vascular disorders | Hypertension | .05 | .04")
dosed <- which(adsl$SAFFL == "Y")
adae <- do.call(rbind, lapply(seq_len(nrow(dict)), function(k) {
  hit <- dosed[runif(length(dosed)) < ifelse(drug[dosed], dict$pd[k], dict$pp[k])]
  hit <- c(hit, hit[runif(length(hit)) < .15])                          # some have it twice
  data.frame(i = hit, dict[rep(k, length(hit)), 1:2], day = ceiling(runif(length(hit), 0, last[hit] + 20)))
}))
m <- nrow(adae); serious_term <- adae$AEDECOD == "Pneumonia"
adae$AESEV  <- pick(c("MILD", "MODERATE", "SEVERE"), c(.6, .34, .06), m)
adae$AESER  <- ifelse(runif(m) < ifelse(serious_term, .6, .025), "Y", "N")
adae$AESEV[adae$AESER == "Y" & adae$AESEV == "MILD"] <- "MODERATE"
adae$AEACN  <- "DOSE NOT CHANGED"
# Everyone who stopped because of an adverse event has the event that caused it
quit <- intersect(which(adsl$DCSREAS == "Adverse event"), dosed)
why <- sample(which(dict$AEDECOD %in% c("Pneumonia", "Alanine aminotransferase increased", "Rash", "Nausea", "Rheumatoid arthritis")), length(quit), TRUE)
adae <- rbind(adae, data.frame(i = quit, dict[why, 1:2], day = pmax(1, last[quit] - pick(0:6, k = length(quit))),
  AESEV = pick(c("MODERATE", "SEVERE"), k = length(quit)), AESER = ifelse(runif(length(quit)) < .4, "Y", "N"), AEACN = "DRUG WITHDRAWN"))
early <- sample(dosed, 9)                                              # began before the first dose
adae <- rbind(adae, data.frame(i = early, dict[pick(1:14, k = 9), 1:2], day = -pick(2:20, k = 9), AESEV = "MILD", AESER = "N", AEACN = "NOT APPLICABLE"))
m <- nrow(adae)
adae$AEREL <- ifelse(adae$day > 0 & runif(m) < ifelse(drug[adae$i], .38, .24), "RELATED", "NOT RELATED")
len <- pmax(1, round(rexp(m, 1 / 12)))
adae <- transform(adae, USUBJID = adsl$USUBJID[i], TRT01A = adsl$TRT01A[i],
  ASTDT = adsl$TRTSDT[i] + ifelse(day > 0, day - 1, day)) |>
  mutate(AENDT = as.Date(ifelse(runif(m) < .08, NA, ASTDT + len)), AEOUT = ifelse(is.na(AENDT), "NOT RECOVERED", "RECOVERED")) |>
  select(USUBJID, TRT01A, AEBODSYS, AEDECOD, ASTDT, AENDT, AESEV, AESER, AEREL, AEACN, AEOUT) |> arrange(USUBJID, ASTDT, AEDECOD)

# ---- ADLB: six lab tests at baseline and each visit ------------------------------
tests <- data.frame(PARAMCD = c("ALT", "AST", "BILI", "CREAT", "HGB", "NEUT"),
  PARAM = c("Alanine Aminotransferase (U/L)", "Aspartate Aminotransferase (U/L)", "Bilirubin (umol/L)", "Creatinine (umol/L)", "Hemoglobin (g/L)", "Neutrophils (10^9/L)"),
  mid = c(21, 21, 8.5, 68, 129, 4.0), sd = c(.32, .26, .32, .18, .08, .34), effect = c(.17, .12, .05, .03, .025, -.28),
  A1LO = c(6, 10, 3, 45, 115, 1.8), A1HI = c(40, 37, 21, 100, 160, 7.7), dp = c(0, 0, 1, 0, 0, 2))
adlb <- do.call(rbind, lapply(1:6, function(k) { u <- rnorm(n, 0, tests$sd[k] * .8)
  do.call(rbind, lapply(c(0, visits), function(v) {
    ok <- adsl$SAFFL == "Y" & (v == 0 | (last >= v * 7 - 7 & runif(n) > .02))
    y <- tests$mid[k] * exp(u + rnorm(n, 0, tests$sd[k] * .6) + (v > 0) * drug * tests$effect[k])
    data.frame(i = which(ok), PARAMCD = tests$PARAMCD[k], PARAM = tests$PARAM[k], AVISITN = v, AVAL = round(y[ok], tests$dp[k]), A1LO = tests$A1LO[k], A1HI = tests$A1HI[k]) })) }))
# Two planted liver cases: high ALT alone, and high ALT with high bilirubin
who <- which(drug & last >= 364 & adsl$SAFFL == "Y")[1:2]
set_lab <- function(i, test, visit, value) adlb$AVAL[adlb$i == i & adlb$PARAMCD == test & adlb$AVISITN == visit] <<- value
for (v in c(24, 36)) { set_lab(who[1], "ALT", v, c(252, 131)[(v == 36) + 1]); set_lab(who[1], "AST", v, c(171, 96)[(v == 36) + 1]) }
set_lab(who[2], "ALT", 12, 188); set_lab(who[2], "AST", 12, 149); set_lab(who[2], "BILI", 12, 49.5)
adlb <- adlb |> transform(USUBJID = adsl$USUBJID[i], TRT01A = adsl$TRT01A[i], ADT = adsl$TRTSDT[i] + AVISITN * 7) |>
  select(USUBJID, TRT01A, PARAMCD, PARAM, AVISITN, ADT, AVAL, A1LO, A1HI) |> arrange(USUBJID, PARAMCD, AVISITN)

for (x in c("adsl", "adrs", "adae", "adlb")) write.csv(get(x), file.path("data", paste0(x, ".csv")), row.names = FALSE, na = "")
cat("Simulated", n, "subjects,", nrow(adae), "adverse events,", nrow(adlb), "lab results\n")
