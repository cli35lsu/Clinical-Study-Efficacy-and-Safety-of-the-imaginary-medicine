# Independent check. Recalculates key results from the raw data in base R, without
# using the helper functions or geepack, and compares them with the saved outputs.
# Stops with an error if anything disagrees.
rd <- function(f) read.csv(f, na.strings = "", check.names = FALSE); out <- function(id) read.csv(file.path("results", paste0(id, ".csv")), check.names = FALSE, colClasses = "character")
check <- function(what, ok) { if (!isTRUE(all(ok))) stop("QC FAILED: ", what); cat("  ok  ", what, "\n") }
sl <- rd("data/adsl.csv"); rs <- rd("data/adrs.csv"); ae <- rd("data/adae.csv"); lb <- rd("data/adlb.csv")
sf <- sl[sl$SAFFL == "Y", ]; arm <- c("Placebo", "Drug A"); N <- table(factor(sf$TRT01A, arm)); Nr <- table(factor(sl$TRT01P, arm))

# Data
check("one row per subject", !anyDuplicated(sl$USUBJID)); check("events and labs only in dosed subjects", c(ae$USUBJID, lb$USUBJID) %in% sf$USUBJID)
quit <- sf$USUBJID[which(sf$DCSREAS == "Adverse event")]
check("subjects who stopped for an adverse event have that event recorded", setequal(quit, ae$USUBJID[ae$AEACN == "DRUG WITHDRAWN"]))

# GEE written from scratch: alternate between the coefficients and the correlations
gee <- function(y, X, id, t) {
  b <- coef(glm.fit(X, y, family = binomial())); K <- max(t); idx <- split(seq_along(y), id)
  for (it in 1:200) {
    mu <- plogis(drop(X %*% b)); r <- (y - mu) / sqrt(mu * (1 - mu)); phi <- mean(r^2)
    M <- matrix(NA, length(idx), K); for (i in seq_along(idx)) M[i, t[idx[[i]]]] <- r[idx[[i]]]
    R <- diag(K); for (j in 1:(K - 1)) for (k in (j + 1):K) R[j, k] <- R[k, j] <- mean(M[, j] * M[, k], na.rm = TRUE) / phi
    H <- matrix(0, ncol(X), ncol(X)); U <- numeric(ncol(X)); S <- H
    for (g in idx) { v <- mu[g] * (1 - mu[g]); D <- v * X[g, , drop = FALSE]; W <- solve(sqrt(v) %o% sqrt(v) * R[t[g], t[g], drop = FALSE])
      u <- crossprod(D, W %*% (y[g] - mu[g])); H <- H + crossprod(D, W %*% D); U <- U + u; S <- S + tcrossprod(u) }
    step <- drop(solve(H, U)); b <- b + step; if (max(abs(step)) < 1e-10) break
  }
  list(b = b, V = solve(H) %*% S %*% solve(H))
}
d <- merge(rs, sl[c("USUBJID", "TRT01P", "PRIORBIO", "BDAS28")]); d <- d[order(d$USUBJID, d$AVISITN), ]; vis <- c(4, 12, 24, 36, 52)
X <- cbind(1, d$TRT01P == "Drug A", sapply(vis[-1], function(v) d$AVISITN == v), d$PRIORBIO == "Y", d$BDAS28); X <- cbind(X, X[, 2] * X[, 3:6])
same_gee <- function(y, keep, label, ref) { m <- gee(y[keep], X[keep, ], d$USUBJID[keep], match(d$AVISITN, vis)[keep])
  for (v in c(36, 52)) { L <- numeric(12); L[2] <- 1; L[8 + match(v, vis) - 1] <- 1; e <- sum(L * m$b); s <- sqrt(drop(L %*% m$V %*% L)); o <- ref[ref$VISIT == v, ]
    mine <- exp(c(e, e - 1.959964 * s, e + 1.959964 * s)); theirs <- c(o$or, o$or_lo, o$or_hi)
    cat(sprintf("       %s week %d: by hand %.3f (%.3f, %.3f), geepack %.3f (%.3f, %.3f)\n", label, v, mine[1], mine[2], mine[3], theirs[1], theirs[2], theirs[3])); check("GEE odds ratios agree within 1%", abs(mine / theirs - 1) < .01) } }
same_gee(ifelse(is.na(d$AVAL), 0, d$AVAL), rep(TRUE, nrow(d)), "NRI", rd("results/gee_main.csv"))
s <- rd("results/gee_sensitivity.csv"); same_gee(d$AVAL, !is.na(d$AVAL), "Observed", s[grepl("^Observed", s$analysis), ])

# Displayed numbers, rebuilt as text
np <- function(n, N) ifelse(n == 0, "0", sprintf("%d (%.1f)", as.integer(n), 100 * n / N))
t1 <- out("t_14_2_1"); for (v in c(36, 52)) { x <- sapply(arm, function(a) sum(d$AVAL[d$AVISITN == v & d$TRT01P == a] == 1, na.rm = TRUE)); check(paste("responder counts, week", v), np(x, Nr) == unlist(t1[grep(paste("Week", v), t1[[1]]) + 1, 2:3])) }
ae <- merge(ae, sf[c("USUBJID", "TRTSDT", "TRTEDT")]); te <- ae[as.Date(ae$ASTDT) >= as.Date(ae$TRTSDT) & as.Date(ae$ASTDT) <= as.Date(ae$TRTEDT) + 28, ]
subj <- function(x) sapply(arm, function(a) length(unique(x$USUBJID[x$TRT01A == a])))
t2 <- out("t_14_3_1_2"); for (k in unique(c(te$AEDECOD, te$AEBODSYS))) check(paste("AE:", k), np(subj(te[te$AEDECOD == k | te$AEBODSYS == k, ]), N) == unlist(t2[trimws(t2[[1]]) == k, 2:3]))
check("every AE term is in the table", nrow(t2) == 1 + length(unique(te$AEDECOD)) + length(unique(te$AEBODSYS)))
t3 <- out("t_14_3_1_1"); check("AE overview", np(subj(te), N) == unlist(t3[1, 2:3]) & np(subj(te[te$AESER == "Y", ]), N) == unlist(t3[4, 2:3]) & table(factor(te$TRT01A, arm)) == as.integer(unlist(t3[6, 2:3])))
check("AE listing rows", nrow(out("l_16_2_7_1")) == sum(te$AESER == "Y" | te$AEACN == "DRUG WITHDRAWN"))
b <- lb[lb$AVISITN == 0, ]; lb$BASE <- b$AVAL[match(paste(lb$USUBJID, lb$PARAMCD), paste(b$USUBJID, b$PARAMCD))]; t4 <- out("t_14_3_4_1")
for (p in unique(lb$PARAM)) { i <- which(t4[[1]] == p); k <- c(ALT = 1, AST = 1, BILI = 2, CREAT = 1, HGB = 1, NEUT = 3)[[lb$PARAMCD[lb$PARAM == p][1]]]
  check(paste("lab change at week 52:", p), sapply(arm, function(a) { z <- lb[lb$PARAM == p & lb$AVISITN == 52 & lb$TRT01A == a, ]; q <- z$AVAL - z$BASE; sprintf(paste0("%.", k, "f (%.", k, "f)"), mean(q), sd(q)) }) == unlist(t4[i + 6, c(4, 7)])) }
al <- lb[lb$PARAMCD == "ALT" & lb$AVISITN > 0 & lb$AVAL > 120, ]; t5 <- out("t_14_3_4_3"); check("ALT above 3x ULN", sub(" .*", "", unlist(t5[1, 2:3])) == as.character(subj(al)))
cat("All QC checks passed\n")
