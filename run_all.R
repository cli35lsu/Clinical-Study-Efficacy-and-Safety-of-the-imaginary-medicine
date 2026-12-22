# Runs the whole series in order: source("run_all.R") or Rscript run_all.R
for (p in c("01_make_data.R", "02_demographics.R", "03_responder_gee.R", "04_responder_figures.R", "05_adverse_events.R", "06_laboratory.R", "99_qc.R")) {
  cat(p, "\n"); source(p, local = new.env())
}
