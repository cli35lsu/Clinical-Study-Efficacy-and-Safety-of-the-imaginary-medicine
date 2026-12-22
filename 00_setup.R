# Shared settings and helper functions. Every other program starts by sourcing this.
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(geepack); library(emmeans); library(r2rtf)
})
options(dplyr.summarise.inform = FALSE)

study  <- "Study DEMO-301 (simulated data)"
arms   <- c("Placebo", "Drug A")
visits <- c(4, 12, 24, 36, 52)
for (f in c("data", "tlf", "results")) dir.create(f, showWarnings = FALSE)

read_data <- function(name) {
  d <- read.csv(file.path("data", paste0(name, ".csv")), na.strings = "")
  for (v in intersect(c("TRT01P", "TRT01A"), names(d))) d[[v]] <- factor(d[[v]], arms)
  for (v in grep("DT$", names(d), value = TRUE)) d[[v]] <- as.Date(d[[v]])
  d
}

# ---- Formatting --------------------------------------------------------------
n_pct  <- function(n, N) ifelse(n == 0, "0", sprintf("%d (%.1f)", as.integer(n), 100 * n / N))
fmt    <- function(x, d = 1) ifelse(is.na(x), "", formatC(x, format = "f", digits = d))
fmt_ci <- function(lo, hi, d = 1) sprintf("(%s, %s)", fmt(lo, d), fmt(hi, d))
fmt_p  <- function(p) ifelse(is.na(p), "", ifelse(p < .0001, "<0.0001", sprintf("%.4f", p)))

# ---- Confidence intervals for proportions ------------------------------------
wilson <- function(x, n, z = qnorm(.975)) {
  p <- x / n; mid <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  cbind(lo = mid - half, hi = mid + half)
}
# Newcombe interval for the difference p1 - p2
newcombe <- function(x1, n1, x2, n2) {
  p1 <- x1 / n1; p2 <- x2 / n2; a <- wilson(x1, n1); b <- wilson(x2, n2)
  data.frame(diff = p1 - p2, lo = p1 - p2 - sqrt((p1 - a[, "lo"])^2 + (b[, "hi"] - p2)^2),
             hi = p1 - p2 + sqrt((a[, "hi"] - p1)^2 + (p2 - b[, "lo"])^2))
}

# ---- Write a table or listing as RTF -----------------------------------------
# `head` is one string per header row, with columns separated by " | ".
# The displayed text is also saved as CSV so it can be compared by program.
save_rtf <- function(d, id, title, population, head, width, notes = NULL, program, listing = FALSE,
                     head_width = NULL, rows = if (listing) 28 else 32, size = if (listing) 8 else 9) {
  d <- as.data.frame(lapply(d, as.character), check.names = FALSE); d[is.na(d)] <- ""
  heads <- trimws(gsub("\n", " ", strsplit(tail(head, 1), " | ", fixed = TRUE)[[1]])); heads[heads == ""] <- "Row"
  write.csv(setNames(d, heads), file.path("results", paste0(id, ".csv")), row.names = FALSE)
  just <- if (listing) rep("l", ncol(d)) else c("l", rep("c", ncol(d) - 1))
  kind <- if (listing) "Listing" else "Table"
  number <- gsub("_", ".", sub("^[tl]_", "", id))
  x <- d |> rtf_page(orientation = "landscape", nrow = rows, col_width = 9, margin = c(1, 1, 1.1, .9, .6, .5)) |>
    rtf_title(paste(kind, number), c(title, population), text_font_size = 10)
  for (i in seq_along(head)) x <- rtf_colheader(x, head[i], text_font_size = size,
    col_rel_width = if (i < length(head)) head_width else width,
    text_justification = if (i < length(head)) rep("c", length(head_width)) else just, border_left = "", border_right = "")
  x <- rtf_body(x, col_rel_width = width, text_justification = just, text_font_size = size,
                border_left = "", border_right = "", text_convert = FALSE)
  if (length(notes)) x <- rtf_footnote(x, notes, text_font_size = 8, border_left = "", border_right = "", text_convert = FALSE)
  # text_convert = FALSE stops r2rtf turning "_" and "^" into subscripts and superscripts
  rtf <- rtf_source(x, sprintf("%s. Program: %s", study, program), text_font_size = 8, text_justification = "l", text_convert = FALSE) |>
    rtf_encode(page_footnote = "all", page_source = "all")
  # Mark every cell as table text, so that Mac apps don't merge the first two columns
  rtf <- lapply(rtf, function(p) gsub("(?<!intbl)\\\\pard\\\\hyphpar(?=[^\n]*\\\\cell)", "\\\\pard\\\\intbl\\\\hyphpar", p, perl = TRUE))
  write_rtf(rtf, file.path("tlf", paste0(id, ".rtf")))
  cat("  wrote", id, "\n")
}

# ---- Figures -----------------------------------------------------------------
cols  <- c("Placebo" = "#6b7a8f", "Drug A" = "#c2410c")
theme_tlf <- theme_minimal(base_size = 15) + theme(
  plot.background = element_rect(fill = "white", colour = NA), panel.grid.minor = element_blank(),
  plot.title = element_text(face = "bold", size = 20), plot.title.position = "plot", plot.caption.position = "plot",
  plot.subtitle = element_text(colour = "#44505f", margin = margin(b = 14), lineheight = 1.15),
  plot.caption = element_text(hjust = 0, colour = "#44505f", size = 11, lineheight = 1.2, margin = margin(t = 14)),
  strip.text = element_text(face = "bold", hjust = 0, size = 14), legend.position = "top", legend.justification = "left",
  legend.title = element_blank(), plot.margin = margin(24, 28, 18, 24))
save_fig <- function(p, id, w = 11, h = 8.25) {
  ggsave(file.path("tlf", paste0(id, ".png")), p, width = w, height = h, dpi = 1600 / w, bg = "white")
  cat("  wrote", id, "\n")
}
