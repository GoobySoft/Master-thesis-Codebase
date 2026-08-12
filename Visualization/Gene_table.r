#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(grid)
  library(grDevices)
})

# resolves the directory of the running script, falling back to the working directory
script_dir <- function() {
  a <- commandArgs(FALSE)
  m <- grep("^--file=", a, value = TRUE)
  if (length(m)) return(dirname(normalizePath(sub("^--file=", "", m[1]))))
  if (!is.null(sys.frames())) {
    of <- sys.frame(1)$ofile
    if (!is.null(of)) return(dirname(normalizePath(of)))
  }
  getwd()
}

here <- script_dir()

args    <- commandArgs(trailingOnly = TRUE)
in_csv  <- if (length(args) >= 1) args[1] else file.path(here, "master_table.csv")
out_pdf <- if (length(args) >= 2) args[2] else file.path(here, "master_table.pdf")

if (!file.exists(in_csv) && file.exists("master_table.csv")) {
  in_csv <- normalizePath("master_table.csv")
}

if (!file.exists(in_csv)) {
  stop(sprintf(
    "Could not find the input CSV:\n  %s\nWorking directory:\n  %s\n",
    in_csv, getwd()
  ), call. = FALSE)
}

df <- read.csv(in_csv, stringsAsFactors = FALSE, check.names = FALSE)

# tests whether a cairo PDF device can actually be opened rather than trusting capabilities()
probe_cairo <- function() {
  if (!isTRUE(capabilities("cairo"))) return(FALSE)
  tmp <- tempfile(fileext = ".pdf")
  ok <- tryCatch(
    {
      cairo_pdf(tmp, width = 1, height = 1)
      dev.off()
      TRUE
    },
    error   = function(e) { if (dev.cur() != 1L) try(dev.off(), silent = TRUE); FALSE },
    warning = function(w) { if (dev.cur() != 1L) try(dev.off(), silent = TRUE); FALSE }
  )
  good <- isTRUE(ok) && file.exists(tmp) && !is.na(file.info(tmp)$size) &&
    file.info(tmp)$size > 200
  unlink(tmp)
  isTRUE(good)
}

forced_device <- tolower(Sys.getenv("MTV_DEVICE"))
USE_CAIRO <- if (forced_device == "cairo") {
  TRUE
} else if (forced_device == "pdf") {
  FALSE
} else {
  probe_cairo()
}
USE_UNICODE <- USE_CAIRO

# returns the unicode glyph when the cairo device is active and the ascii fallback otherwise
U <- function(uni, asc) if (USE_UNICODE) uni else asc

CHK  <- U("\u2713", "Y")
NO   <- U("\u2013", "-")
MDOT <- U(" \u00b7 ", " - ")

drop_cols <- c("streams_present", "n_contrasts", "disc_priority_score", "ensg_bare")
df <- df[, !(names(df) %in% drop_cols), drop = FALSE]

# formats a numeric vector to fixed decimals, leaving NA values blank
fmt_num <- function(x, d = 2) {
  ifelse(is.na(x), "", formatC(x, format = "f", digits = d))
}

# formats p-values, switching to scientific notation below 1e-3
fmt_p <- function(x) {
  out   <- rep("", length(x))
  ok    <- !is.na(x)
  small <- ok & x < 1e-3
  out[small]       <- formatC(x[small], format = "e", digits = 1)
  out[ok & !small] <- formatC(x[ok & !small], format = "f", digits = 3)
  out
}

# converts logical-like values into the yes/no glyphs
tick <- function(x) {
  x <- as.character(x)
  ifelse(x %in% c("TRUE", "True", "true"), CHK,
         ifelse(x %in% c("FALSE", "False", "false"), NO, ""))
}

# maps values through a lookup table, returning empty strings for unmatched entries
recode <- function(x, map) {
  out <- unname(map[x])
  out[is.na(out)] <- ""
  out
}

evidence_map <- c(
  "High: replicated + prognostic" = "High",
  "Replicated (TCGA)"             = "Repl",
  "Prognostic only"               = "Prog",
  "Discovery only"                = "Disc"
)
status_map <- c(
  "Inverse corr confirmed" = U("Inv\u2713", "Inv+"),
  "Partial: meth only"     = "P:meth",
  "Not replicated"         = "NotRep",
  "Both move, no corr"     = "Both",
  "Inconsistent (+corr)"   = "Incon+",
  "Partial: expr only"     = "P:expr"
)
dir_disc_map <- c(
  "hyper_down" = U("hyper\u2193", "hyper dn"),
  "hypo_up"    = U("hypo\u2191", "hypo up")
)
layer_map  <- c("promoter" = "prom", "enhancer" = "enh")
coxdir_map <- c("risk (HR>1)" = "risk", "protective (HR<1)" = "prot")

spec <- list(
  list(lab = "Symbol",   grp = "meta", align = "left",   w = 1.5,
       val = df$symbol),
  list(lab = "Evidence", grp = "meta", align = "centre", w = 1.2,
       val = recode(df$evidence_tier, evidence_map)),

  list(lab = "Direction", grp = "disc", align = "centre", w = 1.5,
       val = recode(df$disc_direction, dir_disc_map)),
  list(lab = U("\u0394\u03b2 meth", "d-beta meth"), grp = "disc", align = "right", w = 1.1,
       val = fmt_num(df$disc_delta_beta)),
  list(lab = "logFC expr", grp = "disc", align = "right", w = 1.1,
       val = fmt_num(df$disc_logFC_expr)),
  list(lab = "adjP meth", grp = "disc", align = "right", w = 1.2,
       val = fmt_p(df$disc_adjP_meth)),
  list(lab = "adjP expr", grp = "disc", align = "right", w = 1.2,
       val = fmt_p(df$disc_adjP_expr)),
  list(lab = U("Spearman \u03c1", "Spearman r"), grp = "disc", align = "right", w = 1.0,
       val = fmt_num(df$disc_spearman_rho)),
  list(lab = "Layer", grp = "disc", align = "centre", w = 1.0,
       val = recode(df$disc_layer, layer_map)),

  list(lab = "Novelty", grp = "lit", align = "centre", w = 1.1,
       val = df$novel_label),
  list(lab = "Lit N", grp = "lit", align = "centre", w = 0.8,
       val = as.character(df$lit_N_sources)),

  list(lab = "Repl.", grp = "tcga", align = "centre", w = 0.8,
       val = tick(df$tcga_replicated)),
  list(lab = "Status", grp = "tcga", align = "centre", w = 1.3,
       val = recode(df$tcga_status, status_map)),
  list(lab = U("\u03c1", "rho"), grp = "tcga", align = "right", w = 0.9,
       val = fmt_num(df$tcga_rho)),
  list(lab = U("\u03c1 p", "rho p"), grp = "tcga", align = "right", w = 1.1,
       val = fmt_p(df$tcga_rho_p)),

  list(lab = "HR", grp = "cox_os", align = "right", w = 0.9,
       val = fmt_num(df$cox_HR_OS)),
  list(lab = "95% CI", grp = "cox_os", align = "centre", w = 1.9,
       val = ifelse(is.na(df$cox_CI_OS), "", df$cox_CI_OS)),
  list(lab = "p", grp = "cox_os", align = "right", w = 1.1,
       val = fmt_p(df$cox_p_OS)),
  list(lab = "q", grp = "cox_os", align = "right", w = 1.1,
       val = fmt_p(df$cox_q_OS)),
  list(lab = "sig", grp = "cox_os", align = "centre", w = 0.7,
       val = tick(df$cox_sig_OS)),
  list(lab = "dir", grp = "cox_os", align = "centre", w = 1.0,
       val = recode(df$cox_direction_OS, coxdir_map)),
  list(lab = "PH viol", grp = "cox_os", align = "centre", w = 0.9,
       val = tick(df$cox_ph_violated_OS)),

  list(lab = "HR", grp = "cox_pfi", align = "right", w = 0.9,
       val = fmt_num(df$cox_HR_PFI)),
  list(lab = "95% CI", grp = "cox_pfi", align = "centre", w = 1.9,
       val = ifelse(is.na(df$cox_CI_PFI), "", df$cox_CI_PFI)),
  list(lab = "p", grp = "cox_pfi", align = "right", w = 1.1,
       val = fmt_p(df$cox_p_PFI)),
  list(lab = "q", grp = "cox_pfi", align = "right", w = 1.1,
       val = fmt_p(df$cox_q_PFI)),
  list(lab = "sig", grp = "cox_pfi", align = "centre", w = 0.7,
       val = tick(df$cox_sig_PFI)),
  list(lab = "dir", grp = "cox_pfi", align = "centre", w = 1.0,
       val = recode(df$cox_direction_PFI, coxdir_map)),
  list(lab = "PH viol", grp = "cox_pfi", align = "centre", w = 0.9,
       val = tick(df$cox_ph_violated_PFI))
)

labels  <- vapply(spec, `[[`, "", "lab")
groups  <- vapply(spec, `[[`, "", "grp")
aligns  <- vapply(spec, `[[`, "", "align")
weights <- vapply(spec, `[[`, 0, "w")
body    <- do.call(cbind, lapply(spec, `[[`, "val"))
ncol_t  <- length(spec)
nrow_t  <- nrow(df)

pal <- list(
  meta    = c(span = "#4D4D4D", head = "#E4E4E4", body = "#F5F5F5", txt = "#FFFFFF"),
  disc    = c(span = "#1B7A5A", head = "#D3EAE1", body = "#EDF7F3", txt = "#FFFFFF"),
  lit     = c(span = "#8A7A3C", head = "#EAE1C6", body = "#F7F2E4", txt = "#FFFFFF"),
  tcga    = c(span = "#2C5F9E", head = "#D3E1F1", body = "#EDF3FA", txt = "#FFFFFF"),
  cox_os  = c(span = "#6B4A9A", head = "#E0D6EE", body = "#F2EDF8", txt = "#FFFFFF"),
  cox_pfi = c(span = "#9A4A82", head = "#EDD6E5", body = "#F9EDF4", txt = "#FFFFFF")
)
span_defs <- list(
  list(grp = "meta",    title = "Gene"),
  list(grp = "disc",    title = "Discovery (multi-omic)"),
  list(grp = "lit",     title = "Literature"),
  list(grp = "tcga",    title = "TCGA replication"),
  list(grp = "cox_os",  title = paste0("Cox", MDOT, "OS")),
  list(grp = "cox_pfi", title = paste0("Cox", MDOT, "PFI"))
)

PAGE_W <- 11.69
PAGE_H <- 8.27
m_l <- 0.30
m_r <- 0.30
m_t <- 0.55
m_b <- 0.95
area_w <- PAGE_W - m_l - m_r
area_h <- PAGE_H - m_t - m_b

h_span    <- 0.24
h_header  <- 0.92
row_h     <- 0.140
h_headblk <- h_span + h_header
rows_per_page <- floor((area_h - h_headblk) / row_h)
n_pages <- ceiling(nrow_t / rows_per_page)

xb <- c(0, cumsum(weights) / sum(weights))
xc <- (xb[-1] + xb[-length(xb)]) / 2

runs      <- rle(groups)
run_end   <- cumsum(runs$lengths)
run_start <- run_end - runs$lengths + 1

# pushes a viewport covering the printable area inside the page margins
open_area <- function() {
  pushViewport(viewport(x = unit(m_l, "in"), y = unit(m_b, "in"),
                        width = unit(area_w, "in"), height = unit(area_h, "in"),
                        just = c("left", "bottom"),
                        xscale = c(0, 1), yscale = c(0, area_h)))
}

# draws one cell's text with the requested horizontal alignment inside its bounds
cell_text <- function(txt, xl, xr, yb, yt, align, cex, col = "#1A1A1A", face = 1) {
  if (is.na(txt) || txt == "") return(invisible())
  pad <- 0.006
  if (align == "left") {
    x <- xl + pad
    hj <- 0
  } else if (align == "right") {
    x <- xr - pad
    hj <- 1
  } else {
    x <- (xl + xr) / 2
    hj <- 0.5
  }
  grid.text(txt, x = x, y = unit((yb + yt) / 2, "in"),
            just = c(hj, 0.5),
            gp = gpar(fontsize = cex, col = col, fontface = face))
}

# renders one page of the table with its group bands, headers, body and legend
draw_page <- function(rows, page_i) {
  grid.newpage()
  grid.text("Gene Candidates",
            x = unit(m_l, "in"), y = unit(PAGE_H - 0.30, "in"),
            just = c("left", "centre"), gp = gpar(fontsize = 12, fontface = 2))
  grid.text(sprintf("page %d / %d%s%d genes", page_i, n_pages, MDOT, nrow_t),
            x = unit(PAGE_W - m_r, "in"), y = unit(PAGE_H - 0.30, "in"),
            just = c("right", "centre"), gp = gpar(fontsize = 8, col = "#666666"))

  open_area()
  n_here <- length(rows)
  top_y  <- area_h
  y_span_t <- top_y
  y_span_b <- top_y - h_span
  y_hdr_t  <- y_span_b
  y_hdr_b  <- y_hdr_t - h_header
  y_bod_t  <- y_hdr_b

  for (r in seq_along(runs$values)) {
    cl <- pal[[runs$values[r]]]
    xl <- xb[run_start[r]]
    xr <- xb[run_end[r] + 1]
    grid.rect(x = xl, y = unit(y_bod_t - n_here * row_h, "in"),
              width = xr - xl, height = unit(n_here * row_h, "in"),
              just = c("left", "bottom"), gp = gpar(fill = cl["body"], col = NA))
  }

  for (i in seq_len(n_here)) {
    if (i %% 2 == 0) {
      yt <- y_bod_t - (i - 1) * row_h
      grid.rect(x = 0, y = unit(yt - row_h, "in"),
                width = 1, height = unit(row_h, "in"),
                just = c("left", "bottom"), gp = gpar(fill = "#00000010", col = NA))
    }
  }

  for (sd in span_defs) {
    idx <- which(groups == sd$grp)
    xl  <- xb[min(idx)]
    xr  <- xb[max(idx) + 1]
    cl  <- pal[[sd$grp]]
    grid.rect(x = xl, y = unit(y_span_b, "in"),
              width = xr - xl, height = unit(h_span, "in"),
              just = c("left", "bottom"),
              gp = gpar(fill = cl["span"], col = "#FFFFFF", lwd = 0.8))
    grid.text(sd$title, x = (xl + xr) / 2, y = unit((y_span_b + y_span_t) / 2, "in"),
              just = "centre",
              gp = gpar(fontsize = 7.3, fontface = 2, col = cl["txt"]))
  }

  for (j in seq_len(ncol_t)) {
    cl <- pal[[groups[j]]]
    grid.rect(x = xb[j], y = unit(y_hdr_b, "in"),
              width = xb[j + 1] - xb[j], height = unit(h_header, "in"),
              just = c("left", "bottom"),
              gp = gpar(fill = cl["head"], col = "#FFFFFF", lwd = 0.5))
    grid.text(labels[j], x = xc[j], y = unit(y_hdr_b + 0.03, "in"),
              rot = 90, just = c("left", "centre"),
              gp = gpar(fontsize = 6.6, fontface = 2, col = "#222222"))
  }

  for (i in seq_len(n_here)) {
    gi <- rows[i]
    yt <- y_bod_t - (i - 1) * row_h
    yb <- yt - row_h
    for (j in seq_len(ncol_t)) {
      face <- if (j == 1) 2 else 1
      cell_text(body[gi, j], xb[j], xb[j + 1], yb, yt, aligns[j],
                cex = 5.8, face = face)
    }
  }

  y_block_b <- y_bod_t - n_here * row_h
  for (i in 0:n_here) {
    yy <- y_bod_t - i * row_h
    grid.lines(x = c(0, 1), y = unit(c(yy, yy), "in"),
               gp = gpar(col = "#FFFFFF", lwd = 0.6))
  }
  for (r in seq_along(runs$values)) {
    xr <- xb[run_end[r] + 1]
    grid.lines(x = c(xr, xr), y = unit(c(y_block_b, y_span_t), "in"),
               gp = gpar(col = "#FFFFFF", lwd = 1.4))
  }
  grid.rect(x = 0, y = unit(y_block_b, "in"),
            width = 1, height = unit(top_y - y_block_b, "in"),
            just = c("left", "bottom"), gp = gpar(fill = NA, col = "#BBBBBB", lwd = 0.8))
  grid.lines(x = c(0, 1), y = unit(c(y_hdr_b, y_hdr_b), "in"),
             gp = gpar(col = "#888888", lwd = 0.8))
  popViewport()

  leg1 <- paste0("Evidence: High=replicated+prognostic", MDOT, "Repl=replicated (TCGA)", MDOT,
                 "Prog=prognostic only", MDOT, "Disc=discovery only.    ",
                 "Direction: ", U("hyper\u2193", "hyper dn"), "=hyper-methylated/down", MDOT,
                 U("hypo\u2191", "hypo up"), "=hypo-methylated/up.    Layer: prom=promoter",
                 MDOT, "enh=enhancer.")
  leg2 <- paste0("TCGA status: ", U("Inv\u2713", "Inv+"), "=inverse corr confirmed", MDOT,
                 "P:meth / P:expr=partial", MDOT, "Both=both move,no corr", MDOT,
                 "Incon+=inconsistent", MDOT, "NotRep=not replicated.    ",
                 "Cox dir: risk (HR>1) / prot (HR<1).    ", CHK, "=yes  ", NO,
                 "=no.    p/q<1e-3 in scientific notation.")
  grid.text(leg1, x = unit(m_l, "in"), y = unit(0.52, "in"), just = c("left", "centre"),
            gp = gpar(fontsize = 6.0, col = "#555555"))
  grid.text(leg2, x = unit(m_l, "in"), y = unit(0.37, "in"), just = c("left", "centre"),
            gp = gpar(fontsize = 6.0, col = "#555555"))
  grid.text("Colour groups:", x = unit(m_l, "in"), y = unit(0.19, "in"),
            just = c("left", "centre"),
            gp = gpar(fontsize = 6.2, fontface = 2, col = "#333333"))

  keyx <- m_l + 0.95
  for (sd in span_defs) {
    cl <- pal[[sd$grp]]
    grid.rect(x = unit(keyx, "in"), y = unit(0.19, "in"),
              width = unit(0.14, "in"), height = unit(0.10, "in"),
              just = c("left", "centre"), gp = gpar(fill = cl["span"], col = NA))
    grid.text(sd$title, x = unit(keyx + 0.18, "in"), y = unit(0.19, "in"),
              just = c("left", "centre"), gp = gpar(fontsize = 6.0, col = "#555555"))
    keyx <- keyx + 0.20 + nchar(sd$title) * 0.052 + 0.28
  }
}

if (USE_CAIRO) {
  cairo_pdf(out_pdf, width = PAGE_W, height = PAGE_H, onefile = TRUE, family = "sans")
} else {
  pdf(out_pdf, width = PAGE_W, height = PAGE_H, onefile = TRUE)
}
for (p in seq_len(n_pages)) {
  first <- (p - 1) * rows_per_page + 1
  last  <- min(p * rows_per_page, nrow_t)
  draw_page(first:last, p)
}
invisible(dev.off())