#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ============================================================
# plot_tajimaD_baypass_regions_heatmap_from_theta.R
#
# Purpose:
#   1) Read ANGSD/thetaStat *.thetas.pestPG files for all pairs/ecotypes.
#   2) Use an explicit region coordinate file, e.g. the 49 BayPass regions:
#        tajimaD_baypass_regions_10000window_10000step_summary_overall.tsv
#   3) Calculate mean Tajima's D per region per pair/ecotype.
#   4) Plot:
#        - absolute Tajima's D heatmap: region x population/ecotype
#        - ecotype contrast heatmap: riverine Tajima's D - lacustrine Tajima's D
#
# Usage:
#   Rscript plot_tajimaD_baypass_regions_heatmap_from_theta.R \
#     tajimaD_baypass_regions_10000window_10000step_summary_overall.tsv \
#     10000window_10000step \
#     tajimaD_baypass_regions_10000window_10000step \
#     /data1/home/gasperr/loco-pipe_FINAL_pairs
# ============================================================

args <- commandArgs(trailingOnly = TRUE)

regions_file <- if (length(args) >= 1) args[1] else "tajimaD_baypass_regions_10000window_10000step_summary_overall.tsv"
win_tag      <- if (length(args) >= 2) args[2] else "10000window_10000step"
out_prefix   <- if (length(args) >= 3) args[3] else paste0("tajimaD_baypass_regions_", win_tag)
base_dir     <- if (length(args) >= 4) args[4] else "/data1/home/gasperr/loco-pipe_FINAL_pairs"

# Edit here if needed
tags     <- c("bld", "boh", "swe", "swz")
ecotypes <- c("lacustrine", "riverine")

# Slovenske oznake, uporabljene samo na diagramih.
pair_labels <- c(
  bld = "Bled",
  boh = "Bohinj",
  swe = "Švedska",
  swz = "Švica"
)
pop_eco_labels <- c(
  bld_lac = "Bled – jezerski",
  boh_lac = "Bohinj – jezerski",
  swe_lac = "Švedska – jezerski",
  swz_lac = "Švica – jezerski",
  bld_riv = "Bled – potočni",
  boh_riv = "Bohinj – potočni",
  swe_riv = "Švedska – potočni",
  swz_riv = "Švica – potočni"
)

min_nsites <- 1
label_cells <- TRUE

# ------------------------------------------------------------
# Helpers
# ------------------------------------------------------------
parse_window_size <- function(x) {
  z <- sub("window.*$", "", x)
  z <- suppressWarnings(as.integer(z))
  if (!is.finite(z) || is.na(z) || z <= 0) {
    warning("Could not parse window size from win_tag=", x, "; using 10000")
    z <- 10000L
  }
  z
}

normalize_chr <- function(x) {
  x <- as.character(x)
  x <- gsub("^[cC][hH][rR]", "", x)
  x <- sub("^0+([0-9]+)$", "\\1", x)
  paste0("chr", sprintf("%02d", suppressWarnings(as.integer(x))))
}

read_regions <- function(path) {
  r <- fread(path)
  nms0 <- names(r)
  nms <- tolower(gsub("[^A-Za-z0-9]+", "_", nms0))
  setnames(r, nms0, nms)

  required <- c("cluster_label", "chr", "start", "end")
  miss <- setdiff(required, names(r))
  if (length(miss) > 0) {
    stop("Region file is missing columns: ", paste(miss, collapse = ", "),
         "\nAvailable columns: ", paste(names(r), collapse = ", "))
  }

  r[, chr := normalize_chr(chr)]
  r[, chr_num := suppressWarnings(as.integer(gsub("^chr", "", chr)))]
  r[, start := as.integer(start)]
  r[, end := as.integer(end)]

  # Optional annotation columns from the Tajima/BayPass region summary.
  if (!("n_snps" %in% names(r))) r[, n_snps := NA_integer_]
  if (!("max_c2" %in% names(r))) r[, max_c2 := NA_real_]
  if (!("mean_tajima" %in% names(r))) r[, overall_mean_tajima := NA_real_] else setnames(r, "mean_tajima", "overall_mean_tajima")

  r <- r[!is.na(chr_num) & !is.na(start) & !is.na(end)]
  r[start > end, c("start", "end") := .(end, start)]
  r[, region_i := .I]
  r[, region_label := paste0(cluster_label, " (", chr, ":", round(start / 1e6, 2), "-", round(end / 1e6, 2), " Mb)")]
  r[]
}

read_theta_pestpg <- function(f, pair_tag, eco) {
  finalize_dt <- function(dt) {
    if (ncol(dt) < 13) return(data.table())

    # Keep the first 12 columns and use the last column as nSites.
    # This works with thetaStat pestPG files even if there are trailing fields.
    dt <- cbind(dt[, 1:12], nSites_raw = dt[[ncol(dt)]])
    setnames(dt, c("win", "Chr", "WinCenter", "tW", "tP", "tF", "tH", "tL",
                   "Tajima", "fuf", "fudfayh", "zeng", "nSites"))

    for (j in names(dt)) dt[[j]] <- gsub("\r", "", dt[[j]])

    dt[, Chr := normalize_chr(trimws(Chr))]
    dt[, chr_num := suppressWarnings(as.integer(gsub("^chr", "", Chr)))]

    num_cols <- c("WinCenter", "tW", "tP", "tF", "tH", "tL", "Tajima", "fuf", "fudfayh", "zeng", "nSites")
    for (cc in num_cols) {
      x <- trimws(dt[[cc]])
      x <- ifelse(tolower(x) %in% c("nan", "-nan", "na", "-na", "inf", "-inf"), NA, x)
      dt[[cc]] <- suppressWarnings(as.numeric(x))
    }

    dt[, pair := pair_tag]
    dt[, ecotype := eco]
    dt[]
  }

  dt1 <- tryCatch(
    fread(f, header = FALSE, skip = 1, sep = "\t", quote = "", fill = TRUE, showProgress = FALSE),
    error = function(e) NULL
  )
  if (!is.null(dt1) && ncol(dt1) >= 13) return(finalize_dt(dt1))

  # Fallback parser for whitespace-damaged files
  lines <- readLines(f, warn = FALSE)
  lines <- lines[!grepl("^#", lines)]
  lines <- gsub("\r", "", lines)
  lines <- trimws(lines)
  lines <- lines[nzchar(lines)]
  if (length(lines) == 0) return(data.table())

  spl <- strsplit(lines, "\\s+")
  has_chr <- vapply(spl, function(x) any(grepl("^chr[0-9]+$", x, ignore.case = TRUE)), logical(1))
  spl <- spl[has_chr]
  if (length(spl) == 0) return(data.table())

  rows <- lapply(spl, function(x) {
    i <- which(grepl("^chr[0-9]+$", x, ignore.case = TRUE))[1]
    if (is.na(i) || length(x) < i + 10) return(NULL)
    c(
      win       = if (i > 1) x[i - 1] else NA_character_,
      Chr       = x[i],
      WinCenter = x[i + 1],
      tW        = x[i + 2],
      tP        = x[i + 3],
      tF        = x[i + 4],
      tH        = x[i + 5],
      tL        = x[i + 6],
      Tajima    = x[i + 7],
      fuf       = x[i + 8],
      fudfayh   = x[i + 9],
      zeng      = x[i + 10],
      nSites    = x[length(x)]
    )
  })
  rows <- rows[!vapply(rows, is.null, logical(1))]
  if (length(rows) == 0) return(data.table())

  finalize_dt(as.data.table(do.call(rbind, rows)))
}

# ------------------------------------------------------------
# Read region coordinates and thetaStat files
# ------------------------------------------------------------
win_size <- parse_window_size(win_tag)
half_win <- floor(win_size / 2)

regions <- read_regions(regions_file)
message("Candidate regions from explicit region file: ", nrow(regions))
message("Window size parsed from win_tag: ", win_size)

x <- list()
for (tag in tags) {
  theta_dir <- file.path(base_dir, paste0("loco-pipe_FINAL_", tag), "angsd", "get_theta")
  for (eco in ecotypes) {
    pattern <- paste0("^", eco, "\\.chr[0-9]+\\.", win_tag, "\\.thetas\\.pestPG$")
    files <- list.files(theta_dir, pattern = pattern, full.names = TRUE)
    if (length(files) == 0) {
      warning("No thetaStat pestPG files for tag=", tag, " eco=", eco, " in: ", theta_dir)
      next
    }
    message("Reading ", length(files), " files for ", tag, " / ", eco)
    for (f in files) x[[length(x) + 1]] <- read_theta_pestpg(f, tag, eco)
  }
}

dt <- rbindlist(x, use.names = TRUE, fill = TRUE)
message("Combined rows, raw: ", nrow(dt))
if (nrow(dt) == 0) stop("Nothing parsed from thetaStat files.")

dt <- dt[!is.na(chr_num) & !is.na(WinCenter) & !is.na(Tajima) & !is.na(nSites)]
dt <- dt[nSites >= min_nsites]
message("Rows after filtering: ", nrow(dt))
if (nrow(dt) == 0) stop("No usable Tajima/thetaStat windows after filtering.")

# Build window intervals from WinCenter, because pestPG has center coordinates.
dt[, win_start := pmax(1L, as.integer(WinCenter) - half_win + 1L)]
dt[, win_end := as.integer(WinCenter) + half_win]

# ------------------------------------------------------------
# Overlap theta windows with candidate regions
# ------------------------------------------------------------
reg_iv <- regions[, .(region_i, cluster_label, region_label, chr, start, end, chr_num, n_snps, max_c2, overall_mean_tajima)]
setkey(reg_iv, chr, start, end)

win_iv <- dt[, .(pair, ecotype, chr = Chr, win_start, win_end, WinCenter, tajima = Tajima, nSites)]
setkey(win_iv, chr, win_start, win_end)

ov <- foverlaps(
  win_iv,
  reg_iv,
  by.x = c("chr", "win_start", "win_end"),
  by.y = c("chr", "start", "end"),
  type = "any",
  nomatch = 0L
)

if (nrow(ov) == 0) {
  stop("No overlaps between Tajima's D windows and candidate regions. Check chr naming and coordinates.")
}

summary_dt <- ov[, .(
  chr = unique(chr)[1],
  chr_num = unique(chr_num)[1],
  start = unique(start)[1],
  end = unique(end)[1],
  n_snps = unique(n_snps)[1],
  max_c2 = unique(max_c2)[1],
  overall_mean_tajima = unique(overall_mean_tajima)[1],
  n_windows = .N,
  mean_tajima = mean(tajima, na.rm = TRUE),
  weighted_mean_tajima = weighted.mean(tajima, w = fifelse(is.na(nSites), 0, nSites), na.rm = TRUE),
  median_tajima = median(tajima, na.rm = TRUE),
  sd_tajima = sd(tajima, na.rm = TRUE),
  min_tajima = min(tajima, na.rm = TRUE),
  max_tajima = max(tajima, na.rm = TRUE),
  mean_nSites = mean(nSites, na.rm = TRUE)
), by = .(region_i, cluster_label, region_label, pair, ecotype)]

# Keep empty region/pair/ecotype combinations as NA rows, if any.
all_combos <- CJ(region_i = regions$region_i, pair = tags, ecotype = ecotypes)
all_combos <- merge(all_combos, regions[, .(region_i, cluster_label, region_label, chr, chr_num, start, end, n_snps, max_c2, overall_mean_tajima)], by = "region_i", all.x = TRUE)
summary_dt <- merge(
  all_combos,
  summary_dt[, .(region_i, pair, ecotype, n_windows, mean_tajima, weighted_mean_tajima, median_tajima, sd_tajima, min_tajima, max_tajima, mean_nSites)],
  by = c("region_i", "pair", "ecotype"),
  all.x = TRUE,
  sort = FALSE
)
summary_dt[is.na(n_windows), n_windows := 0L]
setorder(summary_dt, chr_num, start, pair, ecotype)

summary_file <- paste0(out_prefix, "_summary_by_pair_ecotype.tsv")
fwrite(summary_dt, summary_file, sep = "\t", quote = FALSE, na = "NA")

# Matrix for absolute Tajima's D heatmap
summary_dt[, pop_eco := paste0(pair, "_", ifelse(ecotype == "lacustrine", "lac", "riv"))]
col_order <- c("bld_lac", "boh_lac", "swe_lac", "swz_lac", "bld_riv", "boh_riv", "swe_riv", "swz_riv")

mat_dt <- dcast(summary_dt, region_i + cluster_label + region_label + chr + chr_num + start + end ~ pop_eco, value.var = "mean_tajima")
setorder(mat_dt, chr_num, start)
matrix_file <- paste0(out_prefix, "_matrix.tsv")
fwrite(mat_dt, matrix_file, sep = "\t", quote = FALSE, na = "NA")

# Contrast table: riverine - lacustrine within each pair
wide_eco <- dcast(summary_dt, region_i + cluster_label + region_label + chr + chr_num + start + end + pair ~ ecotype, value.var = "mean_tajima")
wide_eco[, tajimaD_diff := riverine - lacustrine]
wide_eco[, higher_tajimaD := fifelse(tajimaD_diff > 0, "riverine", fifelse(tajimaD_diff < 0, "lacustrine", "equal"))]
setorder(wide_eco, chr_num, start, pair)
contrast_file <- paste0(out_prefix, "_contrast_riverine_minus_lacustrine.tsv")
fwrite(wide_eco, contrast_file, sep = "\t", quote = FALSE, na = "NA")

# ------------------------------------------------------------
# Plot 1: absolute Tajima's D heatmap
# ------------------------------------------------------------
region_levels <- regions[order(chr_num, start), region_label]

heat_dt <- copy(summary_dt)
heat_dt[, region_label := factor(region_label, levels = rev(region_levels))]
heat_dt[, pop_eco := factor(pop_eco, levels = col_order)]

plot_height <- max(8, 2.2 + 0.18 * length(region_levels))

max_abs_taj <- max(abs(heat_dt$mean_tajima), na.rm = TRUE)
if (!is.finite(max_abs_taj) || is.na(max_abs_taj) || max_abs_taj == 0) max_abs_taj <- 1

p_abs_base <- ggplot(heat_dt, aes(x = pop_eco, y = region_label, fill = mean_tajima)) +
  geom_tile(color = "white", linewidth = 0.25) +
  scale_fill_gradient2(
    low = "royalblue3",
    mid = "white",
    high = "firebrick3",
    midpoint = 0,
    limits = c(-max_abs_taj, max_abs_taj),
    na.value = "grey90",
    name = "Povprečni Tajimov D"
  ) +
  scale_x_discrete(labels = pop_eco_labels) +
  labs(
    x = NULL,
    y = "Kandidatna regija",
    title = "Tajimas' D v izbranih kandidatnih regijah BayPass",
    subtitle = paste0("Stolpec Tajimas's D iz thetaStat; okna ", win_tag)
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.text.y = element_text(size = 6.5),
    plot.title = element_text(face = "bold"),
    legend.position = "right"
  )

p_abs <- p_abs_base
if (label_cells) {
  p_abs <- p_abs + geom_text(aes(label = ifelse(is.na(mean_tajima), "", sprintf("%.2f", mean_tajima))), size = 2.0)
}

abs_png <- paste0(out_prefix, "_absolute_tajimaD_heatmap.png")
abs_pdf <- paste0(out_prefix, "_absolute_tajimaD_heatmap.pdf")
abs_notext_png <- paste0(out_prefix, "_absolute_tajimaD_heatmap_no_text.png")
abs_notext_pdf <- paste0(out_prefix, "_absolute_tajimaD_heatmap_no_text.pdf")

ggsave(abs_png, p_abs, width = 10, height = plot_height, dpi = 320)
ggsave(abs_pdf, p_abs, width = 10, height = plot_height)

ggsave(abs_notext_png, p_abs_base, width = 10, height = plot_height, dpi = 320)
ggsave(abs_notext_pdf, p_abs_base, width = 10, height = plot_height)

# ------------------------------------------------------------
# Plot 2: ecotype contrast heatmap
# ------------------------------------------------------------
contrast_dt <- copy(wide_eco)
contrast_dt[, region_label := factor(region_label, levels = rev(region_levels))]
contrast_dt[, pair := factor(pair, levels = tags)]

max_abs_diff <- max(abs(contrast_dt$tajimaD_diff), na.rm = TRUE)
if (!is.finite(max_abs_diff) || is.na(max_abs_diff) || max_abs_diff == 0) max_abs_diff <- 1

p_contrast_base <- ggplot(contrast_dt, aes(x = pair, y = region_label, fill = tajimaD_diff)) +
  geom_tile(color = "white", linewidth = 0.25) +
  scale_fill_gradient2(
    low = "royalblue3",
    mid = "white",
    high = "olivedrab4",
    midpoint = 0,
    limits = c(-max_abs_diff, max_abs_diff),
    na.value = "grey90",
    name = expression(Delta~"Tajimov D")
  ) +
  scale_x_discrete(labels = pair_labels) +
  labs(
    x = NULL,
    y = "Kandidatna regija",
    title = "Kontrast med ekotipoma v Tajima's D v izbranih kandidatnih regijah BayPass",
    subtitle = expression(Delta~"Tajima's D"~"= potočni - jezerski; modra = višji oziroma bolj pozitiven pri jezerskem, zelena = višji oziroma bolj pozitiven pri potočnem")
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 0, hjust = 0.5, face = "bold"),
    axis.text.y = element_text(size = 6.5),
    plot.title = element_text(face = "bold"),
    legend.position = "right"
  )

p_contrast <- p_contrast_base
if (label_cells) {
  p_contrast <- p_contrast + geom_text(aes(label = ifelse(is.na(tajimaD_diff), "", sprintf("%.2f", tajimaD_diff))), size = 2.0)
}

contrast_png <- paste0(out_prefix, "_contrast_heatmap.png")
contrast_pdf <- paste0(out_prefix, "_contrast_heatmap.pdf")
contrast_notext_png <- paste0(out_prefix, "_contrast_heatmap_no_text.png")
contrast_notext_pdf <- paste0(out_prefix, "_contrast_heatmap_no_text.pdf")

ggsave(contrast_png, p_contrast, width = 8, height = plot_height, dpi = 320)
ggsave(contrast_pdf, p_contrast, width = 8, height = plot_height)

ggsave(contrast_notext_png, p_contrast_base, width = 8, height = plot_height, dpi = 320)
ggsave(contrast_notext_pdf, p_contrast_base, width = 8, height = plot_height)

# ------------------------------------------------------------
# Final messages
# ------------------------------------------------------------
message("\nWrote:")
message("  ", summary_file)
message("  ", matrix_file)
message("  ", contrast_file)
message("  ", abs_png)
message("  ", abs_pdf)
message("  ", abs_notext_png)
message("  ", abs_notext_pdf)
message("  ", contrast_png)
message("  ", contrast_pdf)
message("  ", contrast_notext_png)
message("  ", contrast_notext_pdf)
message("\nImportant check:")
message("  Regions used: ", nrow(regions), " from ", regions_file)
message("  Contrast definition: TajimaD riverine - TajimaD lacustrine")


