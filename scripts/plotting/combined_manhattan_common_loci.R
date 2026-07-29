#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

# =========================================================
# INPUTS
# =========================================================

real_file <- "/data1/home/gasperr/baypass_public/Analysis/FINAL_dataset_complete/Allsnps/c2_8pops_run2_summary_contrast.out"
pod_file  <- "/data1/home/gasperr/baypass_public/Analysis/FINAL_dataset_complete/Allsnps/c2_8pops_POD_summary_contrast.out"
map_file  <- "/data1/home/gasperr/baypass_public/Analysis/FINAL_dataset_complete/Allsnps/baypass_8pops.map"

pcangsd_file <- "/data1/home/gasperr/Pcangsd_selection/pairs_complete/Common_between_bld_boh_swe_swz/common.mapped.tsv"

loci_file <- "/data1/home/gasperr/Intersect_BayPass_PCAngsd/All_SNPs/candidate_loci_summary.tsv"

out_prefix <- "/data1/home/gasperr/Intersect_BayPass_PCAngsd/All_SNPs/combined_manhattan_common_loci"

# Width of blue highlighted locus band around best_snp
highlight_flank <- 50000

# cap Fisher plot to avoid very tall points dominating
fisher_ymax <- 15

# =========================================================
# HELPERS
# =========================================================

std_chr <- function(x) {
  x <- as.character(x)
  x <- gsub("^[cC][hH][rR]", "", x)
  x <- gsub("^0+", "", x)
  x[x == ""] <- NA_character_
  n <- suppressWarnings(as.integer(x))
  ifelse(is.na(n), NA_character_, sprintf("chr%02d", n))
}

coerce_chrnum <- function(x) {
  x <- std_chr(x)
  suppressWarnings(as.integer(sub("^chr", "", x)))
}

add_cumpos_subset <- function(dt, chr_col = "chr", pos_col = "pos") {
  dt <- copy(dt)
  dt[, chr := std_chr(get(chr_col))]
  dt[, pos := as.numeric(get(pos_col))]
  dt[, chr_num := coerce_chrnum(chr)]
  dt <- dt[!is.na(chr_num) & !is.na(pos)]
  setorder(dt, chr_num, pos)

  chr_info <- dt[, .(chr_len = max(pos, na.rm = TRUE)), by = .(chr, chr_num)]
  setorder(chr_info, chr_num)
  chr_info[, chr_len := as.numeric(chr_len)]
  chr_info[, offset := c(0, head(cumsum(chr_len), -1))]
  chr_info[, center := offset + chr_len / 2]

  dt <- merge(
    dt,
    chr_info[, .(chr, chr_num, offset)],
    by = c("chr", "chr_num"),
    all.x = TRUE
  )

  dt[, cumpos := pos + offset]

  list(dt = dt, chr_info = chr_info)
}

prepare_loci_for_subset <- function(loci, dt_subset, flank = 50000) {
  offs <- dt_subset[, .(
    offset = min(cumpos) - min(pos)
  ), by = chr]

  x <- merge(copy(loci), offs, by = "chr", all.x = FALSE)

  x[, xmin := pmax(0, best_snp - flank) + offset]
  x[, xmax := (best_snp + flank) + offset]

  x
}

# =========================================================
# READ LOCI
# =========================================================

loci <- fread(loci_file)
loci[, chr := std_chr(chr)]
loci[, chr_num := coerce_chrnum(chr)]
loci[, best_snp := as.numeric(best_snp)]
loci <- loci[!is.na(chr_num) & !is.na(best_snp)]

# =========================================================
# BAYPASS DATA
# =========================================================

real.c2 <- fread(real_file)
pod.c2  <- fread(pod_file)
map     <- fread(map_file, header = FALSE)

if (ncol(map) < 2) {
  stop("map_file must contain at least 2 columns: chr and pos")
}

map <- map[, .(
  chr = std_chr(V1),
  pos = as.integer(V2)
)]
map[, MRK := .I]

real.c2[, MRK := as.integer(MRK)]
pod.c2[, MRK := as.integer(MRK)]

real.c2 <- merge(real.c2, map, by = "MRK", all.x = TRUE)
pod.c2  <- merge(pod.c2,  map, by = "MRK", all.x = TRUE)

real.c2 <- real.c2[!is.na(chr) & !is.na(pos)]
pod.c2  <- pod.c2[!is.na(chr) & !is.na(pos)]

real.c2[, chr := std_chr(chr)]
pod.c2[,  chr := std_chr(chr)]

real.c2[, chr_num := coerce_chrnum(chr)]
pod.c2[,  chr_num := coerce_chrnum(chr)]

thr_999  <- quantile(pod.c2$C2, probs = 0.999,  na.rm = TRUE)
thr_9999 <- quantile(pod.c2$C2, probs = 0.9999, na.rm = TRUE)

real.c2[, is_hit_999  := C2 >= thr_999]
real.c2[, is_hit_9999 := C2 >= thr_9999]

# =========================================================
# PCAngsd DATA
# =========================================================

fdt <- fread(pcangsd_file)

req <- c("chr", "pos", "bld_minP", "boh_minP", "swe_minP", "swz_minP")
if (!all(req %in% names(fdt))) {
  stop("common.mapped.tsv must contain: ", paste(req, collapse = ", "))
}

fdt[, chr := std_chr(chr)]
fdt[, chr_num := coerce_chrnum(chr)]
fdt[, pos := as.numeric(pos)]
fdt <- fdt[!is.na(chr_num) & !is.na(pos)]

# Fisher combined p-value across the four pairwise scans
fdt[, fisher_x2 := -2 * (
  log(pmax(as.numeric(bld_minP), 1e-300)) +
  log(pmax(as.numeric(boh_minP), 1e-300)) +
  log(pmax(as.numeric(swe_minP), 1e-300)) +
  log(pmax(as.numeric(swz_minP), 1e-300))
)]

fdt[, fisher_p := pchisq(fisher_x2, df = 8, lower.tail = FALSE)]
fdt[, score := -log10(pmax(fisher_p, 1e-300))]
fdt[, score_cap := pmin(score, fisher_ymax)]
fdt[, chr_parity := chr_num %% 2]

# =========================================================
# SUBSETS
# =========================================================

bay_top <- real.c2[chr_num >= 1  & chr_num <= 20]
bay_bot <- real.c2[chr_num >= 21 & chr_num <= 40]

f_top <- fdt[chr_num >= 1  & chr_num <= 20]
f_bot <- fdt[chr_num >= 21 & chr_num <= 40]

# cumulative positions
g_bay_top <- add_cumpos_subset(bay_top)
g_bay_bot <- add_cumpos_subset(bay_bot)
g_f_top   <- add_cumpos_subset(f_top)
g_f_bot   <- add_cumpos_subset(f_bot)

bay_top_x <- g_bay_top$dt
bay_bot_x <- g_bay_bot$dt
f_top_x   <- g_f_top$dt
f_bot_x   <- g_f_bot$dt

# loci as visible bands
loci_bay_top <- prepare_loci_for_subset(
  loci[chr_num >= 1 & chr_num <= 20],
  bay_top_x,
  flank = highlight_flank
)

loci_bay_bot <- prepare_loci_for_subset(
  loci[chr_num >= 21 & chr_num <= 40],
  bay_bot_x,
  flank = highlight_flank
)

loci_f_top <- prepare_loci_for_subset(
  loci[chr_num >= 1 & chr_num <= 20],
  f_top_x,
  flank = highlight_flank
)

loci_f_bot <- prepare_loci_for_subset(
  loci[chr_num >= 21 & chr_num <= 40],
  f_bot_x,
  flank = highlight_flank
)

# debug prints
cat("Unique chr in loci:\n")
print(head(unique(loci$chr), 10))

cat("Unique chr in BayPass:\n")
print(head(unique(real.c2$chr), 10))

cat("Unique chr in PCAngsd:\n")
print(head(unique(fdt$chr), 10))

cat("Rows in loci_bay_top:", nrow(loci_bay_top), "\n")
cat("Rows in loci_bay_bot:", nrow(loci_bay_bot), "\n")
cat("Rows in loci_f_top:", nrow(loci_f_top), "\n")
cat("Rows in loci_f_bot:", nrow(loci_f_bot), "\n")

# =========================================================
# PLOTTING FUNCTIONS
# =========================================================

plot_baypass_row <- function(dt, chr_info, loci_sub, title = NULL, subtitle = NULL, show_x = TRUE) {
  dt <- copy(dt)
  dt[, chr_band := ifelse(chr_num %% 2 == 0, "even", "odd")]

  p <- ggplot(dt, aes(x = cumpos, y = C2)) +
    geom_rect(
      data = loci_sub,
      aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
      inherit.aes = FALSE,
      fill = "dodgerblue3",
      alpha = 1
    ) +
    geom_point(aes(color = chr_band), size = 0.22, alpha = 0.70) +
    geom_point(
      data = dt[is_hit_999 == TRUE],
      color = "orange2", size = 0.28, alpha = 0.90
    ) +
    geom_point(
      data = dt[is_hit_9999 == TRUE],
      color = "red3", size = 0.35, alpha = 0.95
    ) +
    geom_hline(yintercept = thr_999,  linetype = "dashed", linewidth = 0.4) +
    geom_hline(yintercept = thr_9999, linetype = "dotted", linewidth = 0.4) +
    scale_x_continuous(
      breaks = chr_info$center,
      labels = chr_info$chr,
      expand = expansion(mult = c(0.002, 0.002))
    ) +
    scale_color_manual(values = c(odd = "black", even = "grey60"), guide = "none") +
    labs(
      x = "Chromosome",
      y = "BayPass C2",
      title = title,
      subtitle = subtitle
    ) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
      plot.title = element_text(face = "bold")
    )

  if (!show_x) {
    p <- p + theme(
      axis.title.x = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank()
    )
  }

  p
}

plot_fisher_row <- function(dt, chr_info, loci_sub, title = NULL, subtitle = NULL, show_x = TRUE) {
  p <- ggplot(dt, aes(x = cumpos, y = score_cap)) +
    geom_rect(
      data = loci_sub,
      aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
      inherit.aes = FALSE,
      fill = "dodgerblue3",
      alpha = 0.35
    ) +
    geom_point(
      aes(color = factor(chr_parity)),
      size = 0.6, alpha = 0.75
    ) +
    scale_x_continuous(
      breaks = chr_info$center,
      labels = chr_info$chr,
      expand = expansion(mult = c(0.002, 0.002))
    ) +
    scale_y_continuous(
      limits = c(0, fisher_ymax),
      expand = expansion(mult = c(0, 0.02))
    ) +
    scale_color_manual(values = c("0" = "grey60", "1" = "black"), guide = "none") +
    labs(
      x = "Chromosome",
      y = expression(-log[10](Fisher~p)),
      title = title,
      subtitle = subtitle
    ) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank(),
      panel.grid.minor.y = element_blank(),
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
      plot.title = element_text(face = "bold")
    )

  if (!show_x) {
    p <- p + theme(
      axis.title.x = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank()
    )
  }

  p
}

# =========================================================
# BUILD PANELS
# =========================================================

p1 <- plot_baypass_row(
  bay_top_x,
  g_bay_top$chr_info,
  loci_bay_top,
  title = "BayPass C2 Manhattan plot",
  subtitle = paste0(
    "Common candidate loci highlighted; POD thresholds: 99.9% = ",
    round(thr_999, 3), " ; 99.99% = ", round(thr_9999, 3)
  ),
  show_x = FALSE
)

p2 <- plot_baypass_row(
  bay_bot_x,
  g_bay_bot$chr_info,
  loci_bay_bot,
  title = NULL,
  subtitle = NULL,
  show_x = FALSE
)

p3 <- plot_fisher_row(
  f_top_x,
  g_f_top$chr_info,
  loci_f_top,
  title = "PCAngsd Fisher Manhattan plot",
  subtitle = "Common candidate loci highlighted",
  show_x = FALSE
)

p4 <- plot_fisher_row(
  f_bot_x,
  g_f_bot$chr_info,
  loci_f_bot,
  title = NULL,
  subtitle = NULL,
  show_x = TRUE
)

p_final <- p1 / p2 / p3 / p4 + plot_layout(heights = c(1, 1, 1, 1))

# =========================================================
# SAVE
# =========================================================

ggsave(
  paste0(out_prefix, ".png"),
  p_final,
  width = 20,
  height = 13,
  dpi = 300
)

ggsave(
  paste0(out_prefix, ".pdf"),
  p_final,
  width = 20,
  height = 13
)

cat("Wrote:\n")
cat(paste0(out_prefix, ".png\n"))
cat(paste0(out_prefix, ".pdf\n"))