#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

# --------------------------------------------------
# helper: cumulative positions within a subset of chromosomes
# --------------------------------------------------
add_cumpos_subset <- function(dt) {
  dt <- copy(dt)
  dt[, chr := as.character(chr)]
  dt[, chr_num := suppressWarnings(as.integer(gsub("^chr", "", chr)))]
  dt <- dt[!is.na(chr_num)]
  setorder(dt, chr_num, pos)

  chr_sizes <- dt[, .(chr_len = max(pos, na.rm = TRUE)), by = .(chr, chr_num)]
  setorder(chr_sizes, chr_num)
  chr_sizes[, offset := c(0, head(cumsum(as.numeric(chr_len)), -1))]

  dt <- merge(dt, chr_sizes[, .(chr, chr_num, offset)], by = c("chr", "chr_num"), all.x = TRUE)
  dt[, cumpos := pos + offset]

  ticks <- chr_sizes[, .(
    chr,
    chr_num,
    center = offset + chr_len / 2
  )]

  list(dt = dt, ticks = ticks, chr_sizes = chr_sizes)
}

# --------------------------------------------------
# plotting function for one row of chromosomes
# --------------------------------------------------
make_manhattan_row <- function(dt, strong_regions, thr_999, thr_9999,
                               title = NULL, subtitle = NULL) {

  g <- add_cumpos_subset(dt)
  dtx <- g$dt
  ticks <- g$ticks
  chr_sizes <- g$chr_sizes

  dtx[, chr_band := ifelse(chr_num %% 2 == 0, "even", "odd")]

  # prepare strong regions for this subset
  reg <- copy(strong_regions)
  reg <- reg[chr %in% dtx$chr]

  if (nrow(reg) > 0) {
    reg <- merge(reg, chr_sizes[, .(chr, chr_num, offset)], by = c("chr", "chr_num"), all.x = TRUE)
    reg[, xmin := start + offset]
    reg[, xmax := end   + offset]
  }

  ggplot(dtx, aes(x = cumpos, y = C2)) +

    # translucent strong regions
    geom_vline(
      data = reg,
      aes(xintercept = (xmin + xmax) / 2),
      color = "dodgerblue3",
      linewidth = 1,
      alpha = 1
    ) +

    # all SNPs
    geom_point(aes(color = chr_band), size = 0.22, alpha = 0.7) +

    # 99.9% hits
    geom_point(
      data = dtx[is_hit_999 == TRUE],
      color = "orange2", size = 0.28, alpha = 0.9
    ) +

    # 99.99% hits
    geom_point(
      data = dtx[is_hit_9999 == TRUE],
      color = "red3", size = 0.35, alpha = 0.95
    ) +

    geom_hline(yintercept = thr_999,  linetype = "dashed", linewidth = 0.4) +
    geom_hline(yintercept = thr_9999, linetype = "dotted", linewidth = 0.4) +

    scale_x_continuous(
      breaks = ticks$center,
      labels = ticks$chr,
      expand = expansion(mult = c(0.002, 0.002))
    ) +
    scale_color_manual(values = c(odd = "black", even = "grey60"), guide = "none") +

    labs(
      x = "Kromosom",
      y = "C2",
      title = title,
      subtitle = subtitle
    ) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)
    )
}

# --------------------------------------------------
# input files
# --------------------------------------------------
real_file   <- "c2_8pops_run2_summary_contrast.out"
pod_file    <- "c2_8pops_POD_summary_contrast.out"
map_file    <- "baypass_8pops.map"
strong_file <- "viz/clusters/baypass_hits_9999_clustered_strong_n15.tsv"

outdir <- "viz/plots"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# --------------------------------------------------
# read data
# --------------------------------------------------
real.c2 <- fread(real_file)
pod.c2  <- fread(pod_file)
map     <- fread(map_file, header = FALSE)
strong  <- fread(strong_file)

if (ncol(map) < 2) {
  stop("Datoteka baypass_8pops.map mora vsebovati vsaj 2 stolpca: chr in pos")
}

map <- map[, .(chr = as.character(V1), pos = as.integer(V2))]
map[, MRK := .I]

# --------------------------------------------------
# merge
# --------------------------------------------------
real.c2[, MRK := as.integer(MRK)]
pod.c2[,  MRK := as.integer(MRK)]

real.c2 <- merge(real.c2, map, by = "MRK", all.x = TRUE)
pod.c2  <- merge(pod.c2,  map, by = "MRK", all.x = TRUE)

real.c2 <- real.c2[!is.na(chr) & !is.na(pos)]
pod.c2  <- pod.c2[!is.na(chr) & !is.na(pos)]

real.c2[, chr_num := suppressWarnings(as.integer(gsub("^chr", "", chr)))]
pod.c2[,  chr_num := suppressWarnings(as.integer(gsub("^chr", "", chr)))]

# --------------------------------------------------
# thresholds from POD
# --------------------------------------------------
thr_999  <- quantile(pod.c2$C2, probs = 0.999,  na.rm = TRUE)
thr_9999 <- quantile(pod.c2$C2, probs = 0.9999, na.rm = TRUE)

# --------------------------------------------------
# flags
# --------------------------------------------------
real.c2[, is_hit_999  := C2 >= thr_999]
real.c2[, is_hit_9999 := C2 >= thr_9999]

# --------------------------------------------------
# strong regions are already summarized in strong_file
# --------------------------------------------------
if (!all(c("cluster_label", "chr", "chr_num", "start", "end", "n_snps", "max_C2") %in% names(strong))) {
  stop("Datoteka strong_file mora vsebovati: cluster_label, chr, chr_num, start, end, n_snps, max_C2")
}

strong[, chr := as.character(chr)]

# safer chr_num handling only if needed
if (!"chr_num" %in% names(strong) || all(is.na(strong$chr_num))) {
  strong[, chr_num := suppressWarnings(as.integer(gsub("^chr", "", chr)))]
}

strong_regions <- unique(
  strong[, .(cluster_label, chr, chr_num, start, end, n_snps, max_C2)]
)

setorder(strong_regions, chr_num, start)

# optional padding so narrow regions are easier to see
pad_bp <- 50000L
strong_regions[, start := pmax(1L, as.integer(start) - pad_bp)]
strong_regions[, end   := as.integer(end) + pad_bp]

# --------------------------------------------------
# split rows
# --------------------------------------------------
top_dt  <- real.c2[chr_num >= 1  & chr_num <= 20]
bot_dt  <- real.c2[chr_num >= 21 & chr_num <= 40]

top_reg <- strong_regions[chr_num >= 1  & chr_num <= 20]
bot_reg <- strong_regions[chr_num >= 21 & chr_num <= 40]

# --------------------------------------------------
# make plots
# --------------------------------------------------
main_title <- "Manhattan diagram BAYPASS analize (8 populacij)"
main_subtitle <- paste0(
  "Kandidatne regije so označene modro (POD 99,99 %; n_snps ≥ 5). ",
  "Prag POD: 99,9 % = ", format(round(thr_999, 3), decimal.mark = ","),
  "; 99,99 % = ", format(round(thr_9999, 3), decimal.mark = ",")
)

p_top <- make_manhattan_row(
  top_dt,
  strong_regions = top_reg,
  thr_999 = thr_999,
  thr_9999 = thr_9999,
  title = main_title,
  subtitle = main_subtitle
)

p_bot <- make_manhattan_row(
  bot_dt,
  strong_regions = bot_reg,
  thr_999 = thr_999,
  thr_9999 = thr_9999,
  title = NULL,
  subtitle = NULL
)

p_final <- p_top / p_bot + plot_layout(heights = c(1, 1))

# --------------------------------------------------
# save
# --------------------------------------------------
ggsave(
  file.path(outdir, "manhattan_C2_8pops_POD_2rows_strong_regions.pdf"),
  p_final, width = 20, height = 7
)

ggsave(
  file.path(outdir, "manhattan_C2_8pops_POD_2rows_strong_regions.png"),
  p_final, width = 20, height = 7, dpi = 300
)

# also write region summary used for plotting
fwrite(
  strong_regions,
  file.path(outdir, "manhattan_C2_8pops_strong_regions_used.tsv"),
  sep = "\t"
)

cat("[OK] Graf je shranjen v:\n")
cat("     ", file.path(outdir, "manhattan_C2_8pops_POD_2rows_strong_regions.pdf"), "\n")
cat("     ", file.path(outdir, "manhattan_C2_8pops_POD_2rows_strong_regions.png"), "\n")
cat("[OK] Preglednica regij je shranjena v:\n")
cat("     ", file.path(outdir, "manhattan_C2_8pops_strong_regions_used.tsv"), "\n")
