#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# --------------------------------------------------
# helper: cumulative genome position
# --------------------------------------------------
add_cumpos <- function(dt) {
  # expects columns: chr, pos, C2
  dt[, chr := as.character(chr)]

  # numeric chromosome order from chr01, chr02 ... chr40
  dt[, chr_num := suppressWarnings(as.integer(gsub("^chr", "", chr)))]
  setorder(dt, chr_num, pos)

  chr_sizes <- dt[, .(chr_len = max(pos, na.rm = TRUE)), by = .(chr, chr_num)]
  setorder(chr_sizes, chr_num)
  chr_sizes[, offset := c(0, head(cumsum(as.numeric(chr_len)), -1))]

  dt <- merge(dt, chr_sizes[, .(chr, chr_num, offset)], by = c("chr", "chr_num"), all.x = TRUE)
  dt[, cumpos := pos + offset]

  ticks <- chr_sizes[, .(
    chr,
    chr_num,
    center = offset + chr_len / 2,
    start = offset,
    end = offset + chr_len
  )]

  list(dt = dt, ticks = ticks)
}

# --------------------------------------------------
# input files
# --------------------------------------------------
real_file <- "c2_8pops_run2_summary_contrast.out"
pod_file  <- "c2_8pops_POD_summary_contrast.out"
map_file  <- "baypass_8pops.map"

outdir <- "viz/plots"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# --------------------------------------------------
# read data
# --------------------------------------------------
real.c2 <- fread(real_file)
pod.c2  <- fread(pod_file)

# BayPass map: usually chr and pos, without header
map <- fread(map_file, header = FALSE)

# adapt if map has >2 columns
if (ncol(map) < 2) {
  stop("baypass_8pops.map must contain at least 2 columns: chr and pos")
}

map <- map[, .(chr = as.character(V1), pos = as.integer(V2))]
map[, MRK := .I]

# --------------------------------------------------
# thresholds from your POD
# --------------------------------------------------
thr_999  <- 5.828522
thr_9999 <- 9.54721

# If you want them computed directly from POD every time, uncomment:
thr_999  <- quantile(pod.c2$C2, probs = 0.999,  na.rm = TRUE)
thr_9999 <- quantile(pod.c2$C2, probs = 0.9999, na.rm = TRUE)

# --------------------------------------------------
# merge BayPass results with map
# --------------------------------------------------
real.c2[, MRK := as.integer(MRK)]
pod.c2[, MRK := as.integer(MRK)]

real.c2 <- merge(real.c2, map, by = "MRK", all.x = TRUE)
pod.c2  <- merge(pod.c2,  map, by = "MRK", all.x = TRUE)

# clean missing coordinates if any
real.c2 <- real.c2[!is.na(chr) & !is.na(pos)]
pod.c2  <- pod.c2[!is.na(chr) & !is.na(pos)]

# flags
real.c2[, is_hit_999  := C2 >= thr_999]
real.c2[, is_hit_9999 := C2 >= thr_9999]

# empirical p-values from POD
pod_vals <- sort(pod.c2$C2[!is.na(pod.c2$C2)])
n_pod <- length(pod_vals)

real.c2[, emp_p := (n_pod - findInterval(C2, pod_vals) + 1) / (n_pod + 1)]
real.c2[, q_bh := p.adjust(emp_p, method = "BH")]

# --------------------------------------------------
# cumulative positions
# --------------------------------------------------
g <- add_cumpos(real.c2)
dtc <- g$dt
ticks <- g$ticks

# alternating chromosome bands
dtc[, chr_band := ifelse(chr_num %% 2 == 0, "even", "odd")]

# --------------------------------------------------
# Manhattan plot
# --------------------------------------------------
p_man <- ggplot(dtc, aes(x = cumpos, y = C2)) +
  geom_point(aes(color = chr_band), size = 0.22, alpha = 0.7) +

  # 99% hits in orange
 geom_point(
    data = dtc[is_hit_999 == TRUE],
   color = "orange2", size = 0.28, alpha = 0.85
  ) +

  # 99.9% hits in red
  geom_point(
    data = dtc[is_hit_9999 == TRUE],
    color = "red3", size = 0.35, alpha = 0.95
  ) +

  geom_hline(yintercept = thr_999,  linetype = "dashed", linewidth = 0.4) +
  geom_hline(yintercept = thr_9999, linetype = "dotted", linewidth = 0.4) +

  scale_x_continuous(breaks = ticks$center, labels = ticks$chr) +
  scale_color_manual(values = c(odd = "black", even = "grey60"), guide = "none") +

  labs(
    x = "Chromosome",
    y = "C2",
    title = "BayPass C2 Manhattan plot (8 populations)",
    subtitle = paste0(
      "POD thresholds: 99,9% = ", round(thr_999, 3),
      " ; 99.99% = ", round(thr_9999, 3)
    )
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)
  )

ggsave(file.path(outdir, "manhattan_C2_8pops_POD_ultrawide.pdf"), p_man, width = 20, height = 4)
ggsave(file.path(outdir, "manhattan_C2_8pops_POD_ultrawide.png"), p_man, width = 20, height = 4, dpi = 300)

# --------------------------------------------------
# Density plot: real vs POD
# --------------------------------------------------
dens_dt <- data.table(
  C2 = c(real.c2$C2, pod.c2$C2),
  set = c(
    rep("Real data", length(real.c2$C2)),
    rep("POD neutral", length(pod.c2$C2))
  )
)

p_dens <- ggplot(dens_dt, aes(x = C2, group = set, linetype = set)) +
  geom_density(linewidth = 0.8) +
  geom_vline(xintercept = thr_999,  linetype = "dashed") +
  geom_vline(xintercept = thr_9999, linetype = "dotted") +
  labs(
    x = "C2",
    y = "Density",
    title = "Distribution of C2 values: real data vs POD",
    subtitle = paste0(
      "POD thresholds: 99.9% = ", round(thr_999, 3),
      " ; 99.99% = ", round(thr_9999, 3)
    )
  ) +
  theme_bw(base_size = 12)

ggsave(file.path(outdir, "density_C2_real_vs_POD_8pops_wide.pdf"), p_dens, width = 12, height = 4)
ggsave(file.path(outdir, "density_C2_real_vs_POD_8pops_wide.png"), p_dens, width = 12, height = 4, dpi = 300)

# --------------------------------------------------
# save hit tables
# --------------------------------------------------
hits_999  <- real.c2[C2 >= thr_999]
hits_9999 <- real.c2[C2 >= thr_9999]

fwrite(hits_999,  "c2_8pops_POD_hits_999.tsv",  sep = "\t")
fwrite(hits_9999, "c2_8pops_POD_hits_9999.tsv", sep = "\t")

# top empirical hits
top_emp <- real.c2[order(q_bh, emp_p, -C2)]
fwrite(top_emp[1:1000], "c2_8pops_top1000_empirical.tsv", sep = "\t")

# summary
summary_dt <- data.table(
  model = "8 pops",
  n_real_snps = nrow(real.c2),
  n_pod_snps = nrow(pod.c2),
  thr_999 = thr_999,
  thr_9999 = thr_9999,
  hits_999 = nrow(hits_999),
  hits_9999 = nrow(hits_9999),
  min_emp_p = min(real.c2$emp_p, na.rm = TRUE),
  min_q_bh = min(real.c2$q_bh, na.rm = TRUE)
)

fwrite(summary_dt, "c2_8pops_POD_summary.tsv", sep = "\t")

cat("[OK] Manhattan + density plots written to", outdir, "\n")
cat("[OK] Hit tables written:\n")
cat("     c2_8pops_POD_hits_999.tsv\n")
cat("     c2_8pops_POD_hits_9999.tsv\n")
cat("     c2_8pops_top1000_empirical.tsv\n")
cat("     c2_8pops_POD_summary.tsv\n")