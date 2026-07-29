#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

# =========================================================
# INPUTS
# =========================================================
real_file    <- "c2_8pops_run2_summary_contrast.out"
pod_file     <- "c2_8pops_POD_summary_contrast.out"
map_file     <- "baypass_8pops.map"
regions_file <- "viz/clusters/baypass_clusters_9999_min15snps.tsv"
genes_file   <- "viz/clusters/baypass_8_regions_biomart_mart_export.txt"

outdir <- "viz/plots"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# zoom padding around each selected region
pad_bp <- 300000L

# =========================================================
# READ BAYPASS DATA
# =========================================================
real.c2 <- fread(real_file)
pod.c2  <- fread(pod_file)
map     <- fread(map_file, header = FALSE)

if (ncol(map) < 2) {
  stop("Datoteka baypass_8pops.map mora vsebovati vsaj 2 stolpca: chr in pos")
}

map <- map[, .(chr = as.character(V1), pos = as.integer(V2))]
map[, MRK := .I]

real.c2[, MRK := as.integer(MRK)]
pod.c2[,  MRK := as.integer(MRK)]

real.c2 <- merge(real.c2, map, by = "MRK", all.x = TRUE)
pod.c2  <- merge(pod.c2,  map, by = "MRK", all.x = TRUE)

real.c2 <- real.c2[!is.na(chr) & !is.na(pos)]
pod.c2  <- pod.c2[!is.na(chr) & !is.na(pos)]

real.c2[, chr_num := suppressWarnings(as.integer(sub("^chr", "", chr)))]
pod.c2[,  chr_num := suppressWarnings(as.integer(sub("^chr", "", chr)))]

# =========================================================
# POD THRESHOLDS
# =========================================================
thr_999  <- quantile(pod.c2$C2, probs = 0.999,  na.rm = TRUE)
thr_9999 <- quantile(pod.c2$C2, probs = 0.9999, na.rm = TRUE)

real.c2[, is_hit_999  := C2 >= thr_999]
real.c2[, is_hit_9999 := C2 >= thr_9999]

# =========================================================
# READ REGIONS
# =========================================================
regions <- fread(regions_file)

needed_cols <- c("cluster_label", "chr", "chr_num", "start", "end", "n_snps", "max_C2")
if (!all(needed_cols %in% names(regions))) {
  stop("Datoteka regions_file mora vsebovati: ", paste(needed_cols, collapse = ", "))
}

regions[, chr := as.character(chr)]
regions[, chr_num := as.integer(chr_num)]
regions[, start := as.integer(start)]
regions[, end   := as.integer(end)]

# The dissertation presents the eight candidate regions containing more than
# 50 SNPs above the 99.99% POD threshold.
regions <- regions[n_snps > 50]
setorder(regions, -n_snps, -max_C2)
regions <- head(regions, 8L)

# keep order by descending n_snps, then max_C2
setorder(regions, -n_snps, -max_C2)
regions[, region_order := .I]

cat("[INFO] Število naloženih regij:", nrow(regions), "\n")
print(regions[, .(cluster_label, chr, start, end, n_snps, max_C2)])

# =========================================================
# READ BIOMART GENE EXPORT
# =========================================================
genes <- fread(genes_file, sep = "\t", header = TRUE, fill = TRUE)

# standardize column names
setnames(
  genes,
  old = names(genes),
  new = gsub("\\s+", "_", trimws(names(genes)))
)

# expected columns after cleanup:
# Gene_stable_ID
# Gene_name
# Gene_start_(bp)
# Gene_end_(bp)
# Strand
# Chromosome/scaffold_name

req_gene_cols <- c(
  "Gene_stable_ID",
  "Gene_name",
  "Gene_start_(bp)",
  "Gene_end_(bp)",
  "Strand",
  "Chromosome/scaffold_name"
)

if (!all(req_gene_cols %in% names(genes))) {
  stop(
    "Datoteka genes_file mora po branju vsebovati naslednje stolpce:\n",
    paste(req_gene_cols, collapse = ", "), "\n",
    "Najdeni stolpci:\n",
    paste(names(genes), collapse = ", ")
  )
}

genes <- genes[
  !is.na(Gene_name) &
  Gene_name != "" &
  !grepl("^ENS", Gene_name)
]

genes <- genes[, .(
  gene_id    = as.character(Gene_stable_ID),
  gene_name  = as.character(Gene_name),
  gene_start = as.integer(`Gene_start_(bp)`),
  gene_end   = as.integer(`Gene_end_(bp)`),
  strand     = as.integer(Strand),
  chr_num    = as.integer(`Chromosome/scaffold_name`)
)]

genes[, chr := paste0("chr", sprintf("%02d", chr_num))]
genes[is.na(gene_name) | trimws(gene_name) == "", gene_name := gene_id]

genes <- genes[!is.na(chr_num) & !is.na(gene_start) & !is.na(gene_end)]

cat("[INFO] Število naloženih genov:", nrow(genes), "\n")

# =========================================================
# PLOTTING FUNCTIONS
# =========================================================
plot_gene_track <- function(gdt, x_min, x_max) {
  if (nrow(gdt) == 0) {
    return(
      ggplot() +
        annotate(
          "text",
          x = (x_min + x_max) / 2,
          y = 1,
          label = "V prikazanem območju ni poimenovanih genov",
          size = 2.7,
          colour = "grey40"
        ) +
        scale_x_continuous(
          limits = c(x_min, x_max),
          expand = c(0, 0),
          labels = function(x) format(x, big.mark = ".", scientific = FALSE)
        ) +
        scale_y_continuous(limits = c(0.5, 1.5), breaks = NULL) +
        labs(x = "Genomski položaj (bp)", y = NULL) +
        theme_bw(base_size = 9) +
        theme(
          panel.grid = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank(),
          panel.border = element_blank(),
          axis.text.x = element_text(size = 7),
          plot.margin = margin(0, 5.5, 5.5, 5.5)
        )
    )
  }

  gdt <- copy(gdt)
  gdt <- gdt[order(gene_start, gene_end)]

  # clip to plotting window
  gdt[, plot_start := pmax(gene_start, x_min)]
  gdt[, plot_end   := pmin(gene_end, x_max)]
  gdt[, label_x := (plot_start + plot_end) / 2]

  # Approximate the horizontal space occupied by each label. This lets the
  # track assignment account for long gene names as well as gene bodies.
  window_width <- x_max - x_min
  gdt[, label_half_width := pmax(30000, nchar(gene_name) * 0.0035 * window_width)]
  gdt[, occupied_start := pmax(x_min, pmin(plot_start, label_x - label_half_width))]
  gdt[, occupied_end   := pmin(x_max, pmax(plot_end, label_x + label_half_width))]
  setorder(gdt, occupied_start, occupied_end)

  # --------------------------------------------------
  # assign genes to non-overlapping tracks
  # --------------------------------------------------
  track_ends <- numeric()
  track_y <- integer(nrow(gdt))

  for (i in seq_len(nrow(gdt))) {
    placed <- FALSE
    for (tr in seq_along(track_ends)) {
      # small buffer between labels/genes
      if (gdt$occupied_start[i] > track_ends[tr] + 15000) {
        track_y[i] <- tr
        track_ends[tr] <- gdt$occupied_end[i]
        placed <- TRUE
        break
      }
    }
    if (!placed) {
      track_ends <- c(track_ends, gdt$occupied_end[i])
      track_y[i] <- length(track_ends)
    }
  }

  gdt[, track_y := track_y]

  n_tracks <- max(gdt$track_y)

  ggplot(gdt) +
    # baseline track for each row
    geom_segment(
      data = data.table(
        y = seq_len(n_tracks),
        x = x_min,
        xend = x_max
      ),
      aes(x = x, xend = xend, y = y, yend = y),
      inherit.aes = FALSE,
      linewidth = 0.25,
      color = "grey80"
    ) +
    # gene bodies
    geom_segment(
      aes(x = plot_start, xend = plot_end, y = track_y, yend = track_y),
      linewidth = 1.5,
      color = "turquoise4"
    ) +
    # strand direction marker
    geom_point(
      aes(
        x = ifelse(strand == 1, plot_end, plot_start),
        y = track_y
      ),
      shape = ifelse(gdt$strand == 1, 62, 60),
      size = 3,
      color = "turquoise4"
    ) +
    # connector from gene body to label
    geom_segment(
      aes(
        x = label_x,
        xend = label_x,
        y = track_y,
        yend = track_y + 0.22
      ),
      linewidth = 0.25,
      color = "grey50"
    ) +
    # labels
    geom_text(
      aes(x = label_x, y = track_y + 0.33, label = gene_name),
      size = 2.4,
      fontface = "italic",
      color = "turquoise4"
    ) +
    scale_x_continuous(
      limits = c(x_min, x_max),
      expand = c(0, 0),
      labels = function(x) format(x, big.mark = ".", scientific = FALSE)
    ) +
    scale_y_continuous(
      limits = c(0.5, n_tracks + 0.8),
      breaks = NULL
    ) +
    labs(x = "Genomski položaj (bp)", y = NULL) +
    theme_bw(base_size = 9) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(size = 7),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      panel.border = element_blank(),
      plot.margin = margin(0, 5.5, 5.5, 5.5)
    )
}

plot_region_with_genes <- function(region_row, dt, genes, thr_999, thr_9999, pad_bp = 300000L) {
  chr_i   <- region_row$chr
  chrn_i  <- region_row$chr_num
  start_i <- as.integer(region_row$start)
  end_i   <- as.integer(region_row$end)
  lab_i   <- region_row$cluster_label
  nsnp_i  <- as.integer(region_row$n_snps)
  max_i   <- as.numeric(region_row$max_C2)

  x_min <- max(1L, start_i - pad_bp)
  x_max <- end_i + pad_bp

  sub <- dt[chr == chr_i & pos >= x_min & pos <= x_max]
  if (nrow(sub) == 0) return(NULL)

  sub[, point_class := fifelse(is_hit_9999, "9999",
                        fifelse(is_hit_999, "999", "bg"))]

  gene_sub <- genes[
    chr_num == chrn_i &
    gene_end >= x_min &
    gene_start <= x_max
  ]

  p_top <- ggplot(sub, aes(x = pos, y = C2)) +
    geom_rect(
      data = data.table(xmin = start_i, xmax = end_i, ymin = -Inf, ymax = Inf),
      aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = "selected"),
      inherit.aes = FALSE,
      alpha = 0.18
    ) +
    geom_point(
      data = sub[point_class == "bg"],
      aes(color = "bg"), size = 0.65, alpha = 0.65
    ) +
    geom_point(
      data = sub[point_class == "999"],
      aes(color = "999"), size = 0.95, alpha = 0.9
    ) +
    geom_point(
      data = sub[point_class == "9999"],
      aes(color = "9999"), size = 1.15, alpha = 0.95
    ) +
    geom_hline(yintercept = thr_999,  linetype = "dashed", linewidth = 0.35) +
    geom_hline(yintercept = thr_9999, linetype = "dotted", linewidth = 0.35) +
    scale_x_continuous(
      limits = c(x_min, x_max),
      labels = function(x) format(x, big.mark = ".", scientific = FALSE)
    ) +
    scale_color_manual(
      name = "Razred SNP-jev",
      breaks = c("bg", "999", "9999"),
      values = c("bg" = "black", "999" = "orange2", "9999" = "red3"),
      labels = c("Drugi SNP-ji", "≥ 99,9 % POD", "≥ 99,99 % POD")
    ) +
    scale_fill_manual(
      name = NULL,
      values = c("selected" = "dodgerblue3"),
      labels = c("Izbrana kandidatna regija")
    ) +
    labs(
      x = NULL,
      y = "C2",
      title = paste0(lab_i, " | kromosom ", chrn_i),
      subtitle = paste0(
        format(start_i, big.mark = "."), "–",
        format(end_i, big.mark = "."), " | n = ", nsnp_i,
        " | najv. C2 = ", format(round(max_i, 2), decimal.mark = ",")
      )
    ) +
    theme_bw(base_size = 10) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      plot.title = element_text(face = "bold", size = 10),
      plot.subtitle = element_text(size = 8),
      plot.margin = margin(5.5, 5.5, 0, 5.5)
    )

  p_gene <- plot_gene_track(gene_sub, x_min, x_max)

  p_top / p_gene + plot_layout(heights = c(4, 1.5))
}

# =========================================================
# MAKE ALL PLOTS
# =========================================================
plot_list <- lapply(1:nrow(regions), function(i) {
  plot_region_with_genes(regions[i], real.c2, genes, thr_999, thr_9999, pad_bp = pad_bp)
})
plot_list <- Filter(Negate(is.null), plot_list)

p_final <- wrap_plots(plot_list, ncol = 4, guides = "collect") +
  plot_annotation(
    title = "Povečani prikazi BayPass za izbrane kandidatne regije",
    subtitle = "Zgoraj: signal BayPass C2; spodaj: geni iz zbirke BioMart"
  ) &
  theme(legend.position = "bottom")

# =========================================================
# SAVE
# =========================================================
pdf_out <- file.path(outdir, "baypass_zoom_selected_regions_2x4_genes.pdf")
png_out <- file.path(outdir, "baypass_zoom_selected_regions_2x4_genes.png")

ggsave(pdf_out, p_final, width = 22, height = 10.5)
ggsave(png_out, p_final, width = 22, height = 10.5, dpi = 320)

cat("[OK] Datoteki sta shranjeni:\n")
cat("     ", pdf_out, "\n")
cat("     ", png_out, "\n")
