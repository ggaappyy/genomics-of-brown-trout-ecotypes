#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
base <- if (length(args) >= 1L) normalizePath(args[[1]], mustWork = TRUE) else getwd()

real_file <- file.path(base, "c2_8pops_run2_summary_contrast.out")
pod_file <- file.path(base, "c2_8pops_POD_summary_contrast.out")
map_file <- file.path(base, "baypass_8pops.map")
regions_file <- file.path(
  base, "viz", "clusters_corrected",
  "baypass_hits_9999_clustered_strong_n50.tsv"
)
hits_file <- file.path(
  base, "viz", "clusters_corrected",
  "baypass_hits_9999_clustered.tsv"
)

corrected_genes_file <- if (length(args) >= 2L) {
  normalizePath(args[[2]], mustWork = TRUE)
} else {
  file.path(
    base, "viz", "clusters_corrected",
    "baypass_8_regions_biomart_mart_export_corrected.txt"
  )
}
old_genes_file <- file.path(
  base, "viz", "clusters",
  "baypass_8_regions_biomart_mart_export.txt"
)
genes_file <- if (file.exists(corrected_genes_file)) corrected_genes_file else old_genes_file
using_corrected_genes <- file.exists(corrected_genes_file) && identical(genes_file, corrected_genes_file)

out_dir <- file.path(base, "viz", "plots_corrected")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
pad_bp <- 300000L

required_files <- c(real_file, pod_file, map_file, regions_file, hits_file)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) stop("Manjkajo vhodne datoteke:\n", paste(missing_files, collapse = "\n"))

# -----------------------------------------------------------------------------
# Correct MRK-to-coordinate mapping. The map has a real header.
# -----------------------------------------------------------------------------
real_c2 <- fread(real_file)
pod_c2 <- fread(pod_file)
map <- fread(map_file, header = TRUE)
if (!all(c("chr", "pos") %in% names(map))) {
  stop("baypass_8pops.map mora imeti glavo s stolpcema chr in pos")
}
map <- map[, .(chr = as.character(chr), pos = as.integer(pos))]
map[, MRK := .I]

real_c2[, MRK := as.integer(MRK)]
pod_c2[, MRK := as.integer(MRK)]
real_c2 <- merge(real_c2, map, by = "MRK", all.x = TRUE, sort = FALSE)
real_c2 <- real_c2[!is.na(chr) & !is.na(pos)]

# Fail loudly if the corrected clustered hits do not agree with the map.
hits_check <- fread(hits_file)[, .(
  MRK = as.integer(MRK),
  expected_chr = as.character(chr),
  expected_pos = as.integer(pos)
)]
coord_check <- merge(hits_check, map, by = "MRK", all.x = TRUE)
if (nrow(coord_check) == 0L ||
    any(coord_check$expected_chr != coord_check$chr) ||
    any(coord_check$expected_pos != coord_check$pos)) {
  stop("Popravljene BayPass koordinate se ne ujemajo z zemljevidom MRK")
}

thr_999 <- quantile(pod_c2$C2, 0.999, na.rm = TRUE)
thr_9999 <- quantile(pod_c2$C2, 0.9999, na.rm = TRUE)
real_c2[, snp_class := fifelse(
  C2 >= thr_9999, "≥ 99,99 % POD",
  fifelse(C2 >= thr_999, "≥ 99,9 % POD", "Drugi SNP-ji")
)]
real_c2[, snp_class := factor(
  snp_class,
  levels = c("Drugi SNP-ji", "≥ 99,9 % POD", "≥ 99,99 % POD")
)]

regions <- fread(regions_file)
required_region_columns <- c("cluster_label", "chr", "chr_num", "start", "end", "n_snps", "max_C2")
if (!all(required_region_columns %in% names(regions))) {
  stop("Tabela regij nima stolpcev: ",
       paste(setdiff(required_region_columns, names(regions)), collapse = ", "))
}
regions[, `:=`(
  cluster_label = as.character(cluster_label),
  chr = as.character(chr),
  chr_num = as.integer(chr_num),
  start = as.integer(start),
  end = as.integer(end),
  n_snps = as.integer(n_snps),
  max_C2 = as.numeric(max_C2)
)]
setorder(regions, -n_snps, -max_C2)
if (nrow(regions) != 8L) stop("Pričakovanih je 8 regij z najmanj 50 zadetki")

# Stable display name for the focal chromosome-18 region.
regions[, display_label := cluster_label]
regions[cluster_label == "cl554", display_label := "chr18-ECR (cl554)"]
fwrite(
  regions[, .(cluster_label, display_label, chr, chr_num, start, end, width_bp, n_snps, peak_pos, max_C2)],
  file.path(out_dir, "baypass_8_regions_corrected_summary.tsv"),
  sep = "\t"
)

# -----------------------------------------------------------------------------
# BioMart gene export. A corrected export is preferred. The old export may be
# used only as a temporary visual fallback because most boundary shifts are
# small; the plot subtitle and terminal output disclose which file was used.
# -----------------------------------------------------------------------------
genes <- data.table()
if (file.exists(genes_file)) {
  genes <- fread(genes_file, sep = "\t", header = TRUE, fill = TRUE)
  setnames(genes, gsub("\\s+", "_", trimws(names(genes))))
  required_gene_columns <- c(
    "Gene_stable_ID", "Gene_name", "Gene_start_(bp)", "Gene_end_(bp)",
    "Strand", "Chromosome/scaffold_name"
  )
  if (!all(required_gene_columns %in% names(genes))) {
    warning("BioMart datoteka nima pričakovanih stolpcev; genski paneli bodo prazni")
    genes <- data.table()
  } else {
    genes <- genes[, .(
      gene_id = as.character(Gene_stable_ID),
      gene_name = as.character(Gene_name),
      gene_start = as.integer(`Gene_start_(bp)`),
      gene_end = as.integer(`Gene_end_(bp)`),
      strand = as.integer(Strand),
      chr_num = suppressWarnings(as.integer(`Chromosome/scaffold_name`))
    )]
    # Keep stable Ensembl IDs in the source table for traceability, but do not
    # draw unnamed genes (for example ENS... identifiers) in the figure.
    genes <- genes[
      !is.na(gene_name) & trimws(gene_name) != "" &
        !grepl("^ENS", trimws(gene_name), ignore.case = TRUE) &
        !is.na(chr_num) & !is.na(gene_start) & !is.na(gene_end)
    ]
  }
}

format_bp <- function(x) format(x, big.mark = ".", scientific = FALSE, trim = TRUE)

plot_gene_track <- function(gene_dt, x_min, x_max) {
  if (nrow(gene_dt) == 0L) {
    return(
      ggplot() +
        annotate(
          "text", x = mean(c(x_min, x_max)), y = 1,
          label = "V prikazanem območju ni poimenovanih genov",
          size = 2.4, colour = "grey45"
        ) +
        scale_x_continuous(limits = c(x_min, x_max), expand = c(0, 0), labels = format_bp) +
        scale_y_continuous(limits = c(0.7, 1.3), breaks = NULL) +
        labs(x = "Genomski položaj (bp)", y = NULL) +
        theme_bw(base_size = 8) +
        theme(
          panel.grid = element_blank(), panel.border = element_blank(),
          axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          plot.margin = margin(0, 5.5, 3, 5.5)
        )
    )
  }

  g <- copy(gene_dt)
  g[, `:=`(
    plot_start = pmax(gene_start, x_min),
    plot_end = pmin(gene_end, x_max)
  )]
  setorder(g, plot_start, plot_end)

  # Greedy non-overlapping tracks, accounting approximately for label width.
  window_width <- x_max - x_min
  g[, label_x := (plot_start + plot_end) / 2]
  g[, label_half := pmax(20000, nchar(gene_name) * 0.0032 * window_width)]
  g[, occupied_start := pmax(x_min, pmin(plot_start, label_x - label_half))]
  g[, occupied_end := pmin(x_max, pmax(plot_end, label_x + label_half))]
  setorder(g, occupied_start, occupied_end)

  track_ends <- numeric()
  track <- integer(nrow(g))
  for (i in seq_len(nrow(g))) {
    available <- which(g$occupied_start[i] > track_ends + 12000)
    if (length(available)) {
      tr <- available[1]
      track[i] <- tr
      track_ends[tr] <- g$occupied_end[i]
    } else {
      track_ends <- c(track_ends, g$occupied_end[i])
      track[i] <- length(track_ends)
    }
  }
  g[, track := track]
  n_tracks <- max(g$track)

  ggplot(g) +
    geom_segment(
      aes(x = plot_start, xend = plot_end, y = track, yend = track),
      linewidth = 1.35, colour = "#008B8B"
    ) +
    geom_point(
      aes(x = ifelse(strand == 1, plot_end, plot_start), y = track),
      shape = 18, size = 1.8, colour = "#008B8B"
    ) +
    geom_text(
      aes(x = label_x, y = track + 0.27, label = gene_name),
      size = 2.15, fontface = "italic", colour = "#007676", check_overlap = TRUE
    ) +
    scale_x_continuous(limits = c(x_min, x_max), expand = c(0, 0), labels = format_bp) +
    scale_y_continuous(limits = c(0.65, n_tracks + 0.6), breaks = NULL) +
    labs(x = "Genomski položaj (bp)", y = NULL) +
    theme_bw(base_size = 8) +
    theme(
      panel.grid = element_blank(), panel.border = element_blank(),
      axis.text.y = element_blank(), axis.ticks.y = element_blank(),
      plot.margin = margin(0, 5.5, 3, 5.5)
    )
}

plot_region <- function(r) {
  x_min <- max(1L, r$start - pad_bp)
  x_max <- r$end + pad_bp
  dat <- real_c2[chr == r$chr & pos >= x_min & pos <= x_max]
  gene_dat <- genes[
    chr_num == r$chr_num & gene_end >= x_min & gene_start <= x_max
  ]

  p_signal <- ggplot(dat, aes(pos, C2)) +
    geom_rect(
      data = data.table(xmin = r$start, xmax = r$end, ymin = -Inf, ymax = Inf),
      aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
      inherit.aes = FALSE, fill = "#BFD7EA", alpha = 0.70
    ) +
    geom_point(aes(colour = snp_class), size = 0.55, alpha = 0.78) +
    geom_hline(yintercept = thr_999, linetype = "dashed", linewidth = 0.3, colour = "grey30") +
    geom_hline(yintercept = thr_9999, linetype = "dotted", linewidth = 0.3, colour = "grey30") +
    scale_x_continuous(limits = c(x_min, x_max), expand = c(0, 0)) +
    scale_colour_manual(
      name = "Razred SNP-jev",
      breaks = c("Drugi SNP-ji", "≥ 99,9 % POD", "≥ 99,99 % POD"),
      values = c(
        "Drugi SNP-ji" = "black",
        "≥ 99,9 % POD" = "#F4A300",
        "≥ 99,99 % POD" = "#E41A1C"
      )
    ) +
    labs(
      x = NULL, y = expression(C[2]),
      title = paste0(r$display_label, " | kromosom ", r$chr_num),
      subtitle = paste0(
        format_bp(r$start), "–", format_bp(r$end),
        " | n = ", r$n_snps,
        " | najv. C2 = ", format(round(r$max_C2, 2), decimal.mark = ",")
      )
    ) +
    theme_bw(base_size = 8.5) +
    theme(
      panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
      axis.text.x = element_blank(), axis.ticks.x = element_blank(),
      plot.title = element_text(face = "bold", size = 8.7),
      plot.subtitle = element_text(size = 7),
      plot.margin = margin(4, 5.5, 0, 5.5),
      legend.position = "bottom"
    )

  p_signal / plot_gene_track(gene_dat, x_min, x_max) +
    plot_layout(heights = c(3.8, 1.25))
}

plots <- lapply(seq_len(nrow(regions)), function(i) plot_region(regions[i]))

annotation_status <- if (using_corrected_genes) {
  "Geni iz ponovljene BioMart poizvedbe s popravljenimi intervali"
} else if (file.exists(genes_file)) {
  "ZAČASNO: geni iz stare BioMart datoteke; pred končno uporabo ponovi poizvedbo"
} else {
  "BioMart datoteka ni bila najdena"
}

final_plot <- wrap_plots(plots, ncol = 4, guides = "collect") +
  plot_annotation(
    title = "Povečani prikazi BayPass za osem najmočnejših kandidatnih regij",
    subtitle = paste0(
      "Zgoraj: signal BayPass C2; spodaj: genske anotacije. ", annotation_status
    )
  ) &
  theme(legend.position = "bottom")

pdf_out <- file.path(out_dir, "baypass_zoom_8_corrected_with_genes.pdf")
png_out <- file.path(out_dir, "baypass_zoom_8_corrected_with_genes.png")
ggsave(pdf_out, final_plot, width = 22, height = 10.5)
ggsave(png_out, final_plot, width = 22, height = 10.5, dpi = 360)

cat("[OK] Popravljene regije: 8\n")
cat("[GENI] ", annotation_status, "\n", sep = "")
cat("[PDF] ", pdf_out, "\n", sep = "")
cat("[PNG] ", png_out, "\n", sep = "")
