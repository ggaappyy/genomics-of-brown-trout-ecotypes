#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
base <- if (length(args) >= 1L) normalizePath(args[[1]], mustWork = TRUE) else getwd()

region_id <- "cl554"
region_display <- "chr18-ECR"
region_chr <- "chr18"
region_start <- 36496390L
region_end <- 36519102L
pad_bp <- 30000L
x_min <- region_start - pad_bp
x_max <- region_end + pad_bp

pair_levels <- c("bld", "boh", "swe", "swz")
pair_labels <- c(bld = "Bled", boh = "Bohinj", swe = "Švedska", swz = "Švica")
ecotype_colours <- c(lake = "#08306B", stream = "#F06A5B")
pair_colours <- c(bld = "#0072B2", boh = "#009E73", swe = "#D55E00", swz = "#CC79A7")

real_file <- file.path(base, "c2_8pops_run2_summary_contrast.out")
pod_file <- file.path(base, "c2_8pops_POD_summary_contrast.out")
map_file <- file.path(base, "baypass_8pops.map")
hits_file <- file.path(base, "viz", "clusters_corrected", "baypass_hits_9999_clustered.tsv")
genes_file <- file.path(base, "viz", "clusters", "baypass_8_regions_biomart_mart_export.txt")
alleles_file <- file.path(
  base, "ecotype_allele_validation_corrected", "results",
  "candidate_alleles_baypass_9999_same_direction_4of4.tsv"
)
depth_file <- file.path(
  base, "ecotype_allele_validation_corrected", "bias_checks_chr18_ECR", "results",
  "chr18_ECR_depth_1kb_population_summary.tsv"
)
block_file <- file.path(
  base, "ecotype_allele_validation_corrected", "bias_checks_chr18_ECR", "results",
  "chr18_ECR_block_balance_by_individual.tsv"
)
out_dir <- file.path(base, "ecotype_allele_validation_corrected", "figures_chr18_ECR")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

required_files <- c(real_file, pod_file, map_file, hits_file, alleles_file, depth_file, block_file)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) stop("Manjkajo vhodne datoteke:\n", paste(missing_files, collapse = "\n"))

# -----------------------------------------------------------------------------
# BayPass: marker numbers must map to the correct genomic coordinates.
# fread() detects the chr/pos header. Reading this file with header=FALSE would
# shift all marker coordinates by one row.
# -----------------------------------------------------------------------------
real_c2 <- fread(real_file)
pod_c2 <- fread(pod_file)
map <- fread(map_file, header = "auto")
if (all(c("chr", "pos") %in% names(map))) {
  map <- map[, .(chr = as.character(chr), pos = as.integer(pos))]
} else {
  if (ncol(map) < 2L) stop("baypass_8pops.map mora vsebovati stolpca chr in pos")
  setnames(map, names(map)[1:2], c("chr", "pos"))
  map <- map[, .(chr = as.character(chr), pos = as.integer(pos))]
}
map[, MRK := .I]
real_c2[, MRK := as.integer(MRK)]
pod_c2[, MRK := as.integer(MRK)]
real_c2 <- merge(real_c2, map, by = "MRK", all.x = TRUE, sort = FALSE)

hits_check <- fread(hits_file)[cluster_label == region_id, .(
  MRK = as.integer(MRK), expected_chr = as.character(chr), expected_pos = as.integer(pos)
)]
coord_check <- merge(hits_check, map, by = "MRK", all.x = TRUE)
if (nrow(coord_check) == 0L || any(coord_check$expected_chr != coord_check$chr) ||
    any(coord_check$expected_pos != coord_check$pos)) {
  stop("MRK-koordinate se ne ujemajo z izvoženimi BayPass zadetki; preveri glavo datoteke .map")
}

thr_999 <- quantile(pod_c2$C2, 0.999, na.rm = TRUE)
thr_9999 <- quantile(pod_c2$C2, 0.9999, na.rm = TRUE)
bay <- real_c2[chr == region_chr & pos >= x_min & pos <= x_max]

# -----------------------------------------------------------------------------
# Replicated marker set: BayPass 99.99% and the same direction in all four
# population pairs. All 65 markers qualify; 64/65 also exceed min |delta| 0.25.
# -----------------------------------------------------------------------------
alleles <- fread(alleles_file)
strict <- alleles[
  region == region_id & baypass_9999 == TRUE & same_direction_4of4 == TRUE
]
if (nrow(strict) != 65L) {
  warning("Pričakovanih je 65 ponovljivih markerjev chr18-ECR, najdenih pa ", nrow(strict))
}
strict_positions <- sort(unique(strict$position))
bay[, class := fifelse(
  C2 >= thr_9999, "≥ 99,99 % POD",
  fifelse(C2 >= thr_999, "≥ 99,9 % POD", "Drugi SNP-ji")
)]
bay[, class := factor(class, levels = c(
  "Drugi SNP-ji", "≥ 99,9 % POD", "≥ 99,99 % POD"
))]

delta_long <- rbindlist(lapply(pair_levels, function(z) {
  out <- strict[, .(
    position,
    pair = z,
    delta_minor = get(paste0("delta_", z)),
    minor_higher = ecotype_with_higher_minor_allele
  )]
  # Positive values always denote enrichment of the lake-associated allele.
  out[, delta_lake_allele := fifelse(minor_higher == "lake", delta_minor, -delta_minor)]
  out
}))
delta_long[, pair := factor(pair, levels = pair_levels)]

# -----------------------------------------------------------------------------
# Normalized depth profiles. Normalization uses the mean of the flanking bins
# within the plotted window for each population.
# -----------------------------------------------------------------------------
depth <- fread(depth_file)
depth <- depth[chr == region_chr & bin_mid >= x_min & bin_mid <= x_max]
depth[, pair := factor(pair, levels = pair_levels)]
depth[, flank_mean := mean(mean_depth[bin_mid < region_start | bin_mid > region_end], na.rm = TRUE),
      by = .(pair, population, ecotype)]
depth[, normalized_depth := mean_depth / flank_mean]

# Lake-associated block frequency from individual, threshold-derived classes.
block <- fread(block_file)
block[, block_class := as.character(block_class)]
block_frequency <- block[, .(
  n_individuals = .N,
  lake_block_count = 2 * sum(block_class == "lake-associated-like") +
    sum(block_class == "intermediate"),
  total_count = 2 * .N
), by = .(pair, population, ecotype)]
block_frequency[, frequency := lake_block_count / total_count]
block_frequency[, `:=`(
  pair = factor(pair, levels = pair_levels),
  ecotype = factor(ecotype, levels = c("lake", "stream"))
)]
block_frequency_wide <- dcast(block_frequency, pair ~ ecotype, value.var = "frequency")

# -----------------------------------------------------------------------------
# Optional BioMart gene track.
# -----------------------------------------------------------------------------
genes <- data.table()
if (file.exists(genes_file)) {
  genes <- fread(genes_file, sep = "\t", fill = TRUE)
  setnames(genes, gsub("\\s+", "_", trimws(names(genes))))
  gene_cols <- c("Gene_stable_ID", "Gene_name", "Gene_start_(bp)", "Gene_end_(bp)",
                 "Strand", "Chromosome/scaffold_name")
  if (all(gene_cols %in% names(genes))) {
    genes <- genes[
      as.character(`Chromosome/scaffold_name`) == "18" &
        as.integer(`Gene_end_(bp)`) >= x_min & as.integer(`Gene_start_(bp)`) <= x_max,
      .(
        gene_id = as.character(Gene_stable_ID),
        gene_name = as.character(Gene_name),
        start = pmax(as.integer(`Gene_start_(bp)`), x_min),
        end = pmin(as.integer(`Gene_end_(bp)`), x_max),
        strand = as.integer(Strand)
      )
    ]
    genes[is.na(gene_name) | gene_name == "", gene_name := gene_id]
    setorder(genes, start, end)
    genes[, track := seq_len(.N) %% 2L + 1L]
  } else {
    genes <- data.table()
  }
}

region_rect <- data.table(xmin = region_start, xmax = region_end, ymin = -Inf, ymax = Inf)
ecotype_scale <- scale_colour_manual(
  name = "Ekotip",
  breaks = c("lake", "stream"),
  values = ecotype_colours,
  labels = c(lake = "jezerka", stream = "potočnica")
)
position_scale <- scale_x_continuous(
  limits = c(x_min, x_max), expand = c(0, 0),
  labels = function(x) sprintf("%.3f", x / 1e6)
)

base_theme <- theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    strip.background = element_rect(fill = "grey92", colour = "grey45"),
    plot.title = element_text(face = "bold"),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.direction = "horizontal",
    legend.title = element_text(face = "bold"),
    legend.margin = margin(1, 0, 1, 0),
    legend.box.margin = margin(0, 0, 0, 0)
  )

p_a <- ggplot(bay, aes(pos, C2)) +
  geom_rect(data = region_rect, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            inherit.aes = FALSE, fill = "#BFD7EA", alpha = 0.65) +
  geom_point(aes(colour = class), size = 0.65, alpha = 0.72) +
  geom_hline(yintercept = thr_999, linetype = "dashed", linewidth = 0.3, colour = "grey35") +
  geom_hline(yintercept = thr_9999, linetype = "dotted", linewidth = 0.4, colour = "grey20") +
  position_scale +
  scale_colour_manual(values = c(
    "Drugi SNP-ji" = "black", "≥ 99,9 % POD" = "#F4A300",
    "≥ 99,99 % POD" = "#E41A1C"
  ), drop = FALSE) +
  labs(x = NULL, y = expression(C[2]), colour = "BayPass SNP",
       title = "A  BayPass signal") +
  base_theme +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

p_b <- ggplot(delta_long, aes(position, delta_lake_allele, colour = pair, group = pair)) +
  geom_rect(data = region_rect, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            inherit.aes = FALSE, fill = "#BFD7EA", alpha = 0.50) +
  geom_hline(yintercept = 0, colour = "grey35", linewidth = 0.3) +
  geom_line(linewidth = 0.55, alpha = 0.78) +
  geom_point(size = 1.35) +
  position_scale +
  scale_colour_manual(name = "Par", breaks = pair_levels, values = pair_colours, labels = pair_labels) +
  labs(x = NULL, y = "Razlika frekvence jezerskega alela (Δp)",
       title = "B  Ponovljivost alelnih razlik pri 65 markerjih") +
  base_theme +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

p_c <- ggplot(depth, aes(bin_mid, normalized_depth, colour = ecotype, group = population)) +
  geom_rect(data = region_rect, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            inherit.aes = FALSE, fill = "#BFD7EA", alpha = 0.50) +
  geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.3, colour = "grey40") +
  geom_line(linewidth = 0.65) +
  facet_wrap(~pair, ncol = 1, labeller = as_labeller(pair_labels)) +
  position_scale +
  ecotype_scale +
  labs(x = "Položaj na kromosomu 18 (Mb)", y = "Globina / povprečje bokov",
       title = "C  Normalizirana globina sekvenciranja") +
  base_theme

p_d <- ggplot() +
  geom_segment(
    data = block_frequency_wide,
    aes(x = pair, xend = pair, y = stream, yend = lake),
    linewidth = 0.8, colour = "grey65"
  ) +
  geom_point(
    data = block_frequency,
    aes(pair, frequency, colour = ecotype), size = 2.8
  ) +
  scale_x_discrete(labels = pair_labels) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), expand = expansion(mult = c(0, 0.03))) +
  ecotype_scale +
  labs(x = NULL, y = "Ocenjena frekvenca",
       title = "D  Frekvenca kandidatnega bloka") +
  base_theme +
  guides(colour = guide_legend(nrow = 1, byrow = TRUE)) +
  theme(
    axis.text.x = element_text(angle = 25, hjust = 1),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.direction = "horizontal"
  )

if (nrow(genes)) {
  p_e <- ggplot(genes) +
    geom_segment(aes(x = start, xend = end, y = track, yend = track),
                 linewidth = 2.0, colour = "#008B8B") +
    geom_point(aes(x = ifelse(strand == 1, end, start), y = track),
               shape = 18, size = 2.0, colour = "#008B8B") +
    geom_text(aes(x = (start + end) / 2, y = track + 0.28, label = gene_name),
              size = 2.7, fontface = "italic", colour = "#006D6D", check_overlap = TRUE) +
    position_scale +
    scale_y_continuous(limits = c(0.7, 2.7), breaks = NULL) +
    labs(x = "Položaj na kromosomu 18 (Mb)", y = NULL, title = "E  Genske anotacije") +
    base_theme +
    theme(panel.grid = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank())
} else {
  p_e <- ggplot() +
    annotate("text", x = mean(c(x_min, x_max)), y = 1,
             label = "V prikazanem območju ni razpoložljivih poimenovanih genov", colour = "grey35") +
    position_scale +
    labs(x = "Položaj na kromosomu 18 (Mb)", y = NULL, title = "E  Genske anotacije") +
    base_theme + theme(panel.grid = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank())
}

middle_row <- (p_b | p_d) + plot_layout(widths = c(4.2, 1.45))
final_plot <- (p_a / middle_row / p_c / p_e) +
  plot_layout(heights = c(2.1, 1.85, 4.2, 0.85), guides = "collect") &
  theme(legend.position = "bottom")
final_plot <- final_plot + plot_annotation(
  title = "chr18-ECR – ponovljivo ekotipsko diferencirana kandidatna regija",
  subtitle = paste0(
    "Svetlo modro: ", region_display, " (", format(region_start, big.mark = "."), "–",
    format(region_end, big.mark = "."), " bp); rdeče: 65 markerjev ≥ 99,99 % POD in s skladno smerjo v vseh štirih parih"
  ),
  caption = paste0(
    "Frekvence bloka so opisne ocene iz jezerskemu bloku podobnega, vmesnega in potočnemu bloku podobnega razreda; ",
    "ne predstavljajo formalno faziranih haplotipov."
  ),
  theme = theme(
    plot.title = element_text(face = "bold", size = 15),
    plot.subtitle = element_text(size = 10),
    plot.caption = element_text(size = 8, colour = "grey30", hjust = 0)
  )
)

pdf_out <- file.path(out_dir, "chr18_ECR_integrated_regional_figure.pdf")
png_out <- file.path(out_dir, "chr18_ECR_integrated_regional_figure.png")
ggsave(pdf_out, final_plot, width = 12.8, height = 12.2)
ggsave(png_out, final_plot, width = 12.8, height = 12.2, dpi = 360)

# Compact alternative for the main text: depth follows the BayPass panel,
# the empty gene track is omitted, and every legend stays with its own panel.
p_a_compact <- p_a +
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.direction = "horizontal"
  ) +
  guides(colour = guide_legend(nrow = 1, byrow = TRUE))

p_c_compact <- p_c +
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.direction = "horizontal"
  ) +
  guides(colour = guide_legend(nrow = 1, byrow = TRUE))

p_b_compact <- p_b +
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.direction = "horizontal"
  ) +
  guides(colour = guide_legend(nrow = 1, byrow = TRUE))

middle_row_compact <- (p_b_compact | p_d) + plot_layout(widths = c(4.2, 1.45))
compact_plot <- p_a_compact / p_c_compact / middle_row_compact +
  plot_layout(heights = c(2.35, 4.65, 2.15))

compact_plot <- compact_plot + plot_annotation(
  title = "chr18-ECR – ponovljivo ekotipsko diferencirana kandidatna regija",
  subtitle = paste0(
    "Svetlo modro: ", region_display, " (", format(region_start, big.mark = "."), "–",
    format(region_end, big.mark = "."), " bp); rdeče: 65 markerjev ≥ 99,99 % POD in s skladno smerjo v vseh štirih parih"
  ),
  caption = paste0(
    "Frekvence bloka so opisne ocene iz jezerskemu bloku podobnega, vmesnega in potočnemu bloku podobnega razreda; ",
    "ne predstavljajo formalno faziranih haplotipov."
  ),
  theme = theme(
    plot.title = element_text(face = "bold", size = 15),
    plot.subtitle = element_text(size = 10),
    plot.caption = element_text(size = 8, colour = "grey30", hjust = 0)
  )
)

compact_pdf_out <- file.path(out_dir, "chr18_ECR_compact_no_genes.pdf")
compact_png_out <- file.path(out_dir, "chr18_ECR_compact_no_genes.png")
ggsave(compact_pdf_out, compact_plot, width = 12.8, height = 11.2)
ggsave(compact_png_out, compact_plot, width = 12.8, height = 11.2, dpi = 360)

message("Ponovljivi markerji chr18-ECR: ", nrow(strict))
message("Z anotacijami PDF: ", pdf_out)
message("Z anotacijami PNG: ", png_out)
message("Kompaktna brez genov PDF: ", compact_pdf_out)
message("Kompaktna brez genov PNG: ", compact_png_out)
