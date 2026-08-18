#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
base <- if (length(args) >= 1L) normalizePath(args[[1]], mustWork = TRUE) else getwd()
result_dir <- file.path(
  base, "ecotype_snp_validation_corrected", "priority_loci_validation", "results"
)
input_file <- file.path(result_dir, "priority_loci_allele_score_by_individual.tsv")
x <- fread(input_file)
x <- x[score_qc == TRUE & is.finite(lake_allele_fraction) & is.finite(target_flank_ratio)]

x[, score_class := factor(
  as.character(score_class),
  levels = c("stream-associated-like", "intermediate", "lake-associated-like")
)]

class_summary <- x[, .(
  n_individuals = .N,
  median_target_flank_ratio = median(target_flank_ratio),
  mean_target_flank_ratio = mean(target_flank_ratio),
  minimum_target_flank_ratio = min(target_flank_ratio),
  maximum_target_flank_ratio = max(target_flank_ratio)
), by = .(locus, display_region, pair, ecotype, score_class)]

correlation_test <- function(z) {
  if (nrow(z) < 6L || uniqueN(z$lake_allele_fraction) < 3L ||
      uniqueN(z$target_flank_ratio) < 3L) {
    return(data.table(n = nrow(z), rho = NA_real_, p = NA_real_))
  }
  test <- suppressWarnings(cor.test(
    z$lake_allele_fraction, z$target_flank_ratio,
    method = "spearman", exact = FALSE
  ))
  data.table(n = nrow(z), rho = unname(test$estimate), p = test$p.value)
}

correlation_overall <- rbindlist(lapply(split(x, x$locus), function(z) {
  cbind(z[1, .(locus, display_region)], correlation_test(z))
}))
correlation_overall[, q_bh := p.adjust(p, method = "BH")]

correlation_pair <- x[, correlation_test(.SD), by = .(locus, display_region, pair)]
correlation_pair[, q_bh := p.adjust(p, method = "BH")]

# Association of normalized depth with allele score after accounting for both
# population pair and ecotype. This is diagnostic, not an independent test of
# biological association.
adjusted <- rbindlist(lapply(split(x, x$locus), function(z) {
  fit <- lm(target_flank_ratio ~ lake_allele_fraction + factor(pair) + factor(ecotype), data = z)
  co <- summary(fit)$coefficients
  row <- "lake_allele_fraction"
  data.table(
    locus = z$locus[1], display_region = z$display_region[1], n = nrow(z),
    adjusted_slope = unname(co[row, "Estimate"]),
    adjusted_se = unname(co[row, "Std. Error"]),
    adjusted_p = unname(co[row, "Pr(>|t|)"])
  )
}))
adjusted[, adjusted_q_bh := p.adjust(adjusted_p, method = "BH")]

fwrite(class_summary, file.path(result_dir, "priority_loci_depth_by_score_class.tsv"), sep = "\t")
fwrite(correlation_overall, file.path(result_dir, "priority_loci_depth_score_correlation.tsv"), sep = "\t")
fwrite(correlation_pair, file.path(result_dir, "priority_loci_depth_score_correlation_by_pair.tsv"), sep = "\t")
fwrite(adjusted, file.path(result_dir, "priority_loci_depth_score_adjusted_model.tsv"), sep = "\t")

pair_labels <- c(bld = "Bled", boh = "Bohinj", swe = "Švedska", swz = "Švica")
x[, pair_label := factor(pair_labels[pair], levels = pair_labels)]
x[, ecotype_label := factor(ecotype, levels = c("lake", "stream"), labels = c("jezerka", "potočnica"))]
colours <- c("jezerka" = "#08306B", "potočnica" = "#FF6F61")

p <- ggplot(x, aes(score_class, target_flank_ratio, colour = ecotype_label)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey45") +
  geom_boxplot(aes(group = interaction(score_class, ecotype_label)),
               outlier.shape = NA, position = position_dodge(width = 0.65), width = 0.55) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.65),
              alpha = 0.75, size = 1.2) +
  facet_grid(display_region ~ pair_label, scales = "free_y") +
  scale_colour_manual(values = colours, name = "Ekotip") +
  labs(x = "Blokovni alelni razred",
       y = "Globina v lokusu / povprečna globina v bokih") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

ggsave(file.path(result_dir, "priority_loci_depth_by_allele_score_class.png"),
       p, width = 14, height = 13, dpi = 320)
ggsave(file.path(result_dir, "priority_loci_depth_by_allele_score_class.pdf"),
       p, width = 14, height = 13)

cat("[KORELACIJA GLOBINA–ALELNI REZULTAT]\n")
print(correlation_overall)
cat("\n[MODEL, PRILAGOJEN ZA PAR IN EKOTIP]\n")
print(adjusted)
cat("\n[cl557 PO PARIH]\n")
print(correlation_pair[locus == "cl557"])
cat("\n[IZHOD]", result_dir, "\n")
