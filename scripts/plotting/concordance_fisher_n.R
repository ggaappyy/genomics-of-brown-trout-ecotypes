#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop(
    "Usage: Rscript concordance_fisher_n.R <common.mapped.tsv> <top_pct> [thr=3] [out_png=concordance_plot.png] [out_tsv=concordance_topAll.tsv] [out_biomart=concordance_topAll.biomart.txt]\n",
    "Example:\n",
    "  Rscript concordance_fisher_n.R common.mapped.tsv 0.1 2 concordance_all4.png concordance_all4_topAll.tsv concordance_all4_topAll.biomart.txt\n"
  )
}

infile       <- args[1]
top_pct      <- as.numeric(args[2])
thr          <- ifelse(length(args) >= 3, as.numeric(args[3]), 3)
out_png      <- ifelse(length(args) >= 4, args[4], "concordance_plot.png")
out_tsv      <- ifelse(length(args) >= 5, args[5], "concordance_topAll.tsv")
out_biomart  <- ifelse(length(args) >= 6, args[6], "concordance_topAll.biomart.txt")

dt <- fread(infile)
if (!all(c("chr", "pos") %in% names(dt))) stop("Input must contain chr, pos columns")

minp_cols <- grep("_minP$", names(dt), value = TRUE)
if (length(minp_cols) < 2) stop("Need >=2 '*_minP' columns.")
pairs <- sub("_minP$", "", minp_cols)
N <- length(pairs)

# scores per pair
for (p in pairs) {
  pcol <- paste0(p, "_minP")
  scol <- paste0(p, "_score")
  dt[, (pcol) := pmax(as.numeric(get(pcol)), 1e-300)]
  dt[, (scol) := -log10(get(pcol))]
}
score_cols <- paste0(pairs, "_score")

# Fisher
X2 <- -2 * rowSums(log(dt[, ..minp_cols]))
dt[, p_fisher := pchisq(X2, df = 2 * N, lower.tail = FALSE)]
dt[, fisher_score := -log10(pmax(p_fisher, 1e-300))]

# top % by Fisher
if (!is.finite(top_pct) || top_pct <= 0 || top_pct > 100) stop("top_pct must be in (0,100].")
k_top <- max(1L, ceiling((top_pct / 100) * nrow(dt)))
setorder(dt, -fisher_score)
dt[, top := FALSE]
dt[1:k_top, top := TRUE]

# replication count across pairs
dt[, n_strong := rowSums(.SD >= thr), .SDcols = score_cols]

# class assignment
dt[, class := "background"]
dt[top == TRUE, class := paste0("top_", n_strong, "of", N)]
dt[top == TRUE & n_strong == N, class := "top_All"]

lev <- c("background", paste0("top_", 1:N, "of", N), "top_All")
lev <- unique(lev)
dt[, class := factor(class, levels = lev)]

# global axis limit
lim <- max(as.matrix(dt[, ..score_cols]), na.rm = TRUE)

make_scatter <- function(xcol, ycol, xlab, ylab) {

  color_breaks <- c("background", paste0("top_1of", N))
  color_values <- c("background" = "grey80",
                    setNames("#d62728", paste0("top_1of", N)))

  if (N >= 2) {
    color_breaks <- c(color_breaks, paste0("top_2of", N))
    color_values <- c(color_values, setNames("#ff7f0e", paste0("top_2of", N)))
  }

  if (N >= 3) {
    color_breaks <- c(color_breaks, paste0("top_3plusof", N))
    color_values <- c(color_values, setNames("#b15928", paste0("top_3plusof", N)))
  }

  has_top_all <- any(dt$class == "top_All", na.rm = TRUE)

  p <- ggplot(dt, aes(x = .data[[xcol]], y = .data[[ycol]])) +
    geom_point(
      data = dt[class == "background"],
      aes(color = "background"),
      size = 0.5, alpha = 0.25
    ) +
    geom_point(
      data = dt[as.character(class) == paste0("top_1of", N)],
      aes(color = paste0("top_1of", N)),
      size = 0.8, alpha = 0.6
    ) +
    {
      if (N >= 2)
        geom_point(
          data = dt[as.character(class) == paste0("top_2of", N)],
          aes(color = paste0("top_2of", N)),
          size = 1.2, alpha = 0.85
        )
    } +
    {
      if (N >= 3)
        geom_point(
          data = dt[top == TRUE & n_strong >= 3 & n_strong < N],
          aes(color = paste0("top_3plusof", N)),
          size = 1.6, alpha = 0.9
        )
    } +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    geom_vline(xintercept = thr, linetype = "dotted") +
    geom_hline(yintercept = thr, linetype = "dotted") +
    coord_cartesian(xlim = c(0, lim), ylim = c(0, lim)) +
    labs(x = xlab, y = ylab) +
    scale_color_manual(
      values = color_values,
      breaks = color_breaks,
      labels = color_breaks
    ) +
    theme_classic(base_size = 14) +
    theme(
      axis.line = element_line(linewidth = 0.4),
      axis.ticks = element_line(linewidth = 0.4),
      legend.position = "bottom",
      legend.title = element_blank()
    )

  if (has_top_all) {
    p <- p +
      geom_point(
        data = dt[class == "top_All"],
        aes(fill = "top_All"),
        shape = 21, color = "black",
        size = 2.8, stroke = 0.6, alpha = 1.0
      ) +
      scale_fill_manual(
        values = c("top_All" = "#0055ff"),
        breaks = "top_All",
        labels = "top_All"
      )
  }

  p
}

cmb <- combn(pairs, 2, simplify = FALSE)

plots <- lapply(cmb, function(z) {
  a <- z[1]
  b <- z[2]
  make_scatter(
    paste0(a, "_score"),
    paste0(b, "_score"),
    bquote(.(a) ~ -log[10](minP)),
    bquote(.(b) ~ -log[10](minP))
  )
})

m <- length(plots)
ncol_plot <- ceiling(sqrt(m))
nrow_plot <- ceiling(m / ncol_plot)

final_plot <- wrap_plots(plots, ncol = ncol_plot, nrow = nrow_plot) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

panel_px <- 1200
W <- panel_px * ncol_plot
H <- panel_px * nrow_plot + 200

ggsave(
  filename = out_png,
  plot = final_plot,
  width = W / 300,
  height = H / 300,
  dpi = 300,
  bg = "white"
)

# write full TSV of strong-in-all among Fisher top loci
top_all_dt <- dt[class == "top_All"]

keep_cols <- c(
  "chr", "pos",
  minp_cols,
  score_cols,
  "p_fisher", "fisher_score",
  "n_strong", "class"
)
keep_cols <- keep_cols[keep_cols %in% names(top_all_dt)]

fwrite(
  top_all_dt[, ..keep_cols],
  out_tsv,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

# biomart format: 1:900:900
biomart_dt <- top_all_dt[, .(
  region = paste0(
    sub("^chr0*", "", chr),
    ":",
    pos,
    ":",
    pos
  )
)]

writeLines(biomart_dt$region, out_biomart)

cat("Pairs detected: ", paste(pairs, collapse = " "), "\n", sep = "")
cat("N pairs: ", N, "\n", sep = "")
cat("Top (by Fisher): ", k_top, " (", top_pct, "%)\n", sep = "")
cat("Top-All (strong in all ", N, "): ", sum(dt$class == "top_All", na.rm = TRUE), "\n", sep = "")
cat("Wrote ", out_png, "\n", sep = "")
cat("Wrote ", out_tsv, "\n", sep = "")
cat("Wrote ", out_biomart, "\n", sep = "")