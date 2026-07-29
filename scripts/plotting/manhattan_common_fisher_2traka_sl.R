#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage:\n",
       "  Rscript manhattan_common_fisher_2traka_sl.R <input_tsv_or_-> <top_percent>\n",
       "Example:\n",
       "  Rscript manhattan_common_fisher_2traka_sl.R common.mapped.tsv 10\n")
}

infile <- args[1]
top_pct <- as.numeric(args[2])
if (!is.finite(top_pct) || top_pct <= 0 || top_pct >= 100) {
  stop("top_percent must be in (0,100)")
}

y_max <- 15
chr_levels <- 1:40

pair_names <- c(
  boh = "Bohinj",
  bld = "Bled",
  swe = "Švedska",
  swz = "Švica"
)

format_pair_name <- function(column_name) {
  code <- sub("_minP$", "", column_name)
  key <- tolower(code)
  ifelse(key %in% names(pair_names), unname(pair_names[key]), code)
}

coerce_chrnum <- function(x) {
  x <- gsub("^[cC][hH][rR]", "", x)
  suppressPackageStartupMessages(suppressWarnings(as.integer(x)))
}

# Vsak trak dobi lastno kumulativno koordinato x.
add_cumpos <- function(d) {
  d <- copy(d)
  setorder(d, chr_num, pos)

  chr_info <- d[, .(chr_len = max(pos, na.rm = TRUE)), by = chr_num][order(chr_num)]
  chr_info[, chr_len := as.numeric(chr_len)]
  chr_info[, chr_cumstart := cumsum(shift(chr_len, fill = 0.0))]
  chr_info[, center := chr_cumstart + chr_len / 2]

  d <- merge(d, chr_info[, .(chr_num, chr_cumstart)], by = "chr_num", all.x = TRUE)
  d[, x := as.numeric(pos) + as.numeric(chr_cumstart)]

  chr_info[, lab := as.character(chr_num)]
  list(data = d, centers = chr_info)
}

make_track <- function(d, cut_score, show_x_title = FALSE) {
  prepared <- add_cumpos(d)
  d <- prepared$data
  centers <- prepared$centers

  ggplot(d, aes(x = x, y = score_cap)) +
    geom_point(
      data = d[sig == FALSE],
      aes(color = factor(chr_parity)),
      size = 0.6,
      alpha = 0.75
    ) +
    geom_point(
      data = d[sig == TRUE],
      color = "red",
      size = 0.9,
      alpha = 0.95
    ) +
    geom_hline(
      yintercept = min(cut_score, y_max),
      linetype = "dashed"
    ) +
    scale_x_continuous(
      breaks = centers$center,
      labels = centers$lab,
      expand = expansion(mult = c(0.002, 0.002))
    ) +
    scale_y_continuous(
      limits = c(0, y_max),
      expand = expansion(mult = c(0, 0.02))
    ) +
    scale_color_manual(
      values = c("0" = "grey60", "1" = "black"),
      guide = "none"
    ) +
    labs(
      x = if (show_x_title) "Kromosom" else NULL,
      y = expression(paste(-log[10], "(Fisherjev p med populacijami)"))
    ) +
    theme_bw() +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank(),
      axis.text.x = element_text(
        angle = 0,
        vjust = 0.5,
        hjust = 0.5,
        size = 8
      ),
      plot.margin = margin(4, 8, 4, 8)
    )
}

dt <- if (infile == "-") fread("stdin") else fread(infile)

if (!all(c("chr", "pos") %in% names(dt))) {
  stop("Input must contain chr and pos columns. Found: ", paste(names(dt), collapse = ", "))
}

minp_cols <- grep("_minP$", names(dt), value = TRUE)
if (length(minp_cols) < 2) {
  stop("Need at least 2 columns ending with '_minP'. Found: ", paste(minp_cols, collapse = ", "))
}

dt[, chr_num := coerce_chrnum(chr)]
dt <- dt[!is.na(chr_num) & chr_num %in% chr_levels]
dt[, pos := as.numeric(pos)]

for (col in minp_cols) {
  dt[, (col) := as.numeric(get(col))]
  dt[get(col) < 1e-300, (col) := 1e-300]
}

k_pops <- length(minp_cols)
X2 <- -2 * rowSums(log(dt[, ..minp_cols]))
dt[, p_fisher := pchisq(X2, df = 2 * k_pops, lower.tail = FALSE)]
dt[p_fisher < 1e-300, p_fisher := 1e-300]

dt[, score := -log10(p_fisher)]
dt[, score_cap := pmin(score, y_max)]

setorder(dt, chr_num, pos)
dt[, chr_parity := chr_num %% 2]

n <- nrow(dt)
k <- max(1, ceiling((top_pct / 100) * n))
dt[, rank_score := frank(-score, ties.method = "first")]
dt[, sig := rank_score <= k]
cut_score <- dt[order(-score)][k, score]

display_pair_names <- format_pair_name(minp_cols)
main_title <- paste0(
  "Manhattan diagram skupnih lokusov (Fisherjev test; zgornjih ",
  top_pct, " %; populacije = ",
  paste(display_pair_names, collapse = ", "), ")"
)

p_top <- make_track(
  dt[chr_num >= 1 & chr_num <= 20],
  cut_score,
  show_x_title = FALSE
)

p_bottom <- make_track(
  dt[chr_num >= 21 & chr_num <= 40],
  cut_score,
  show_x_title = TRUE
)

p_final <- (p_top / p_bottom) +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(
    title = main_title,
    theme = theme(plot.title = element_text(face = "bold", size = 12))
  )

pct_str <- gsub("\\.", "p", as.character(top_pct))
out_png <- paste0("common.fisher.manhattan.top", pct_str, "pct.2traka.png")
out_pdf <- paste0("common.fisher.manhattan.top", pct_str, "pct.2traka.pdf")
out_tsv <- paste0("common.fisher.top", pct_str, "pct.tsv")

ggsave(out_png, p_final, width = 16, height = 7, dpi = 200)
ggsave(out_pdf, p_final, width = 16, height = 7)

keep_cols <- c("chr", "pos", minp_cols, "p_fisher", "score")
fwrite(dt[sig == TRUE, ..keep_cols][order(-score)], out_tsv, sep = "\t")

cat("Wrote:\n", out_png, "\n", out_pdf, "\n", out_tsv, "\n", sep = "")
