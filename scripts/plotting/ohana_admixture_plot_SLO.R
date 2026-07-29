#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

# -----------------------
# NASTAVITVE
# -----------------------
base_dir <- "/data1/home/gasperr/loco-pipe_FINAL_pairs/OHANA_plots"
pairs <- c("bld", "boh", "swe", "swz")
Ks <- c(2, 3, 4)

pair_titles <- c(
  bld = "Bled",
  boh = "Bohinj",
  swe = "Švedska",
  swz = "Švica"
)

ecotype_labels <- c(
  lacustrine = "Jezerski",
  riverine   = "Potočni"
)

# -----------------------
# POMOŽNE FUNKCIJE
# -----------------------

`%||%` <- function(a, b) if (!is.null(a) && !is.na(a) && nzchar(a)) a else b

read_qmatrix <- function(path) {
  # OHANA q.matrix se začne z vrstico: "<N> <K>", sledijo N vrstice s K vrednostmi
  lines <- readLines(path)
  header <- strsplit(trimws(lines[1]), "\\s+")[[1]]
  n <- as.integer(header[1])
  k <- as.integer(header[2])

  mat <- fread(text = paste(lines[-1], collapse = "\n"), header = FALSE)
  setnames(mat, paste0("Q", seq_len(k)))

  if (nrow(mat) != n) {
    warning("Neujemanje števila vrstic v ", path, " (pričakovano ", n, ", dobljeno ", nrow(mat), ")")
  }
  if (ncol(mat) != k) {
    warning("Neujemanje števila stolpcev v ", path, " (pričakovano ", k, ", dobljeno ", ncol(mat), ")")
  }
  mat
}

validate_q <- function(dt_long, pair_id, k) {
  # dt_long vsebuje stolpce: q, sample_name, ecotype, sample_order, cluster, K

  dt_long[, q := as.numeric(q)]

  bad <- dt_long[is.na(q) | q < -1e-12 | q > 1 + 1e-12]
  if (nrow(bad) > 0) {
    out <- sprintf("OHANA_bad_q_%s_K%d.tsv", pair_id, k)
    fwrite(bad, out, sep = "\t")
    warning(sprintf("%s K=%d: %d problematičnih vrstic (zapisano v %s)", pair_id, k, nrow(bad), out))
  }

  # majhne numerične presežke zaradi zaokroževanja omejimo na interval [0,1]
  dt_long[, q := pmin(1, pmax(0, q))]

  if (anyNA(dt_long$q)) {
    out2 <- sprintf("OHANA_NA_q_%s_K%d.tsv", pair_id, k)
    fwrite(dt_long[is.na(q)], out2, sep = "\t")
    stop(sprintf("%s K=%d: vrednosti NA ostanejo po pretvorbi v numerični format (zapisano v %s).", pair_id, k, out2))
  }

  dt_long
}

make_pair_plot <- function(pair_id) {
  st_path <- file.path(base_dir, paste0("sample_table_", pair_id, ".tsv"))
  if (!file.exists(st_path)) stop("Manjka tabela vzorcev: ", st_path)

  st <- fread(st_path)
  if (!all(c("sample_name", "ecotype") %in% names(st))) {
    stop("Tabela vzorcev mora vsebovati stolpca: sample_name, ecotype. Najdeni stolpci: ", paste(names(st), collapse = ", "))
  }

  # ohranimo točen vrstni red iz datoteke, ker mora ustrezati vrstnemu redu OHANA inputa
  st[, ecotype := trimws(tolower(ecotype))]
  st[, sample_order := .I]

  # vrstni red: najprej jezerski, nato rečni ekotip
  st[, ecotype := factor(ecotype, levels = c("lacustrine", "riverine"))]

  # položaji oznak za ekotipe pod stolpci
  label_df <- st[, .(
    xmin = min(sample_order),
    xmax = max(sample_order)
  ), by = ecotype]

  label_df[, xmid := (xmin + xmax) / 2]
  label_df[, ecotype_label := ecotype_labels[as.character(ecotype)]]

  all_long <- list()

  for (k in Ks) {
    q_path <- file.path(base_dir, pair_id, sprintf("combined.subsetted.k%d.q.matrix", k))
    if (!file.exists(q_path)) stop("Manjka q.matrix: ", q_path)

    q <- read_qmatrix(q_path)

    if (nrow(q) != nrow(st)) {
      stop("Neujemanje števila vrstic za par=", pair_id, " K=", k,
           " : sample_table=", nrow(st), " qmatrix=", nrow(q),
           ". Preveri vrstni red vzorcev / vhodno listo.")
    }

    dt <- cbind(st[, .(sample_name, ecotype, sample_order)], q)
    dt[, K := factor(paste0("K = ", k), levels = paste0("K = ", Ks))]

    long <- melt(
      dt,
      id.vars = c("sample_name", "ecotype", "sample_order", "K"),
      variable.name = "cluster",
      value.name = "q"
    )

    # preveri, omeji in ustavi, če ostanejo NA vrednosti
    long <- validate_q(long, pair_id = pair_id, k = k)

    # vrstni red komponent: Q1..Qk
    long[, cluster := factor(cluster, levels = paste0("Q", 1:k))]

    all_long[[length(all_long) + 1]] <- long
  }

  plot_dt <- rbindlist(all_long)

  # ločnica med jezerskim in rečnim ekotipom
  has_lac <- any(st$ecotype == "lacustrine")
  has_riv <- any(st$ecotype == "riverine")

  divider_df <- NULL
  if (has_lac && has_riv) {
    last_lac <- max(st[ecotype == "lacustrine", sample_order])
    divider_df <- data.table(xdiv = last_lac + 0.5)
  }

  # osnovna kontrola kakovosti za posamezen par
  qa <- plot_dt[, .(
    n = .N,
    n_na = sum(!is.finite(q)),
    min_q = suppressWarnings(min(q, na.rm = TRUE)),
    max_q = suppressWarnings(max(q, na.rm = TRUE))
  )]
  message(sprintf("QA %s: n=%d  ne-končne=%d  min=%.6g  max=%.6g",
                  pair_id, qa$n, qa$n_na, qa$min_q, qa$max_q))

  if (qa$n_na > 0) {
    fwrite(plot_dt[!is.finite(q)], file = sprintf("OHANA_nonfinite_%s.tsv", pair_id), sep = "\t")
    stop("Zaznane so ne-končne vrednosti q za ", pair_id, " (zapisano v OHANA_nonfinite_", pair_id, ".tsv)")
  }

  ggplot(plot_dt, aes(x = sample_order, y = q, fill = cluster)) +
    geom_col(width = 1, color = "black", linewidth = 0.2) +
    facet_wrap(~K, nrow = 1) +

    # ločnica med ekotipoma
    { if (!is.null(divider_df)) geom_vline(
        data = divider_df,
        aes(xintercept = xdiv),
        inherit.aes = FALSE,
        linetype = "dashed",
        linewidth = 0.6
      ) } +

    # oznake ekotipov pod stolpci
    geom_text(
      data = label_df,
      aes(x = xmid, y = -0.05, label = ecotype_label),
      inherit.aes = FALSE,
      fontface = "bold",
      size = 4
    ) +

    scale_y_continuous(expand = c(0, 0)) +
    coord_cartesian(ylim = c(0, 1), clip = "off") +

    labs(
      title = pair_titles[[pair_id]] %||% pair_id,
            y = "Delež genetske komponente (Q)",
            x = NULL
    ) +

    theme_bw(base_size = 12) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      strip.background = element_rect(fill = "grey95"),
      strip.text = element_text(face = "bold"),
      plot.title = element_text(face = "bold"),
      legend.position = "none",
      plot.margin = margin(10, 10, 30, 10)
    )
}

# -----------------------
# GLAVNI DEL
# -----------------------
plots <- list()

for (p in pairs) {
  message("Rišem: ", p)
  pp <- make_pair_plot(p)
  plots[[p]] <- pp

  ggsave(file.path(base_dir, paste0("admixture_", p, "_K234_SLO.pdf")),
         pp, width = 10, height = 3.2, units = "in")
  ggsave(file.path(base_dir, paste0("admixture_", p, "_K234_SLO.png")),
         pp, width = 10, height = 3.2, units = "in", dpi = 300)
}

combined <- (plots[["bld"]] | plots[["boh"]]) /
            (plots[["swe"]] | plots[["swz"]]) +
  plot_annotation(
    title = "OHANA analiza genetske strukture po ekotipskih parih",
    subtitle = "Prikaz deležev genetskih komponent pri K = 2, K = 3 in K = 4"
  ) &
  theme(
    plot.title = element_text(face = "bold", size = 16),
    plot.subtitle = element_text(size = 12)
  )

ggsave(file.path(base_dir, "admixture_ALLpairs_K234_combined_SLO.pdf"),
       combined, width = 14, height = 8, units = "in")
ggsave(file.path(base_dir, "admixture_ALLpairs_K234_combined_SLO.png"),
       combined, width = 14, height = 8, units = "in", dpi = 300)

message("Končano.")
