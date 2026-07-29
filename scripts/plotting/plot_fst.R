#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(zoo)
})

# ---- vhodne datoteke ----
files <- c(
  bld = "bld_lacustrine.riverine.100snp_window.tsv",
  boh = "boh_lacustrine.riverine.100snp_window.tsv",
  swe = "swe_lacustrine.riverine.100snp_window.tsv",
  swz = "swz_lacustrine.riverine.100snp_window.tsv"
)

out_png <- "fst_manhattan_100snp_1x4_sl.png"
out_pdf <- "fst_manhattan_100snp_1x4_sl.pdf"

# ---- branje podatkov ----
lst <- lapply(names(files), function(nm){
  dt <- fread(files[[nm]])
  setnames(dt, old = "lg", new = "chr")
  dt[, pair := nm]
  dt
})
dt <- rbindlist(lst, use.names = TRUE, fill = TRUE)

# ---- številčna oznaka kromosoma ----
dt[, chr_num := as.integer(gsub("[^0-9]", "", chr))]

# Razvrstitev kromosomov po številkah.
setorder(dt, chr_num, pos)

# Faktor z ravnmi v številčnem vrstnem redu.
chr_levels <- unique(dt$chr[order(dt$chr_num)])
dt[, chr := factor(chr, levels = chr_levels)]

# ---- dolžine kromosomov (skupne za vse pare) ----
chr_sizes <- dt[, .(chr_len = max(end_pos, na.rm = TRUE)), by = chr][
  order(as.integer(gsub("[^0-9]", "", chr)))
]

chr_sizes[, offset := c(0, cumsum(as.numeric(chr_len))[-.N])]
chr_sizes[, chr_center := offset + chr_len / 2]
dt <- merge(dt, chr_sizes[, .(chr, offset, chr_center)], by = "chr", all.x = TRUE)

# Kumulativni položaj na osi x.
dt[, cum_pos := offset + pos]

# Drseče povprečje.
setorder(dt, pair, cum_pos)
dt[, fst_roll := zoo::rollmean(fst, k = 200, fill = NA, align = "center"), by = pair]

# Izmenični barvi kromosomov.
chr_sizes[, chr_alt := as.integer(factor(chr)) %% 2]
dt <- merge(dt, chr_sizes[, .(chr, chr_alt)], by = "chr", all.x = TRUE)

# Slovenske oznake panelov.
lab_pair <- c(
  bld = "Bled (jezerska in rečna populacija)",
  boh = "Bohinj (jezerska in rečna populacija)",
  swe = "Švedska (jezerska in rečna populacija)",
  swz = "Švica (jezerska in rečna populacija)"
)
dt[, pair_lab := factor(
  pair,
  levels = names(files),
  labels = unname(lab_pair[names(files)])
)]

# Enaka lestvica y v vseh panelih.
y_max <- max(dt$fst, na.rm = TRUE)

p <- ggplot(dt, aes(x = cum_pos, y = fst)) +
  geom_point(aes(color = factor(chr_alt)), size = 0.35, alpha = 0.8) +
  geom_line(
    aes(y = fst_roll),
    color = "blue",
    linewidth = 0.8,
    na.rm = TRUE
  ) +
  scale_color_manual(values = c("0" = "grey35", "1" = "grey70"), guide = "none") +
  facet_wrap(~pair_lab, ncol = 1, scales = "fixed") +
  scale_x_continuous(
    breaks = chr_sizes$chr_center,
    labels = gsub("^chr0?", "chr", as.character(chr_sizes$chr)),
    expand = c(0.005, 0.005)
  ) +
  coord_cartesian(ylim = c(0, y_max)) +
  labs(x = "Genom (kromosomi)", y = expression(F[ST])) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "white"),
    strip.text = element_text(size = 10),
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 7),
    plot.margin = margin(5.5, 5.5, 5.5, 5.5)
  )

ggsave(out_png, p, width = 16, height = 12, dpi = 300)
ggsave(out_pdf, p, width = 16, height = 12, device = cairo_pdf)

message("Datoteki sta zapisani: ", out_png, " in ", out_pdf)
