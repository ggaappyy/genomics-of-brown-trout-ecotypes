#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)

base_dir   <- "/data1/home/gasperr/loco-pipe_FINAL_pairs"
tags       <- c("bld", "boh", "swe", "swz")
ecotypes   <- c("lacustrine","riverine")
win_tag    <- "10000window_10000step"
out_prefix <- paste0("tajimaD_contrast_", win_tag, "_pairs_sl")
roll_k     <- 201
point_size <- 0.25

if (length(args) >= 1) win_tag    <- args[1]
if (length(args) >= 2) out_prefix <- args[2]
if (length(args) >= 3) roll_k     <- as.integer(args[3])

read_theta_pestpg <- function(f, pair_tag, eco) {
  finalize_dt <- function(dt) {
    if (ncol(dt) < 13) return(data.table())

    dt <- cbind(dt[, 1:12], nSites_raw = dt[[ncol(dt)]])
    setnames(dt, c("win","Chr","WinCenter","tW","tP","tF","tH","tL",
                   "Tajima","fuf","fudfayh","zeng","nSites"))

    for (j in names(dt)) dt[[j]] <- gsub("\r", "", dt[[j]])

    dt[, Chr := trimws(Chr)]
    dt[, chr_num := suppressWarnings(as.integer(gsub("^chr", "", Chr)))]

    num_cols <- c("WinCenter","tW","tP","tF","tH","tL","Tajima","fuf","fudfayh","zeng","nSites")
    for (cc in num_cols) {
      x <- trimws(dt[[cc]])
      x <- ifelse(tolower(x) %in% c("nan","-nan","na","-na","inf","-inf"), NA, x)
      dt[[cc]] <- suppressWarnings(as.numeric(x))
    }

    dt[, pair := pair_tag]
    dt[, ecotype := eco]
    dt
  }

  dt1 <- tryCatch(
    fread(f, header = FALSE, skip = 1, sep = "\t", quote = "", fill = TRUE, showProgress = FALSE),
    error = function(e) NULL
  )
  if (!is.null(dt1) && ncol(dt1) >= 13) return(finalize_dt(dt1))

  lines <- readLines(f, warn = FALSE)
  lines <- lines[!grepl("^#", lines)]
  lines <- gsub("\r", "", lines)
  lines <- trimws(lines)
  lines <- lines[nzchar(lines)]
  if (length(lines) == 0) return(data.table())

  spl <- strsplit(lines, "\\s+")
  has_chr <- vapply(spl, function(x) any(grepl("^chr[0-9]+$", x)), logical(1))
  spl <- spl[has_chr]
  if (length(spl) == 0) return(data.table())

  rows <- lapply(spl, function(x) {
    i <- which(grepl("^chr[0-9]+$", x))[1]
    if (is.na(i) || length(x) < i + 10) return(NULL)
    c(
      win      = if (i > 1) x[i-1] else NA_character_,
      Chr      = x[i],
      WinCenter= x[i+1],
      tW       = x[i+2],
      tP       = x[i+3],
      tF       = x[i+4],
      tH       = x[i+5],
      tL       = x[i+6],
      Tajima   = x[i+7],
      fuf      = x[i+8],
      fudfayh  = x[i+9],
      zeng     = x[i+10],
      nSites   = x[length(x)]
    )
  })
  rows <- rows[!vapply(rows, is.null, logical(1))]
  if (length(rows) == 0) return(data.table())

  finalize_dt(as.data.table(do.call(rbind, rows)))
}

# collect
x <- list()
for (tag in tags) {
  theta_dir <- file.path(base_dir, paste0("loco-pipe_FINAL_", tag), "angsd", "get_theta")
  for (eco in ecotypes) {
    pattern <- paste0("^", eco, "\\.chr[0-9]+\\.", win_tag, "\\.thetas\\.pestPG$")
    files <- list.files(theta_dir, pattern = pattern, full.names = TRUE)
    if (length(files) == 0) {
      warning("No files for tag=", tag, " eco=", eco, " in: ", theta_dir)
      next
    }
    message("Reading ", length(files), " files for ", tag, " / ", eco)
    for (f in files) x[[length(x) + 1]] <- read_theta_pestpg(f, tag, eco)
  }
}

dt <- rbindlist(x, use.names = TRUE, fill = TRUE)
message("Combined rows (raw): ", nrow(dt))
if (nrow(dt) == 0) stop("Nothing parsed at all.")

dt <- dt[!is.na(chr_num) & !is.na(WinCenter) & !is.na(Tajima) & !is.na(nSites)]
dt <- dt[nSites > 0]
message("Rows after filtering: ", nrow(dt))
if (nrow(dt) == 0) stop("After filtering, no data left.")

keep <- dt[, .(pair, ecotype, Chr, chr_num, WinCenter, Tajima, nSites)]
wide <- dcast(
  keep,
  pair + Chr + chr_num + WinCenter ~ ecotype,
  value.var = c("Tajima", "nSites")
)

wide <- wide[
  !is.na(Tajima_lacustrine) & !is.na(Tajima_riverine) &
  !is.na(nSites_lacustrine) & !is.na(nSites_riverine)
]

wide[, tajima_diff := Tajima_riverine - Tajima_lacustrine]
wide[, dominant_ecotype := fifelse(tajima_diff > 0, "riverine",
                            fifelse(tajima_diff < 0, "lacustrine", "equal"))]

chr_len <- wide[, .(chr_len = max(WinCenter, na.rm = TRUE)), by = chr_num][order(chr_num)]
chr_len <- chr_len[is.finite(chr_len) & chr_len > 0]
chr_len[, offset := as.numeric(cumsum(shift(chr_len, fill = 0)))]
chr_len[, chr_center := offset + chr_len / 2]
chr_len[, chr_label := paste0("chr", sprintf("%02d", chr_num))]

wide <- merge(wide, chr_len[, .(chr_num, offset)], by = "chr_num", all.x = TRUE)
wide <- wide[!is.na(offset)]
wide[, cumpos := as.numeric(WinCenter) + offset]
wide[, chr_band := ifelse(chr_num %% 2 == 0, "even", "odd")]

setorder(wide, pair, cumpos)
wide[, tajima_diff_roll := frollmean(tajima_diff, n = roll_k, align = "center", na.rm = TRUE), by = pair]
panel_labels <- c(
  bld = "Bled",
  boh = "Bohinj",
  swe = "Švedska",
  swz = "Švica"
)
wide[, panel := factor(pair, levels = names(panel_labels), labels = unname(panel_labels))]

out_tsv <- paste0(out_prefix, ".tsv")
fwrite(wide[order(pair, chr_num, WinCenter)], out_tsv, sep = "\t", quote = FALSE, na = "NA")

p <- ggplot(wide, aes(x = cumpos, y = tajima_diff)) +
  geom_point(aes(color = chr_band), size = point_size, alpha = 0.8) +
  geom_line(aes(y = tajima_diff_roll), linewidth = 0.4, alpha = 0.9) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  facet_wrap(~ panel, ncol = 1, scales = "free_y") +
  scale_x_continuous(
    breaks = chr_len$chr_center,
    labels = chr_len$chr_label,
    expand = expansion(mult = c(0.005, 0.01))
  ) +
  labs(
    x = "Kromosom",
    y = expression(Delta~"Tajimov D (rečna - jezerska)"),
    title = paste0("Razlika v Tajimovem D med ekotipoma (okna: ", win_tag, ")"),
    subtitle = "Negativne vrednosti = večji Tajimov D pri jezerskem ekotipu; pozitivne vrednosti = večji Tajimov D pri rečnem ekotipu"
  ) +
  theme_bw(base_size = 10) +
  theme(
    legend.position = "none",
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(size = 6),
    strip.background = element_rect(fill = "grey95"),
    strip.text = element_text(face = "bold"),
    panel.spacing = unit(0.6, "lines")
  )

png_file <- paste0(out_prefix, ".png")
pdf_file <- paste0(out_prefix, ".pdf")

ggsave(png_file, p, width = 16, height = 12, dpi = 320)
ggsave(pdf_file, p, width = 16, height = 12, device = cairo_pdf)

message("Wrote: ", png_file, ", ", pdf_file, " and ", out_tsv)

