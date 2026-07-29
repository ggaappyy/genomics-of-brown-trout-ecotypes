#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop(
    "Usage: baypass_pod_thresholds.R <real_summary> <pod_summary> ",
    "<output.tsv> <probability> [probability ...]"
  )
}

real_file <- args[[1]]
pod_file <- args[[2]]
output_file <- args[[3]]
probabilities <- as.numeric(args[4:length(args)])

if (any(!is.finite(probabilities)) || any(probabilities <= 0 | probabilities >= 1)) {
  stop("Probabilities must be between 0 and 1")
}

real <- fread(real_file)
pod <- fread(pod_file)

find_c2 <- function(x) {
  candidates <- grep("^C2($|\\.)", names(x), value = TRUE)
  if (length(candidates) != 1) {
    stop("Expected exactly one C2 column; found: ", paste(candidates, collapse = ", "))
  }
  candidates[[1]]
}

real_c2 <- find_c2(real)
pod_c2 <- find_c2(pod)
thresholds <- quantile(pod[[pod_c2]], probabilities, na.rm = TRUE, names = FALSE)

for (i in seq_along(probabilities)) {
  label <- paste0("outlier_pod_", gsub("\\.", "p", format(probabilities[[i]], trim = TRUE)))
  real[, (label) := get(real_c2) >= thresholds[[i]]]
  message(label, " threshold: ", thresholds[[i]])
}

fwrite(real, output_file, sep = "\t")
message("Wrote calibrated BayPass results to ", output_file)

