#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 3 ]]; then
  echo "Usage: run_baypass_c2.sh <g_baypass> <baypass_8pops.geno> <ecotype_8pops.contrast>" >&2
  exit 1
fi

baypass_bin=$1
geno_file=$2
contrast_file=$3

for seed in 1 2 3; do
  "${baypass_bin}" \
    -gfile "${geno_file}" \
    -contrastfile "${contrast_file}" \
    -outprefix "c2_8pops_run${seed}" \
    -nthreads 30 \
    -seed "${seed}"
done
