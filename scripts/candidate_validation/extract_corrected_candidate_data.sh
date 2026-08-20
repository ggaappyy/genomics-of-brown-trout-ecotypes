#!/usr/bin/env bash
set -euo pipefail

[[ $# -ge 2 ]] || {
  echo "Uporaba: $0 BASE PAIR_ROOT" >&2
  exit 2
}
BASE="$1"
PAIR_ROOT="$2"
REGIONS="${BASE}/viz/clusters_corrected/baypass_hits_9999_clustered_strong_n50.tsv"
OUT="${BASE}/ecotype_allele_validation_corrected"
MAF_OUT="${OUT}/mafs"
FST_OUT="${OUT}/fst"

mkdir -p "${MAF_OUT}" "${FST_OUT}"

if [[ ! -s "${REGIONS}" ]]; then
  echo "Manjka datoteka popravljenih regij: ${REGIONS}" >&2
  exit 1
fi

populations=(
  bld_lac bld_riv boh_lac boh_riv
  swe_lac swe_riv swz_lac swz_riv
)

echo "[1/2] Ponovni izvoz populacijskih MAF za popravljene intervale"
for pop in "${populations[@]}"; do
  source_maf="${BASE}/${pop}.allsnps.baypass.mafs.gz"
  target_maf="${MAF_OUT}/${pop}.candidate_regions.mafs.tsv"
  if [[ ! -s "${source_maf}" ]]; then
    echo "Manjka MAF: ${source_maf}" >&2
    exit 1
  fi
  echo "MAF: ${pop}"
  awk -F'\t' -v OFS='\t' '
    NR==FNR {
      if (FNR==1) {
        for (i=1; i<=NF; i++) {
          if ($i=="cluster_label") c=i
          if ($i=="chr") h=i
          if ($i=="start") s=i
          if ($i=="end") e=i
        }
        next
      }
      n++
      label[n]=$c; chrom[n]=$h; start[n]=$s+0; end[n]=$e+0
      next
    }
    FNR==1 { print $0, "region"; next }
    {
      for (j=1; j<=n; j++) {
        if ($1==chrom[j] && $2>=start[j] && $2<=end[j]) {
          print $0, label[j]
          break
        }
      }
    }
  ' "${REGIONS}" <(zcat "${source_maf}") > "${target_maf}"
done

echo "[2/2] Ponovni izvoz site-wise FST za popravljene intervale"
fst_table="${FST_OUT}/candidate_regions_site_fst.tsv"
printf 'pair\tregion\tchr\tpos\tA\tB\tfst\n' > "${fst_table}"

for pair in bld boh swe swz; do
  pair_dir="${PAIR_ROOT}/loco-pipe_FINAL_${pair}"
  mapfile -t rsfs_candidates < <(find "${pair_dir}/.snakemake/conda" -path '*/bin/realSFS' -type f 2>/dev/null)
  if [[ ${#rsfs_candidates[@]} -lt 1 ]]; then
    echo "realSFS ni najden za ${pair}: ${pair_dir}" >&2
    exit 1
  fi
  rsfs="${rsfs_candidates[0]}"

  while IFS=$'\t' read -r region chr start end; do
    [[ "${region}" == "cluster_label" ]] && continue
    idx="${pair_dir}/angsd/get_fst/lacustrine.riverine.${chr}.alpha_beta.fst.idx"
    if [[ ! -s "${idx}" ]]; then
      echo "Manjka FST indeks: ${idx}" >&2
      exit 1
    fi
    echo "FST: ${pair} ${region} ${chr}:${start}-${end}"
    "${rsfs}" fst print "${idx}" -r "${chr}:${start}-${end}" 2>/dev/null |
      awk -v OFS='\t' -v pair="${pair}" -v region="${region}" '
        NF>=4 && $2 ~ /^[0-9]+$/ && $3 ~ /^[-+0-9.eE]+$/ && $4 ~ /^[-+0-9.eE]+$/ {
          fst=($4 != 0 ? $3/$4 : "NA")
          print pair, region, $1, $2, $3, $4, fst
        }
      ' >> "${fst_table}"
  done < <(
    awk -F'\t' 'BEGIN{OFS="\t"}
      NR==1 {for(i=1;i<=NF;i++){if($i=="cluster_label")c=i;if($i=="chr")h=i;if($i=="start")s=i;if($i=="end")e=i}; print "cluster_label","chr","start","end"; next}
      {print $c,$h,$s,$e}
    ' "${REGIONS}"
  )
done

echo "[OK] MAF izhodi: ${MAF_OUT}"
echo "[OK] FST tabela: ${fst_table}"
