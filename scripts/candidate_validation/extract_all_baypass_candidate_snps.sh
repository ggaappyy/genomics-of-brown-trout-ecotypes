#!/usr/bin/env bash
set -euo pipefail

[[ $# -ge 2 ]] || {
  echo "Uporaba: $0 BASE PAIR_ROOT" >&2
  exit 2
}
BASE="$1"
PAIR_ROOT="$2"
HITS="${BASE}/viz/clusters_corrected/baypass_hits_9999_clustered.tsv"
OUT="${BASE}/ecotype_snp_validation_corrected"
MAF_OUT="${OUT}/mafs"
FST_OUT="${OUT}/fst"
mkdir -p "${MAF_OUT}" "${FST_OUT}"

[[ -s "${HITS}" ]] || { echo "Manjka: ${HITS}" >&2; exit 1; }

n_hits=$(awk 'END{print NR-1}' "${HITS}")
[[ ${n_hits} -eq 3923 ]] || {
  echo "Pričakovanih je 3923 popravljenih BayPass zadetkov, najdenih ${n_hits}" >&2
  exit 1
}

populations=(
  bld_lac bld_riv boh_lac boh_riv
  swe_lac swe_riv swz_lac swz_riv
)

echo "[1/2] Izvoz populacijskih MAF na 3923 kandidatnih koordinatah"
for pop in "${populations[@]}"; do
  source_maf="${BASE}/${pop}.allsnps.baypass.mafs.gz"
  target_maf="${MAF_OUT}/${pop}.baypass_9999.mafs.tsv"
  [[ -s "${source_maf}" ]] || { echo "Manjka: ${source_maf}" >&2; exit 1; }
  echo "MAF: ${pop}"

  awk -F'\t' -v OFS='\t' '
    NR==FNR {
      if (FNR==1) {
        for(i=1;i<=NF;i++){
          if($i=="MRK")m=i; if($i=="chr")c=i; if($i=="pos")p=i;
          if($i=="cluster_label")l=i
        }
        next
      }
      key=$c SUBSEP $p
      mrk[key]=$m; cluster[key]=$l
      next
    }
    FNR==1 {print $0,"MRK","cluster_label"; next}
    {
      key=$1 SUBSEP $2
      if(key in mrk) print $0,mrk[key],cluster[key]
    }
  ' "${HITS}" <(zcat "${source_maf}") > "${target_maf}"
done

echo "[2/2] Izvoz site-wise FST na kandidatnih koordinatah"
fst_table="${FST_OUT}/baypass_9999_site_fst.tsv"
printf 'pair\tMRK\tcluster_label\tchr\tpos\tA\tB\tfst\n' > "${fst_table}"

mapfile -t chromosomes < <(
  awk -F'\t' '
    NR==1 {for(i=1;i<=NF;i++) if($i=="chr") c=i; next}
    {seen[$c]=1}
    END {for(x in seen) print x}
  ' "${HITS}" | sort -V
)

for pair in bld boh swe swz; do
  pair_dir="${PAIR_ROOT}/loco-pipe_FINAL_${pair}"
  mapfile -t rsfs_candidates < <(
    find "${pair_dir}/.snakemake/conda" -path '*/bin/realSFS' -type f 2>/dev/null
  )
  [[ ${#rsfs_candidates[@]} -ge 1 ]] || {
    echo "realSFS ni najden za ${pair}: ${pair_dir}" >&2
    exit 1
  }
  rsfs="${rsfs_candidates[0]}"

  for chr in "${chromosomes[@]}"; do
    idx="${pair_dir}/angsd/get_fst/lacustrine.riverine.${chr}.alpha_beta.fst.idx"
    [[ -s "${idx}" ]] || { echo "Manjka: ${idx}" >&2; exit 1; }
    echo "FST: ${pair} ${chr}"

    awk -F'\t' -v OFS='\t' -v wanted_chr="${chr}" -v pair="${pair}" '
      NR==FNR {
        if(FNR==1){
          for(i=1;i<=NF;i++){
            if($i=="MRK")m=i; if($i=="chr")c=i; if($i=="pos")p=i;
            if($i=="cluster_label")l=i
          }
          next
        }
        if($c==wanted_chr){mrk[$p]=$m; cluster[$p]=$l}
        next
      }
      NF>=4 && $1==wanted_chr && ($2 in mrk) {
        value=($4 != 0 ? $3/$4 : "NA")
        print pair,mrk[$2],cluster[$2],$1,$2,$3,$4,value
      }
    ' "${HITS}" <("${rsfs}" fst print "${idx}" 2>/dev/null) >> "${fst_table}"
  done
done

echo "[OK] Kandidatni MAF: ${MAF_OUT}"
echo "[OK] Kandidatni FST: ${fst_table}"
