#!/usr/bin/env bash
set -euo pipefail

[[ $# -ge 2 ]] || {
  echo "Uporaba: $0 BASE REFERENCE_FASTA" >&2
  exit 2
}
BASE="$1"
BAMLIST_DIR="${BASE}/../Bamlists/Ecotype_specific"
REF="$2"
CANDIDATES="${BASE}/ecotype_allele_validation_corrected/results/candidate_alleles_baypass_9999_same_direction_4of4.tsv"
OUT="${BASE}/ecotype_allele_validation_corrected/bias_checks_chr18_ECR"

mkdir -p "${OUT}"
BAMS="${OUT}/all_8populations.bamlist.txt"
METADATA="${OUT}/sample_metadata.tsv"
BED="${OUT}/chr18_ECR_65_sites.bed"
VCF="${OUT}/chr18_ECR_65_sites_raw.vcf.gz"
COUNTS="${OUT}/chr18_ECR_65_sites_raw_allele_counts.tsv"
REGIONAL_DEPTH="${OUT}/chr18_ECR_depth_by_individual.tsv"
DEPTH_BINS="${OUT}/chr18_ECR_depth_1kb_by_individual.tsv"
LOG="${OUT}/extract_raw_counts.log"

CHR="chr18"
TARGET_START=36496390
TARGET_END=36519102
TARGET_WIDTH=$((TARGET_END - TARGET_START + 1))
LEFT_START=$((TARGET_START - TARGET_WIDTH))
LEFT_END=$((TARGET_START - 1))
RIGHT_START=$((TARGET_END + 1))
RIGHT_END=$((TARGET_END + TARGET_WIDTH))
PLOT_START=$((TARGET_START - 30000))
PLOT_END=$((TARGET_END + 30000))
BIN_SIZE=1000

for f in "${REF}" "${REF}.fai" "${CANDIDATES}"; do
  [[ -s "${f}" ]] || { echo "Manjka datoteka: ${f}" >&2; exit 1; }
done
command -v bcftools >/dev/null || { echo "bcftools ni v okolju" >&2; exit 1; }
command -v samtools >/dev/null || { echo "samtools ni v okolju" >&2; exit 1; }

: > "${BAMS}"
: > "${LOG}"
printf 'sample\tpopulation\tpair\tecotype\tbam\n' > "${METADATA}"
printf 'population\tpair\tecotype\tsample\tbam\tinterval\tn_bases\tmean_depth\tproportion_depth_0\tproportion_depth_ge1\tproportion_depth_ge3\tmax_depth\n' > "${REGIONAL_DEPTH}"
printf 'population\tpair\tecotype\tsample\tbam\tchr\tbin_start\tbin_end\tn_bases\tmean_depth\tproportion_depth_0\tproportion_depth_ge1\tproportion_depth_ge3\tmax_depth\n' > "${DEPTH_BINS}"

for population in bld_lac bld_riv boh_lac boh_riv swe_lac swe_riv swz_lac swz_riv; do
  pair="${population%%_*}"
  suffix="${population##*_}"
  [[ "${suffix}" == "lac" ]] && ecotype="lake" || ecotype="stream"
  bamlist="${BAMLIST_DIR}/${population}_bamlist.txt"
  [[ -s "${bamlist}" ]] || { echo "Manjka BAM-lista: ${bamlist}" >&2; exit 1; }

  while IFS= read -r bam; do
    [[ -z "${bam}" || "${bam}" =~ ^# ]] && continue
    [[ -s "${bam}" ]] || { echo "Manjka BAM: ${bam}" >&2; exit 1; }
    sample=$(samtools view -H "${bam}" | awk -F'\t' '
      $1=="@RG" {for(i=2;i<=NF;i++) if($i~/^SM:/){print substr($i,4); exit}}')
    if [[ -z "${sample}" ]]; then
      sample=$(basename "${bam}" .bam)
    fi
    printf '%s\n' "${bam}" >> "${BAMS}"
    printf '%s\t%s\t%s\t%s\t%s\n' "${sample}" "${population}" "${pair}" "${ecotype}" "${bam}" >> "${METADATA}"

    echo "Regionalna globina: ${population} ${sample}" >&2
    samtools depth -aa -q 20 -Q 20 \
      -r "${CHR}:${LEFT_START}-${RIGHT_END}" "${bam}" |
      awk -v OFS='\t' \
        -v population="${population}" -v pair="${pair}" -v ecotype="${ecotype}" \
        -v sample="${sample}" -v bam="${bam}" \
        -v left_end="${LEFT_END}" -v target_end="${TARGET_END}" '
        {
          pos=$2; d=$3
          interval=(pos<=left_end ? "left_flank" :
                    (pos<=target_end ? "chr18_ECR" : "right_flank"))
          n[interval]++; total[interval]+=d
          if(d==0) zero[interval]++
          if(d>=1) ge1[interval]++
          if(d>=3) ge3[interval]++
          if(d>maximum[interval]) maximum[interval]=d
        }
        END {
          labels[1]="left_flank"; labels[2]="chr18_ECR"; labels[3]="right_flank"
          for(i=1;i<=3;i++){
            x=labels[i]
            mean=(n[x] ? total[x]/n[x] : "NA")
            p0=(n[x] ? zero[x]/n[x] : "NA")
            p1=(n[x] ? ge1[x]/n[x] : "NA")
            p3=(n[x] ? ge3[x]/n[x] : "NA")
            print population,pair,ecotype,sample,bam,x,n[x],mean,p0,p1,p3,maximum[x]
          }
        }' >> "${REGIONAL_DEPTH}"

    echo "1-kb globina: ${population} ${sample}" >&2
    samtools depth -aa -q 20 -Q 20 \
      -r "${CHR}:${PLOT_START}-${PLOT_END}" "${bam}" |
      awk -v OFS='\t' \
        -v population="${population}" -v pair="${pair}" -v ecotype="${ecotype}" \
        -v sample="${sample}" -v bam="${bam}" -v chromosome="${CHR}" \
        -v region_start="${PLOT_START}" -v region_end="${PLOT_END}" \
        -v bin_size="${BIN_SIZE}" '
        {
          pos=$2; d=$3
          bs=region_start + int((pos-region_start)/bin_size)*bin_size
          be=bs+bin_size-1; if(be>region_end) be=region_end
          key=bs SUBSEP be
          n[key]++; total[key]+=d
          if(d==0) zero[key]++
          if(d>=1) ge1[key]++
          if(d>=3) ge3[key]++
          if(d>maximum[key]) maximum[key]=d
        }
        END {
          for(bs=region_start;bs<=region_end;bs+=bin_size){
            be=bs+bin_size-1; if(be>region_end) be=region_end
            key=bs SUBSEP be
            mean=(n[key] ? total[key]/n[key] : "NA")
            p0=(n[key] ? zero[key]/n[key] : "NA")
            p1=(n[key] ? ge1[key]/n[key] : "NA")
            p3=(n[key] ? ge3[key]/n[key] : "NA")
            print population,pair,ecotype,sample,bam,chromosome,bs,be,n[key],mean,p0,p1,p3,maximum[key]
          }
        }' >> "${DEPTH_BINS}"
  done < "${bamlist}"
done

[[ $(sort -u "${BAMS}" | wc -l) -eq 112 ]] || { echo "Pričakovanih je 112 BAM-ov" >&2; exit 1; }
[[ $(tail -n +2 "${METADATA}" | cut -f1 | sort -u | wc -l) -eq 112 ]] || {
  echo "Imena vzorcev niso enolična" >&2; exit 1;
}

awk -F'\t' 'BEGIN{OFS="\t"}
  NR==1 {
    for(i=1;i<=NF;i++){
      if($i=="region")r=i; if($i=="chromo")c=i; if($i=="position")p=i
    }
    next
  }
  $r=="cl554" {print $c,$p-1,$p}
' "${CANDIDATES}" | sort -k1,1 -k2,2n -u > "${BED}"

n_sites=$(wc -l < "${BED}")
if [[ ${n_sites} -ne 65 ]]; then
  echo "Pričakovanih je 65 pravilno preslikanih markerjev, najdenih ${n_sites}" >&2
  exit 1
fi

echo "Raw bcftools mpileup na ${n_sites} mestih" >&2
bcftools mpileup \
  --threads 8 \
  -f "${REF}" \
  -R "${BED}" \
  -b "${BAMS}" \
  -q 20 \
  -Q 20 \
  -I \
  -a FORMAT/AD,FORMAT/DP \
  -Oz \
  -o "${VCF}" 2>> "${LOG}"

bcftools index -f "${VCF}"
printf 'chr\tposition\tref\talt\tsample\tDP\tAD\n' > "${COUNTS}"
bcftools query -f '[%CHROM\t%POS\t%REF\t%ALT\t%SAMPLE\t%DP\t%AD\n]' "${VCF}" >> "${COUNTS}"

echo "[OK] Mesta: ${n_sites}"
echo "[OK] Raw alelne globine: ${COUNTS}"
echo "[OK] Regionalna globina: ${REGIONAL_DEPTH}"
echo "[OK] 1-kb globina: ${DEPTH_BINS}"
echo "[OK] Metapodatki: ${METADATA}"
