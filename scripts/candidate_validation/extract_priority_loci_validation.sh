#!/usr/bin/env bash
set -euo pipefail

[[ $# -ge 2 ]] || {
  echo "Uporaba: $0 BASE REFERENCE_FASTA" >&2
  exit 2
}
BASE="$1"
REF="$2"
BAMLIST_DIR="${BASE}/../Bamlists/Ecotype_specific"
TARGET_DIR="${BASE}/ecotype_snp_validation_corrected/followup_targets"
PRIORITY="${TARGET_DIR}/priority_6_multimarker_loci.tsv"
QC_SNPS="${BASE}/ecotype_snp_validation_corrected/results/baypass_9999_all_snps_qc80.tsv"
OUT="${BASE}/ecotype_snp_validation_corrected/priority_loci_validation"

mkdir -p "${OUT}"

LOCI="${OUT}/priority_5_new_loci.tsv"
CANDIDATES="${OUT}/priority_5_same_direction_candidate_snps.tsv"
BED="${OUT}/priority_5_candidate_sites.bed"
BAMS="${OUT}/all_8populations.bamlist.txt"
METADATA="${OUT}/sample_metadata.tsv"
DEPTH="${OUT}/priority_5_depth_by_individual.tsv"
SNP_DEPTH="${OUT}/priority_5_candidate_snp_depth.tsv"
VCF="${OUT}/priority_5_sites_raw.vcf.gz"
COUNTS="${OUT}/priority_5_sites_raw_allele_counts.tsv"
LOG="${OUT}/extraction.log"

for file in "${REF}" "${REF}.fai" "${PRIORITY}" "${QC_SNPS}"; do
  [[ -s "${file}" ]] || { echo "Manjka: ${file}" >&2; exit 1; }
done
command -v samtools >/dev/null || { echo "samtools ni v okolju" >&2; exit 1; }
command -v bcftools >/dev/null || { echo "bcftools ni v okolju" >&2; exit 1; }

# Standardized target table. chr18-ECR is excluded because it was already validated.
awk -F'\t' -v OFS='\t' '
  NR==1 {
    for(i=1;i<=NF;i++){
      if($i=="cluster_label")l=i; if($i=="display_region")d=i;
      if($i=="cluster_chr")c=i; if($i=="cluster_start")s=i;
      if($i=="cluster_end")e=i
    }
    print "locus","display_region","chr","target_start","target_end",
          "left_start","left_end","right_start","right_end"
    next
  }
  $l!="cl554" {
    width=$e-$s+1
    left_start=$s-width; if(left_start<1) left_start=1
    print $l,$d,$c,$s,$e,left_start,$s-1,$e+1,$e+width
  }
' "${PRIORITY}" > "${LOCI}"

[[ $(awk 'END{print NR-1}' "${LOCI}") -eq 5 ]] || {
  echo "Pričakovanih je pet novih lokusov" >&2; exit 1;
}

# Use every QC80 BayPass SNP with a concordant 4/4 direction in the five loci.
awk -F'\t' -v OFS='\t' '
  NR==FNR {
    if(FNR==1){for(i=1;i<=NF;i++)if($i=="locus")l=i; next}
    wanted[$l]=1; next
  }
  FNR==1 {
    for(i=1;i<=NF;i++){
      if($i=="cluster_label")l=i; if($i=="display_region")d=i;
      if($i=="chr")c=i; if($i=="pos")p=i; if($i=="MRK")m=i;
      if($i=="major")maj=i; if($i=="minor")min=i; if($i=="ref")r=i;
      if($i=="lake_enriched_allele")la=i; if($i=="stream_enriched_allele")sa=i;
      if($i=="same_direction_4of4")sd=i; if($i=="min_abs_delta")delta=i;
      if($i=="C2")c2=i
    }
    print "locus","display_region","chr","position","MRK","major","minor","reference",
          "lake_enriched_allele","stream_enriched_allele","min_abs_delta","C2"
    next
  }
  ($l in wanted) && $sd=="TRUE" {
    print $l,$d,$c,$p,$m,$maj,$min,$r,$la,$sa,$delta,$c2
  }
' "${LOCI}" "${QC_SNPS}" > "${CANDIDATES}"

awk -F'\t' -v OFS='\t' 'NR>1{print $3,$4-1,$4}' "${CANDIDATES}" |
  sort -k1,1V -k2,2n -u > "${BED}"

n_sites=$(wc -l < "${BED}")
[[ ${n_sites} -eq 56 ]] || {
  echo "Pričakovanih je 56 skladnih kandidatnih mest v petih lokusih, najdenih ${n_sites}" >&2
  exit 1
}

: > "${BAMS}"
: > "${LOG}"
printf 'sample\tpopulation\tpair\tecotype\tbam\n' > "${METADATA}"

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
      $1=="@RG"{for(i=2;i<=NF;i++)if($i~/^SM:/){print substr($i,4); exit}}')
    [[ -n "${sample}" ]] || sample=$(basename "${bam}" .bam)
    printf '%s\n' "${bam}" >> "${BAMS}"
    printf '%s\t%s\t%s\t%s\t%s\n' \
      "${sample}" "${population}" "${pair}" "${ecotype}" "${bam}" >> "${METADATA}"
  done < "${bamlist}"
done

[[ $(sort -u "${BAMS}" | wc -l) -eq 112 ]] || { echo "Pričakovanih je 112 BAM-ov" >&2; exit 1; }
[[ $(tail -n +2 "${METADATA}" | cut -f1 | sort -u | wc -l) -eq 112 ]] || {
  echo "Imena vzorcev niso enolična" >&2; exit 1;
}

printf 'locus\tdisplay_region\tpopulation\tpair\tecotype\tsample\tbam\tinterval\tn_bases\tmean_depth\tproportion_depth_0\tproportion_depth_ge1\tproportion_depth_ge3\tmax_depth\n' > "${DEPTH}"
printf 'locus\tdisplay_region\tpopulation\tpair\tecotype\tsample\tbam\tchr\tposition\tdepth\n' > "${SNP_DEPTH}"

echo "[1/2] Globina petih novih lokusov pri 112 osebkih" >&2
while IFS=$'\t' read -r locus display chr target_start target_end left_start left_end right_start right_end; do
  [[ "${locus}" == "locus" ]] && continue
  full_start="${left_start}"
  full_end="${right_end}"

  tail -n +2 "${METADATA}" | while IFS=$'\t' read -r sample population pair ecotype bam; do
    echo "Depth: ${locus} ${population} ${sample}" >&2
    samtools depth -aa -q 20 -Q 20 -r "${chr}:${full_start}-${full_end}" "${bam}" |
      awk -v OFS='\t' \
          -v locus="${locus}" -v display="${display}" \
          -v population="${population}" -v pair="${pair}" -v ecotype="${ecotype}" \
          -v sample="${sample}" -v bam="${bam}" \
          -v chr="${chr}" -v target_start="${target_start}" -v target_end="${target_end}" \
          -v candidate_file="${CANDIDATES}" -v snp_output="${SNP_DEPTH}" '
        BEGIN {
          FS=OFS="\t"
          while((getline line < candidate_file)>0){
            split(line,x,"\t")
            if(x[1]==locus) candidate[x[3] SUBSEP x[4]]=1
          }
          close(candidate_file)
        }
        {
          pos=$2; value=$3
          if(pos<target_start) interval="left_flank"
          else if(pos<=target_end) interval="target"
          else interval="right_flank"
          n[interval]++; total[interval]+=value
          if(value==0) zero[interval]++
          if(value>=1) ge1[interval]++
          if(value>=3) ge3[interval]++
          if(value>maximum[interval]) maximum[interval]=value
          if(($1 SUBSEP pos) in candidate)
            print locus,display,population,pair,ecotype,sample,bam,$1,pos,value >> snp_output
        }
        END {
          labels[1]="left_flank"; labels[2]="target"; labels[3]="right_flank"
          for(i=1;i<=3;i++){
            z=labels[i]
            mean=(n[z]?total[z]/n[z]:"NA")
            p0=(n[z]?zero[z]/n[z]:"NA")
            p1=(n[z]?ge1[z]/n[z]:"NA")
            p3=(n[z]?ge3[z]/n[z]:"NA")
            print locus,display,population,pair,ecotype,sample,bam,z,n[z],mean,p0,p1,p3,maximum[z]
          }
        }
      ' >> "${DEPTH}"
  done
done < "${LOCI}"

echo "[2/2] Surove alelne globine na ${n_sites} mestih" >&2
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

echo "[OK] Lokusi: ${LOCI}"
echo "[OK] Kandidatni SNP-ji: ${CANDIDATES}"
echo "[OK] Regionalna globina: ${DEPTH}"
echo "[OK] Globina kandidatnih mest: ${SNP_DEPTH}"
echo "[OK] Surove alelne globine: ${COUNTS}"
