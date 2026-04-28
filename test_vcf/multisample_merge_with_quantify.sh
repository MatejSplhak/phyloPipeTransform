#!/usr/bin/env bash
set -euo pipefail

############################################
# Usage:
# ./force_quantify_and_merge.sh \
#   -r reference.fa \
#   -b sample1.bam,sample2.bam,sample3.bam \
#   -v sample1.vcf.gz,sample2.vcf.gz,sample3.vcf.gz \
#   -o merged.final.vcf.gz
############################################



while getopts "r:b:v:o:" opt; do
  case $opt in
    r) REF="$OPTARG" ;;
    b) BAMS="$OPTARG" ;;
    v) VCFS="$OPTARG" ;;
    o) OUT="$OPTARG" ;;
    *)
      echo "Usage: $0 -r ref.fa -b bam1,bam2 -v vcf1,vcf2 -o output.vcf.gz"
      exit 1
      ;;
  esac
done

if [[ -z "${REF:-}" || -z "${BAMS:-}" || -z "${VCFS:-}" || -z "${OUT:-}" ]]; then
  echo "ERROR: missing required arguments"
  exit 1
fi

TMPDIR=$(mktemp -d)
trap "rm -rf ${TMPDIR}" EXIT

IFS=',' read -r -a BAM_ARR <<< "$BAMS"
IFS=',' read -r -a VCF_ARR <<< "$VCFS"

for i in "${!VCF_ARR[@]}"; do
  vcf="${VCF_ARR[i]}"
  if [[ "$vcf" != *.gz ]]; then
    bgzip -k "$vcf"
    vcf="${vcf}.gz"
  fi
 
  if [[ ! -f "${vcf}.tbi" && ! -f "${vcf}.csi" ]]; then
    tabix -p vcf "$vcf"
  fi
  VCF_ARR[i]="$vcf"
done

bcftools merge \
  "${VCF_ARR[@]}" \
  -m all \
  -Oz \
  -o "${TMPDIR}/union.vcf.gz" \
  --force-samples

bcftools view \
  -G \
  "${TMPDIR}/union.vcf.gz" \
  -Oz \
  -o "${TMPDIR}/union.sites.vcf.gz"

bcftools mpileup \
  -f "$REF" \
  -R "${TMPDIR}/union.sites.vcf.gz" \
  "${BAM_ARR[@]}" \
  -a FORMAT/DP,FORMAT/AD \
  -Ou \
| bcftools call \
  -m \
  -A \
  -Oz \
  -o "${TMPDIR}/merged.forced.vcf.gz"

# fill missing genotypes (./. → 0/0)
bcftools +setGT \
  "${TMPDIR}/merged.forced.vcf.gz" \
  -- -t . -n 0/0 \
| bcftools view \
  -Oz \
  -o "$OUT"

tabix -p vcf "$OUT"

echo "Done."
echo "Final output: $OUT"
