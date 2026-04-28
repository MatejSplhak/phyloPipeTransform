#!/bin/bash

# ==============================================================================
# VCF Normalizer & Re-orderer
# Usage: ./normalize_vcf.sh <ref_genome.fa> <input.vcf> <normal_sample_name>
# ==============================================================================

# 1. Input Argument Validation
if [ "$#" -ne 3 ]; then
    echo "Usage: $0 <ref_genome.fa> <input.vcf> <normal_sample_name>"
    exit 1
fi

REF_FASTA="$1"
INPUT_VCF="$2"
NORMAL_NAME="$3"

# Generate output filename (prepends 'norm_' to the input filename)
BASENAME=$(basename "$INPUT_VCF")
OUTPUT_VCF="norm_${BASENAME}"

# Check if bcftools is installed
if ! command -v bcftools &> /dev/null; then
    echo "Error: bcftools is not installed or not in PATH."
    exit 1
fi

echo "=== Starting Normalization ==="
echo "Input VCF:  $INPUT_VCF"
echo "Reference:  $REF_FASTA"
echo "Normal ID:  $NORMAL_NAME"

# 2. Identify the Tumor Sample Name
# We list all samples in the VCF and filter OUT the normal name.
ALL_SAMPLES=$(bcftools query -l "$INPUT_VCF")

# Check if the provided Normal name actually exists in the file
if [[ ! "$ALL_SAMPLES" =~ "$NORMAL_NAME" ]]; then
    echo "Error: Sample '$NORMAL_NAME' not found in VCF header."
    echo "Available samples: $ALL_SAMPLES"
    exit 1
fi

# Extract the Tumor name (everything that ISN'T the normal name)
# This assumes a standard somatic VCF with 2 samples.
TUMOR_NAME=$(echo "$ALL_SAMPLES" | grep -v -x "$NORMAL_NAME" | head -n 1)

if [ -z "$TUMOR_NAME" ]; then
    echo "Error: Could not identify a Tumor sample. Is this a single-sample VCF?"
    exit 1
fi

echo "Identified Tumor ID: $TUMOR_NAME"
echo "Target Order: $TUMOR_NAME (Column 9), $NORMAL_NAME (Column 10)"

# 3. Execute Pipeline
# Step A: 'view' reorders the columns (-s TUMOR,NORMAL)
# Step B: 'norm' left-aligns indels (-f) and splits multi-allelics (-m -both)
bcftools view -s "${TUMOR_NAME},${NORMAL_NAME}" "$INPUT_VCF" \
    | bcftools norm -m -both -f "$REF_FASTA" \
    | bcftools view -O z -o "$OUTPUT_VCF"

# 4. Index the output (optional but recommended)
bcftools index -t "$OUTPUT_VCF"

echo "=== Done ==="
echo "Normalized VCF saved to: $OUTPUT_VCF"
