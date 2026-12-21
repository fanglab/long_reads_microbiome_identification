#!/bin/bash
#BSUB -J create_test_bam
#BSUB -P acc_schzrnas
#BSUB -q express
#BSUB -n 4
#BSUB -R span[hosts=1]
#BSUB -R rusage[mem=8000]
#BSUB -W 2:00
#BSUB -o logs/create_test_bam.out
#BSUB -e logs/create_test_bam.err

source "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/lib/hpc_modules.sh"
load_tool samtools samtools/1.21
require_tools samtools

# Usage: create_test_bam.sh <sample.bam> <sample.blast.microbiome.txt> [outdir]
# (the full-sample BAM and its pipeline output, which are not distributed)
BAM="${1:?usage: create_test_bam.sh sample.bam sample.blast.microbiome.txt [outdir]}"
MICROBIOME="${2:?usage: create_test_bam.sh sample.bam sample.blast.microbiome.txt [outdir]}"
OUTDIR="${3:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
SAMPLE=$(basename "$BAM" .bam)
TEST_BAM="$OUTDIR/$SAMPLE.test.bam"
THREADS=4

mkdir -p $OUTDIR/tmp

# Step 1: Extract microbiome read IDs (strip leading @)
awk '{print substr($1,2)}' $MICROBIOME > $OUTDIR/tmp/microbiome_readids.txt
echo "Microbiome reads: $(wc -l < $OUTDIR/tmp/microbiome_readids.txt)"

# Step 2: Extract microbiome reads from original BAM
samtools view -@ $THREADS -N $OUTDIR/tmp/microbiome_readids.txt -b $BAM \
    -o $OUTDIR/tmp/microbiome.bam

# Step 3: Subset ~1% of mapped human reads (exclude unmapped -F4)
samtools view -@ $THREADS -F4 -s 42.01 -b $BAM \
    -o $OUTDIR/tmp/human_subset.bam

# Step 4: Merge and sort
samtools merge -@ $THREADS -f $OUTDIR/tmp/merged.bam \
    $OUTDIR/tmp/human_subset.bam \
    $OUTDIR/tmp/microbiome.bam

samtools sort -@ $THREADS $OUTDIR/tmp/merged.bam -o "$TEST_BAM"
samtools index "$TEST_BAM"

# Step 5: Report
echo "Test BAM size: $(ls -lh "$TEST_BAM" | awk '{print $5}')"
echo "Test BAM reads: $(samtools view -c "$TEST_BAM")"

# Cleanup
rm -rf $OUTDIR/tmp
