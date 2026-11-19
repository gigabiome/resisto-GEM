#!/bin/bash
# Salmon-based RNA-seq quantification for S. aureus NCTC 8325

PROJECT_DIR=$(pwd)
RNA_SEQ_DIR="$PROJECT_DIR/data/rna_seq_analysis"
REF_DIR="$RNA_SEQ_DIR/reference"
INDEX_DIR="$RNA_SEQ_DIR/salmon_index"
QUANT_DIR="$RNA_SEQ_DIR/quantification"
COUNTS_DIR="$RNA_SEQ_DIR/counts"
FASTQ_DIR="$PROJECT_DIR/data/rna_seq_sa"

echo "S. aureus RNA-seq Quantification Pipeline"
echo "Reference: NCTC 8325 | Tool: Salmon 2.12.0"
echo ""

# Build index
echo "[1/4] Building Salmon index..."
salmon index -t "$REF_DIR/GCF_000013425.1_ASM1342v1_genomic.fna" \
             -i "$INDEX_DIR/sa_nctc8325_index" \
             --type piscesAuto -k 31 2>&1 | tail -3

# Quantify
echo "[2/4] Running quantification on 4 samples..."
for SAMPLE in SRR8110774 SRR8110775 SRR8110776 SRR8110777; do
    echo "  - $SAMPLE"
    salmon quant -i "$INDEX_DIR/sa_nctc8325_index" \
            -l A \
            -1 "$FASTQ_DIR/${SAMPLE}_1.fastq.gz" \
            -2 "$FASTQ_DIR/${SAMPLE}_2.fastq.gz" \
            -p 4 -o "$QUANT_DIR/$SAMPLE" \
            --validateMappings --rangeFactorization DECREMENT 2>&1 | grep "Mapping Rate"
done

# Create count matrix
echo "[3/4] Creating count matrix..."
python3 << 'PYTHON'
import os, pandas as pd
quant_dir = "data/rna_seq_analysis/quantification"
samples = ["SRR8110774", "SRR8110775", "SRR8110776", "SRR8110777"]

counts_data = {}
for sample in samples:
    df = pd.read_csv(f"{quant_dir}/{sample}/quant.sf", sep='\t')
    counts_data[sample] = dict(zip(df['Name'], df['NumReads'].astype(int)))

genes = sorted(set(g for sample in counts_data.values() for g in sample.keys()))
counts_df = pd.DataFrame({s: [counts_data[s].get(g, 0) for g in genes] for s in samples}, index=genes)
counts_df.to_csv("data/rna_seq_analysis/counts/counts_matrix.csv")
print(f"✓ Count matrix: {counts_df.shape[0]} genes × {counts_df.shape[1]} samples")
PYTHON

echo "[4/4] Complete!"
echo ""
ls -lh data/rna_seq_analysis/counts/
