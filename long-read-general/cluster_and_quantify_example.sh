#!/bin/bash
#SBATCH -J CLUSTER_CSHL_TRANSCRIPTS
#SBATCH -o CLUSTER_CSHL_TRANSCRIPTS_%j.out
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=16
#SBATCH --mem=32GB
#SBATCH -p emc
#SBATCH --mail-user=cmikulski@vassar.edu
#SBATCH --mail-type=begin
#SBATCH --mail-type=end

# Exit on any command failure
set -e

# ==============================================================================
# 1. CONFIGURATION & PATHS
# ==============================================================================
THREADS=16

# Input Data Sources
FASTQ_DIR="/work/cmikulski/CSHL_AllFastqs"
SAMPLE_SHEET="/scratch/cmikulski/ribosome/data/DegronCSHLbarcodes.csv"
GTF_FILE="/scratch/cmikulski/ribosome/data/Ensembl_GenomeFiles/Saccharomyces_cerevisiae.R64-1-1.115.gtf"
GENOME_FASTA="/scratch/cmikulski/ribosome/data/Ensembl_GenomeFiles/Saccharomyces_cerevisiae.R64-1-1.dna_sm.toplevel.fa"

# Output Workspace Setup
OUT_DIR="/work/cmikulski/CLUSTER_OUTPUT/Ensemble_run_051926"
mkdir -p "$OUT_DIR/merged_fastqs"
mkdir -p "$OUT_DIR/bams"

# Target Deliverables
MERGED_BAM="$OUT_DIR/bams/ALL_MERGED.bam"
OUT_TX="$OUT_DIR/final_transcriptome.fasta"
OUT_5UTR="$OUT_DIR/5UTR.fasta"
OUT_3UTR="$OUT_DIR/3UTR.fasta"

# ==============================================================================
# 2. STEP 1: MERGE CHUNKED RAW FASTQS USING ALIASES
# ==============================================================================
echo "[INFO] Step 1: Parsing sample sheet and merging chunked FASTQ files..."

if [ ! -f "$SAMPLE_SHEET" ]; then
    echo "[ERROR] Sample sheet not found at: $SAMPLE_SHEET"
    exit 1
fi

# Read CSV line by line, skipping the header track
tail -n +2 "$SAMPLE_SHEET" | while IFS=, read -r barcode alias condition || [ -n "$barcode" ]; do
    
    # Strip dangerous hidden Windows/Excel carriage returns (\r)
    barcode=$(echo "$barcode" | tr -d '\r')
    alias=$(echo "$alias" | tr -d '\r')
    
    if [ -z "$barcode" ]; then continue; fi

    MERGED_FQ="$OUT_DIR/merged_fastqs/${alias}_merged.fastq.gz"
    
    if [ ! -s "$MERGED_FQ" ]; then
        echo "[INFO] Merging chunks for barcode $barcode into alias: $alias..."
        # Safely find chunks while ignoring hidden AppleDouble metadata files (._*)
        find "$FASTQ_DIR" -type f -name "*${barcode}_*.fastq.gz" ! -name "._*" -exec cat {} + > "$MERGED_FQ"
        
        # Immediate validation verification
        if ! gzip -t "$MERGED_FQ" 2>/dev/null; then
            echo "[WARNING] Unified archive for $alias appears corrupted or incomplete."
        fi
    else
        echo "[INFO] Merged FASTQ for $alias already exists. Skipping."
    fi
done

# ==============================================================================
# 3. STEP 2: SPLICE ALIGNMENT & SORTING (MINIMAP2)
# ==============================================================================
echo "[INFO] Step 2: Running splice-aware alignments with minimap2..."

for MERGED_FQ in "$OUT_DIR/merged_fastqs"/*_merged.fastq.gz; do
    # Guard against empty loop matching expansion flags if folder is bare
    [ -e "$MERGED_FQ" ] || break

    BASENAME=$(basename "$MERGED_FQ" | sed -E 's/_merged\.fastq\.gz//')
    SAMPLE_BAM="$OUT_DIR/bams/${BASENAME}.bam"
    
    if [ ! -s "$SAMPLE_BAM" ]; then
        echo "[INFO] Aligning sample reads: $BASENAME"
        minimap2 -t $THREADS -ax splice "$GENOME_FASTA" "$MERGED_FQ" | \
        samtools sort -@ $THREADS -O BAM -o "$SAMPLE_BAM" -
        
        samtools index -@ $THREADS "$SAMPLE_BAM"
    else
        echo "[INFO] Sorted BAM dataset for $BASENAME already exists. Skipping."
    fi
done

# ==============================================================================
# 4. STEP 3: CONSOLIDATE INDIVIDUAL ALIGNMENTS INTO A MASTER BAM
# ==============================================================================
echo "[INFO] Step 3: Pooling sample tracks into single master BAM..."

if [ ! -s "$MERGED_BAM" ]; then
    echo "[INFO] Merging all independent BAM records into: $MERGED_BAM"
    
    # Generate list of individual sample alignment mappings dynamically
    find "$OUT_DIR/bams" -type f -name "*.bam" ! -name "ALL_MERGED.bam" > bam_list.txt
    
    if [ ! -s bam_list.txt ]; then
        echo "[ERROR] No individual sample BAM layers discovered to pool together!"
        rm -f bam_list.txt
        exit 1
    fi
    
    samtools merge -@ $THREADS -b bam_list.txt -f "$MERGED_BAM"
    rm -f bam_list.txt
    
    echo "[INFO] Indexing consolidated master dataset..."
    samtools index -@ $THREADS "$MERGED_BAM"
else
    echo "[INFO] Unified alignment asset ($MERGED_BAM) already exists. Skipping merge track."
fi

# ==============================================================================
# 5. STEP 4: VERIFY FASTA INFRASTRUCTURE INDEX
# ==============================================================================
if [ ! -f "${GENOME_FASTA}.fai" ]; then
    echo "[INFO] Step 4: Indexing reference genome structural FASTA..."
    samtools faidx "$GENOME_FASTA"
fi

# ==============================================================================
# 6. STEP 5: DEPLOY HDBSCAN CLUSTERING ENGINE & EXTRACT REGIONS
# ==============================================================================
echo "[INFO] Step 5: Clustering 2-D Coordinates and Extracting FASTAs..."

# Compile the execution-ready embedded Python routine
cat << 'EOF' > run_dbscan_clustering.py
import pysam
import numpy as np
from sklearn.cluster import HDBSCAN
import sys
import re

def reverse_complement(seq):
    complement = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N', 'a': 't', 'c': 'g', 'g': 'c', 't': 'a', 'n': 'n'}
    return "".join(complement.get(base, base) for base in reversed(seq))

def parse_gtf(gtf_path):
    print("Parsing GTF file for CDS boundaries...")
    genes = {}
    with open(gtf_path) as f:
        for line in f:
            if line.startswith('#'): continue
            fields = line.strip().split('\t')
            if len(fields) < 9 or fields[2] != 'CDS': continue
            
            chrom = fields[0]
            start = int(fields[3]) - 1 # 0-based
            end = int(fields[4])
            strand = fields[6]
            
            gene_match = re.search(r'gene_name "([^"]+)"', fields[8]) or re.search(r'gene_id "([^"]+)"', fields[8])
            if not gene_match: continue
            gene = gene_match.group(1)
            
            if gene not in genes:
                genes[gene] = {'chrom': chrom, 'strand': strand, 'cds_starts': [], 'cds_ends': []}
            genes[gene]['cds_starts'].append(start)
            genes[gene]['cds_ends'].append(end)

    for g in genes:
        genes[g]['cds_start'] = min(genes[g]['cds_starts'])
        genes[g]['cds_end'] = max(genes[g]['cds_ends'])
    return genes

def cluster_and_extract(bam_path, gtf_path, fasta_path, out_tx, out_5utr, out_3utr):
    genes = parse_gtf(gtf_path)
    bam = pysam.AlignmentFile(bam_path, "rb")
    genome = pysam.FastaFile(fasta_path)
    
    f_tx = open(out_tx, "w")
    f_5utr = open(out_5utr, "w")
    f_3utr = open(out_3utr, "w")
    
    min_cluster_size = 10
    clustering = HDBSCAN(min_cluster_size=min_cluster_size, cluster_selection_epsilon=15)
    
    for gene, data in genes.items():
        chrom = data['chrom']
        strand = data['strand']
        cds_start = data['cds_start']
        cds_end = data['cds_end']
        
        coords = []
        try:
            for read in bam.fetch(chrom, max(0, cds_start - 2100), cds_end + 2100):
                if read.is_secondary or read.is_supplementary or read.is_unmapped: 
                    continue

                if read.reference_start > (cds_start + 5) or read.reference_end < (cds_end - 5):
                    continue

                if (cds_start - read.reference_start) > 5000 or (read.reference_end - cds_end) > 5000:
                    continue
                
                if strand == '+':
                    tss, tes = read.reference_start, read.reference_end
                else:
                    tss, tes = read.reference_end, read.reference_start
                coords.append([tss, tes])
        except ValueError:
            continue
            
        if not coords: continue
        
        coords_arr = np.array(coords)
        if len(coords_arr) < min_cluster_size:
           continue

        labels = clustering.fit_predict(coords_arr)
        unique_labels = set(labels)
        isoform_idx = 1
        
        for cluster_id in unique_labels:
            if cluster_id == -1: continue 
            
            cluster_coords = coords_arr[labels == cluster_id]
            total_valid_reads = len(labels[labels != -1])
            if len(cluster_coords) / total_valid_reads < 0.05:
               continue 
            
            cons_tss = int(np.median(cluster_coords[:, 0]))
            cons_tes = int(np.median(cluster_coords[:, 1]))
            
            if strand == '+':
                tx_start, tx_end = cons_tss, cons_tes
                u5_start, u5_end = tx_start, min(cds_start, tx_end)
                u3_start, u3_end = max(cds_end, tx_start), tx_end
            else:
                tx_start, tx_end = cons_tes, cons_tss 
                u5_start, u5_end = max(cds_end, tx_start), tx_end
                u3_start, u3_end = tx_start, min(cds_start, tx_end)
                
            if tx_start >= tx_end: continue

            iso_name = f"{gene}.{isoform_idx}"
            
            try:
                tx_seq = genome.fetch(chrom, tx_start, tx_end)
                if strand == '-': tx_seq = reverse_complement(tx_seq)
                f_tx.write(f">{iso_name} len={len(tx_seq)} cluster_size={len(cluster_coords)}\n{tx_seq}\n")
                
                if u5_end > u5_start:
                    u5_seq = genome.fetch(chrom, u5_start, u5_end)
                    if strand == '-': u5_seq = reverse_complement(u5_seq)
                    f_5utr.write(f">{iso_name}_5UTR len={len(u5_seq)}\n{u5_seq}\n")
                    
                if u3_end > u3_start:
                    u3_seq = genome.fetch(chrom, u3_start, u3_end)
                    if strand == '-': u3_seq = reverse_complement(u3_seq)
                    f_3utr.write(f">{iso_name}_3UTR len={len(u3_seq)}\n{u3_seq}\n")
                    
                isoform_idx += 1
            except KeyError:
                continue 

    f_tx.close()
    f_5utr.close()
    f_3utr.close()
    print("Done generating FASTAs.")

if __name__ == "__main__":
    cluster_and_extract(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5], sys.argv[6])
EOF

# Execute the core Python routine
python3 run_dbscan_clustering.py "$MERGED_BAM" "$GTF_FILE" "$GENOME_FASTA" "$OUT_TX" "$OUT_5UTR" "$OUT_3UTR"

# ==============================================================================
# STEP 6: TRANSCRIPT QUANTIFICATION VIA OARFISH
# ==============================================================================
echo "[INFO] Step 6: Quantifying transcript expression with Oarfish..."

mkdir -p "$OUT_DIR/counts"

for MERGED_FQ in "$OUT_DIR/merged_fastqs"/*_merged.fastq.gz; do
    [ -e "$MERGED_FQ" ] || break
    
    BASENAME=$(basename "$MERGED_FQ" | sed -E 's/_merged\.fastq\.gz//')
    
    echo "[INFO] Quantifying sample: $BASENAME"
    
    # Run Oarfish directly using your custom clustered transcriptome
    oarfish \
      -j $THREADS \
      --reads "$MERGED_FQ" \
      --annotated "$OUT_TX" \
      --seq-tech ont-cdna \
      --model-coverage \
      -o "$OUT_DIR/counts/${BASENAME}"
done

echo "[INFO] Workflow completed successfully!"

