#!/bin/bash
#SBATCH -J *SAMPLE_IDENTIFIER*_CLUSTER_TRANSCRIPTS
#SBATCH -o *SAMPLE_IDENTIFIER*_CLUSTER_TRANSCRIPTS_*date/iteration*.out
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=16
#SBATCH --mem=32GB
#SBATCH -p emc
#SBATCH --mail-user=*your_username*@vassar.edu
#SBATCH --mail-type=begin
#SBATCH --mail-type=end

# This is set up to work on Hopper (slurm). To run on your local computer, just delete the above pre-amble.

# To use on local computer (Mac - untested, Linux), open terminal. Use command:
#   bash *cluster_pipeline_filename*.sh
# If the paths are set up correctly, it should run.

# To use on Windows, I recommend getting Windows Subsystem for Linux and running it on the WSL terminal. 
# Otherwise, wrap in a .bat script.

# TODO: Make example that works on any computer (with enough compute)

# Exit on any command failure
set -e

# ==============================================================================
# 1. CONFIGURATION & PATHS
# ==============================================================================
THREADS=16 # 16 seems to work fine but change as needed

# Input Data Sources (change these to your local paths)
FASTQ_DIR="/path/to/fastqs/directory" # Directory containing per-sample directories of fastqs (MinKNOW output)
SAMPLE_SHEET="/path/to/EPI2ME/format/sample/sheet.csv"
GTF_FILE="/path/to/gene/annotation.gtf" # NCBI GenBank reference from the SGD works fine. Could also use Ensembl.
GENOME_FASTA="/path/to/SCerevisiae/genome.fasta" # Make sure this is from same source as the GTF. Anything in FASTA family should work (e.g. .fna, .fa, .fas).

# Output Workspace Setup (change these to your local paths)
OUT_DIR="/path/to/out/directory" # Any memorable location you want to store the final output files. I recommend dating the folder name.

# The out dir doesn't have to exist before you run the script. This line takes care of that.
mkdir -p "$OUT_DIR/merged_fastqs" "$OUT_DIR/bams"

# Target Deliverables
MERGED_BAM="$OUT_DIR/bams/ALL_MERGED.bam"
OUT_TX="$OUT_DIR/final_transcriptome.fasta"
OUT_5UTR="$OUT_DIR/5UTR.fasta"
OUT_3UTR="$OUT_DIR/3UTR.fasta"
OUT_GTF="$OUT_DIR/final_transcriptome.gtf" # This file is used as subsequent input reference GTF to EPI2ME

# ==============================================================================
# 2. STEP 1: MERGE CHUNKED RAW FASTQS USING ALIASES
# ==============================================================================
echo "[INFO] Step 1: Parsing sample sheet and merging chunked FASTQ files..."

if [ ! -f "$SAMPLE_SHEET" ]; then
    echo "[ERROR] Sample sheet not found at: $SAMPLE_SHEET"
    exit 1
fi

tail -n +2 "$SAMPLE_SHEET" | while IFS=, read -r barcode alias condition || [ -n "$barcode" ]; do
    barcode=$(echo "$barcode" | tr -d '\r')
    alias=$(echo "$alias" | tr -d '\r')
    
    if [ -z "$barcode" ]; then continue; fi

    MERGED_FQ="$OUT_DIR/merged_fastqs/${alias}_merged.fastq.gz"
    
    if [ ! -s "$MERGED_FQ" ]; then
        echo "[INFO] Merging chunks for barcode $barcode into alias: $alias..."
        find "$FASTQ_DIR" -type f -name "*${barcode}_*.fastq.gz" ! -name "._*" -exec cat {} + > "$MERGED_FQ"
        
        if ! gzip -t "$MERGED_FQ" 2>/dev/null; then
            echo "[WARNING] Unified archive for $alias appears corrupted."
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
echo "[INFO] Step 5: Clustering 2-D Coordinates and Extracting FASTAs & Multi-Isoform GTF..."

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
            
            gene_match = re.search(r'gene_id "([^"]+)"', fields[8])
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

def cluster_and_extract(bam_path, gtf_path, fasta_path, out_tx, out_5utr, out_3utr, out_gtf):
    genes = parse_gtf(gtf_path)
    bam = pysam.AlignmentFile(bam_path, "rb")
    genome = pysam.FastaFile(fasta_path)
    
    f_tx = open(out_tx, "w")
    f_5utr = open(out_5utr, "w")
    f_3utr = open(out_3utr, "w")
    f_gtf = open(out_gtf, "w")
    
    f_gtf.write("#description: custom HDBSCAN clustered transcriptome styled for DEXSeq compatibility\n")
    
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
        
        # Keep track of written isoforms to ensure we bypass DEXSeq's "singular gene" constraint
        written_isoforms = []
        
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
                
                # Write GTF structural elements
                gtf_start = tx_start + 1
                gtf_end = tx_end
                attr_str = f'gene_id "{gene}"; transcript_id "{iso_name}"; gene_name "{gene}";'
                
                f_gtf.write(f"{chrom}\tHDBSCAN\ttranscript\t{gtf_start}\t{gtf_end}\t.\t{strand}\t.\t{attr_str}\n")
                f_gtf.write(f"{chrom}\tHDBSCAN\texon\t{gtf_start}\t{gtf_end}\t.\t{strand}\t.\t{attr_str} exon_number \"1\";\n")
                
                if u5_end > u5_start:
                    u5_seq = genome.fetch(chrom, u5_start, u5_end)
                    if strand == '-': u5_seq = reverse_complement(u5_seq)
                    f_5utr.write(f">{iso_name}_5UTR len={len(u5_seq)}\n{u5_seq}\n")
                    
                if u3_end > u3_start:
                    u3_seq = genome.fetch(chrom, u3_start, u3_end)
                    if strand == '-': u3_seq = reverse_complement(u3_seq)
                    f_3utr.write(f">{iso_name}_3UTR len={len(u3_seq)}\n{u3_seq}\n")
                
                written_isoforms.append((tx_start, tx_end))
                isoform_idx += 1
            except KeyError:
                continue 

        # --- DEXSeq WORKAROUND: Force a minimal dummy isoform if only one was assembled ---
        if len(written_isoforms) == 1:
            dummy_idx = isoform_idx
            dummy_name = f"{gene}.{dummy_idx}"
            tx_start, tx_end = written_isoforms[0]
            
            # Create a marginally shorter version (e.g. 5bp trimmed) to represent a dummy secondary option
            dummy_start = tx_start + 5
            dummy_end = tx_end
            
            if dummy_start < dummy_end:
                try:
                    dummy_seq = genome.fetch(chrom, dummy_start, dummy_end)
                    if strand == '-': dummy_seq = reverse_complement(dummy_seq)
                    
                    # Write dummy sequence to avoid missing reference keys in the index
                    f_tx.write(f">{dummy_name} len={len(dummy_seq)} cluster_size=0_dummy\n{dummy_seq}\n")
                    
                    gtf_start = dummy_start + 1
                    gtf_end = dummy_end
                    attr_str = f'gene_id "{gene}"; transcript_id "{dummy_name}"; gene_name "{gene}";'
                    
                    f_gtf.write(f"{chrom}\tHDBSCAN\ttranscript\t{gtf_start}\t{gtf_end}\t.\t{strand}\t.\t{attr_str}\n")
                    f_gtf.write(f"{chrom}\tHDBSCAN\texon\t{gtf_start}\t{gtf_end}\t.\t{strand}\t.\t{attr_str} exon_number \"1\";\n")
                except KeyError:
                    pass

    f_tx.close()
    f_5utr.close()
    f_3utr.close()
    f_gtf.close()
    print("Done generating FASTAs and DEXSeq-compliant GTF mapping.")

if __name__ == "__main__":
    cluster_and_extract(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5], sys.argv[6], sys.argv[7])
EOF

# Run python script with the added 7th argument for the GTF output
python3 run_dbscan_clustering.py "$MERGED_BAM" "$GTF_FILE" "$GENOME_FASTA" "$OUT_TX" "$OUT_5UTR" "$OUT_3UTR" "$OUT_GTF"

echo "[INFO] Done! The final transcriptome is located at: $OUT_TX"
echo "[INFO] The matching GTF mapping file is located at: $OUT_GTF"
