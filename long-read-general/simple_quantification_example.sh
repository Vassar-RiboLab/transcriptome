#!/bin/bash
#SBATCH -J CSHLrun2_ENSEMBL_LONGREAD_SIMPLE_CUSTOM
#SBATCH -o CSHLrun2_ENSEMBL_LONGREAD_SIMPLE_CUSTOM_051126.out
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=16
#SBATCH --mem=32GB
#SBATCH -p emc
#SBATCH --mail-user=cmikulski@vassar.edu
#SBATCH --mail-type=begin
#SBATCH --mail-type=end

#!/bin/bash
set -e

# ==============================================================================
# 1. DEFINE PATHS AND VARIABLES
# ==============================================================================
FASTQ_DIR="/work/cmikulski/CSHL_AllFastqs"
REF_GENOME="/scratch/cmikulski/ribosome/data/NCBI_GenBank/GCA_000146045.2_R64_genomic.fna"
REF_GTF="/scratch/cmikulski/ribosome/data/NCBI_GenBank/genomic.gtf"
OUT_DIR="/scratch/cmikulski/ribosome/SIMPLE_CUSTOM_LONGREAD/CSHL_run2/output_CSHL_run2"
SAMPLE_SHEET="/scratch/cmikulski/ribosome/data/DegronCSHLbarcodes.csv"

THREADS=16

# ==============================================================================
# 2. SETUP OUTPUT DIRECTORIES
# ==============================================================================
echo "[INFO] Creating output directories..."
mkdir -p "$OUT_DIR/merged_fastqs"
mkdir -p "$OUT_DIR/bams"
mkdir -p "$OUT_DIR/counts"

# ==============================================================================
# 3. MERGE NANOPORE CHUNKS USING SAMPLE SHEET ALIASES
# ==============================================================================
echo "[INFO] Reading sample sheet and merging chunked FASTQ files..."

# Check if sample sheet exists
if [ ! -f "$SAMPLE_SHEET" ]; then
    echo "[ERROR] Sample sheet not found at $SAMPLE_SHEET"
    exit 1
fi

# Read the CSV line by line (skipping the first header line)
tail -n +2 "$SAMPLE_SHEET" | while IFS=, read -r barcode alias condition || [ -n "$barcode" ]; do
    
    # Clean up hidden carriage returns (common if CSV was made in Windows/Excel)
    barcode=$(echo "$barcode" | tr -d '\r')
    alias=$(echo "$alias" | tr -d '\r')
    
    # Skip empty lines
    if [ -z "$barcode" ]; then continue; fi

    MERGED_FQ="$OUT_DIR/merged_fastqs/${alias}_merged.fastq.gz"
    
    if [ ! -f "$MERGED_FQ" ]; then
        echo "[INFO] Merging all files for $barcode into alias: $alias..."
        # Find and concatenate files for this specific barcode
	# Exclude "._*" meaning Mac metadata.
        find "$FASTQ_DIR" -type f -name "*${barcode}_*.fastq.gz" ! -name "._*" -exec cat {} + > "$MERGED_FQ"
	
	# Ensure file is valid GZIP
	if ! gzip -t "$MERGED_FQ" 2>/dev/null; then
		echo "[WARNING] $alias merged file might be corrupted. Checking header..."
	fi
    else
        echo "[INFO] $alias ($barcode) is already merged. Skipping merge step."
    fi
done

# ==============================================================================
# 4. ALIGNMENT & SORTING
# ==============================================================================
echo "[INFO] Starting alignment with minimap2..."

for MERGED_FQ in "$OUT_DIR/merged_fastqs"/*_merged.fastq.gz; do
    
    # The basename is now the alias (e.g., WTpoly1)
    BASENAME=$(basename "$MERGED_FQ" | sed -E 's/_merged\.fastq\.gz//')
    BAM_OUT="$OUT_DIR/bams/${BASENAME}.bam"
    
    if [ ! -f "$BAM_OUT" ]; then
        echo "[INFO] Mapping sample: $BASENAME"
        
        minimap2 -t $THREADS -ax splice "$REF_GENOME" "$MERGED_FQ" | \
        samtools sort -@ $THREADS -O BAM -o "$BAM_OUT" -
        
        samtools index "$BAM_OUT"
    else
        echo "[INFO] BAM file for $BASENAME already exists. Skipping mapping."
    fi
    
done

# ==============================================================================
# 5. TRANSCRIPT QUANTIFICATION & MATRIX CLEANUP
# ==============================================================================
echo "[INFO] Generating unified count matrix with featureCounts..."

FINAL_MATRIX="$OUT_DIR/counts/merged_gene_counts.txt"

featureCounts -L -T $THREADS -a "$REF_GTF" -o "$FINAL_MATRIX" "$OUT_DIR/bams"/*.bam

echo "[INFO] Cleaning up column names in the count matrix..."
# This removes the folder path and the '.bam' extension from the column headers
sed -i 's|'"$OUT_DIR"'/bams/||g; s|\.bam||g' "$FINAL_MATRIX"

echo "[INFO] Pipeline complete!"
echo "[INFO] Your cleanly formatted count matrix is ready at: $FINAL_MATRIX"
