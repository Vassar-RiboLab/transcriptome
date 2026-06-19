#!/bin/bash
#SBATCH -J CALC_UTRS_CSHL_TEST_042826
#SBATCH -o CALC_UTRS_CSHL_TEST_042826.out
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=16GB
#SBATCH -p emc
#SBATCH --mail-user=cmikulski@vassar.edu
#SBATCH --mail-type=begin
#SBATCH --mail-type=end

# Exit on error
set -e

# --- Configuration ---
#if [ "$#" -ne 4 ]; then
#    echo "Usage: $0 <input_directory> <output_merged_bam> <reference_gtf> <output_csv>"
#    echo "Example: $0 ./my_bams merged.bam annotation.gtf utr_stats.csv"
#    exit 1
#fi

INPUT_DIR="/work/cmikulski/CSHL_bams"
MERGED_BAM="/work/cmikulski/CSHL_bams/ALL_MERGED.bam"
GTF_FILE="/scratch/cmikulski/ribosome/data/NCBI_GenBank/genomic.gtf"
OUTPUT_CSV="/scratch/cmikulski/ribosome/CALCULATE_UTRS/CSHL/utr_stats.csv"

# Check if the merged BAM already exists and isn't empty
if [ -s "$MERGED_BAM" ]; then
    echo "Notice: Merged BAM '$MERGED_BAM' already exists. Skipping merge step."
else
    echo "Step 1: Finding and merging BAM files..."
    
    # Find all BAMs in subfolders
    find "$INPUT_DIR" -type f -name "*.bam" > bam_list.txt

    if [ ! -s bam_list.txt ]; then
        echo "Error: No BAM files found in $INPUT_DIR"
        rm bam_list.txt
        exit 1
    fi

    # Merge all BAMs using the file list
    samtools merge -b bam_list.txt -f "$MERGED_BAM"
    echo "Merged BAM created: $MERGED_BAM"
    rm bam_list.txt
fi

# Always a good idea to ensure the index exists, as it's small/fast 
# but required for the Python fetch() operations.
if [ ! -f "${MERGED_BAM}.bai" ]; then
    echo "Indexing merged BAM..."
    samtools index "$MERGED_BAM"
fi

echo "Step 2: Calculating UTR statistics using embedded Python script..."

# --- Embedded Python Script ---
cat << 'EOF' > compute_utrs.py
import pysam
import pandas as pd
import numpy as np
import sys
import re

def parse_gtf(gtf_path):
    """Parse GTF to extract global gene and CDS boundaries."""
    print("Parsing GTF file...")
    genes = {}
    with open(gtf_path) as f:
        for line in f:
            if line.startswith('#'): continue
            fields = line.strip().split('\t')
            if len(fields) < 9: continue
            
            feat_type = fields[2]
            if feat_type not in ['gene', 'CDS']: continue
            
            chrom = fields[0]
            start = int(fields[3]) - 1 # 0-based for pysam
            end = int(fields[4])
            strand = fields[6]
            
            # Extract gene_name or gene_id
            attr_string = fields[8]
            gene_match = re.search(r'gene_name "([^"]+)"', attr_string)
            if not gene_match:
                gene_match = re.search(r'gene_id "([^"]+)"', attr_string)
            if not gene_match: continue
            
            gene = gene_match.group(1)
            
            if gene not in genes:
                genes[gene] = {'chrom': chrom, 'strand': strand, 
                               'gene_start': float('inf'), 'gene_end': 0,
                               'cds_starts': [], 'cds_ends': []}
                
            if feat_type == 'gene':
                genes[gene]['gene_start'] = min(genes[gene]['gene_start'], start)
                genes[gene]['gene_end'] = max(genes[gene]['gene_end'], end)
            elif feat_type == 'CDS':
                genes[gene]['cds_starts'].append(start)
                genes[gene]['cds_ends'].append(end)

    # Consolidate global CDS bounds for each gene
    valid_genes = {}
    for g, data in genes.items():
        if data['cds_starts']:
            data['cds_start'] = min(data['cds_starts'])
            data['cds_end'] = max(data['cds_ends'])
            # Ensure gene_start/end encapsulate CDS if 'gene' feature was missing
            data['gene_start'] = min(data['gene_start'], data['cds_start'])
            data['gene_end'] = max(data['gene_end'], data['cds_end'])
            valid_genes[g] = data
            
    return valid_genes

def calculate_utrs(bam_path, gtf_path, out_csv):
    genes = parse_gtf(gtf_path)
    bam = pysam.AlignmentFile(bam_path, "rb")
    
    results = []
    print(f"Processing alignments for {len(genes)} genes with CDS annotations...")
    
    for gene, data in genes.items():
        chrom = data['chrom']
        strand = data['strand']
        cds_start = data['cds_start']
        cds_end = data['cds_end']
        
        utr5_lens = []
        utr3_lens = []
        total_mapped_reads = 0
        
        # Fetch reads overlapping the gene region
        try:
            for read in bam.fetch(chrom, data['gene_start'], data['gene_end']):
                # Skip secondary/supplementary alignments to avoid double counting
                if read.is_secondary or read.is_supplementary or read.is_unmapped:
                    continue
                
                total_mapped_reads += 1
                blocks = read.get_blocks() # Aligned blocks (handles spliced reads)
                u5, u3 = 0, 0
                
                for (b_start, b_end) in blocks:
                    # Bases mapped before the CDS
                    if b_start < cds_start:
                        u5 += min(b_end, cds_start) - b_start
                    # Bases mapped after the CDS
                    if b_end > cds_end:
                        u3 += b_end - max(b_start, cds_end)
                        
                # Swap 5' and 3' for negative strand genes
                if strand == '-':
                    u5, u3 = u3, u5
                    
                # ONLY append if the UTR length is > 0
                if u5 > 0:
                    utr5_lens.append(u5)
                if u3 > 0:
                    utr3_lens.append(u3)
                    
        except ValueError:
            # Catch errors if chromosome is missing from BAM header
            continue
            
        # Proceed if the gene had at least one >0 length UTR found
        if utr5_lens or utr3_lens:
            
            # Calculate stats safely to avoid numpy runtime warnings on empty lists
            med_u5 = np.median(utr5_lens) if utr5_lens else np.nan
            std_u5 = np.std(utr5_lens) if len(utr5_lens) > 1 else (0.0 if len(utr5_lens) == 1 else np.nan)
            
            med_u3 = np.median(utr3_lens) if utr3_lens else np.nan
            std_u3 = np.std(utr3_lens) if len(utr3_lens) > 1 else (0.0 if len(utr3_lens) == 1 else np.nan)

            results.append({
                'gene': gene,
                'total_mapped_reads': total_mapped_reads,
                'utr5_count_gt0': len(utr5_lens),
                'median_utr5_length': med_u5,
                'std_utr5_length': std_u5,
                'utr3_count_gt0': len(utr3_lens),
                'median_utr3_length': med_u3,
                'std_utr3_length': std_u3
            })
            
    df = pd.DataFrame(results)
    df = df.round(2)
    df.to_csv(out_csv, index=False)
    print(f"Done! Results saved to {out_csv}")

if __name__ == "__main__":
    calculate_utrs(sys.argv[1], sys.argv[2], sys.argv[3])
EOF

# Execute the python script
python3 compute_utrs.py "$MERGED_BAM" "$GTF_FILE" "$OUTPUT_CSV"

# Cleanup
rm compute_utrs.py
