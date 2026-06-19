#!/bin/bash
#SBATCH -J *SAMPLE_IDENTIFIER*_EPI2ME_PRECOMPUTED_CLUSTER
#SBATCH -o *SAMPLE_IDENTIFIER*_EPI2ME_PRECOMPUTED_CLUSTER_*data/iteration*.out
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=64
#SBATCH --mem=64G
#SBATCH -p emc
#SBATCH --exclusive
#SBATCH --mail-user=*your_username*@vassar.edu
#SBATCH --mail-type=begin
#SBATCH --mail-type=end

# 6/19/26 updated to match new epi2me bambu format

# Instead of --ref_transcriptome precomputed we use --transcriptome_mode fixed_annotation.
# Sample sheet now allows additional covariates to give some more depth to the TE change output.
#   - Main comparison is WT vs. MUT
#   - Secondary is poly_profiling vs. total
#   - New sample sheet should still work with clustering script (TODO: check)

# TODO: Compare output of this to other quantification methods i.e. Salmon, Oarfish, FeatureCounts

# Notes:
#   - Don't write comments within the command it won't work 
#   - Pass in same input for cluster script EXCEPT use the cluster GTF output as ref_annotation.
nextflow run epi2me-labs/wf-transcriptomes \
  -profile standard \
  --de_analysis \
  --fastq '/path/to/fastqs/directory' \
  --ref_genome '/path/to/reference/genome.fasta' \
  --ref_annotation '/path/to/cluster/output.gtf' \
  --transcriptome_mode fixed_annotation \
  --sample_sheet '/path/to/sample/sheet.csv' \
  --reference_level 'WT' \
  --covariates 'poly_profiling' \
  --out_dir '/desired/path/to/EPI2ME/output/directory' \
  --igv \
  -c nextflow.config \
  -resume

echo "#-----------------------------------------#"
echo "# Analysis complete.                      #"
echo "#-----------------------------------------#"
