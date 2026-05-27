library(DESeq2)
library(dplyr)

# 6/11/25 - Adapt to fit Aitken's script
# - Want to make sure you did not make a mistake. Compare with other output after.
# Set source directory where script and source script reside
source_dir <- "/home/cmikulski/RiboLabData/cmikulski/work_deseq/Novogene_DEanalysis_041125_061125"; # Change to your source directory
setwd(source_dir);
source("Ribosomal_Profiling_DESeq2_Analysis_Source.R");

# Count table path - table already made
input_directory <- "DESeq2_input" 
setwd(input_directory)
count_table_path <- "Deg_counts.txt"

# Make count table accessible as dataframe
count_table <- read.table(count_table_path)

count_table <- count_table[complete.cases(count_table),]

# Filter to remove rows with low mean values, for minimum read threshold
Total_level <- 0
#Total_level <- 0;
Poly_level <- 0
#Poly_level <- 0;

#filtered_count_table_entire <- count_table_entire %>%
#    filter(if_any(2:5, ~ . >= Total_level))

#filtered_count_table_entire <- filtered_count_table_entire %>%
#    filter(if_any(6:9, ~ . >= Poly_level))

# Identify data columns from count_table to reformat into count_matrix

Total_col_WT <- 1:2;
Total_col_mutant <- 3:4
Poly_col_WT <- 5:6
Poly_col_mutant <- 7:8;


# Create count matrix
# Poly first, Total second
count_matrix <- getCountMatrixFromTable(count_table,
   Poly_col_WT, Poly_col_mutant, Total_col_WT, Total_col_mutant)

count_matrix <- filterCountMatrix(count_matrix, 
        c(Total_col_WT, Total_col_mutant), c(Poly_col_WT, Poly_col_mutant),
        Total_level, Poly_level)



# Read in gene annotation data
# Annotation file is from Ensemble BioMart, imported with get_annotation.R
# annotation_file <- "scerevisiae_annotation.txt"
# Try using genome file from novogene:
annotation_file <- "genome.gtf"

has.header <- FALSE;
id_column <- 1;
name_column <- 2;
desc_column <- 3;
gene_list <- rownames(count_matrix);

gene_info <- getAnnotationInfo(annotation_file, gene_list, has.header, 
                               id_column, name_column, desc_column);

# Specify replicate numbers
num_Poly_wildtype <- 2;
num_Poly_mutant   <- 2;
num_Total_wildtype <- 2;
num_Total_mutant   <- 2;


# Set up DESeq Object
dds <- getDESeqDataSet(count_matrix, 
        num_Poly_wildtype, 
        num_Poly_mutant, 
        num_Total_wildtype, 
        num_Total_mutant,
        gene_info)

colData(dds)

# Extract result

# Directory where data saved
data_directory <- "/home/cmikulski/RiboLabData/cmikulski/work_deseq/Novogene_DEanalysis_041125_061125/Deg_output"
setwd(data_directory)

# Group names
control_name <- "WT";
mutant_name <- "Degron";

# Translation efficiency (poly normalized by total) and TE change (mutant vs wildtype TE)
TE <- getDESeqResults(dds, has.SizeFactors=FALSE, reset.design=FALSE)
TE <- extractEfficiencyChange(TE, control_name, mutant_name)
TE_file <- paste0("Degron", "_vs_", "WT", "_TE_change.RData")
save(TE, file=TE_file)

# Transcription change
dds_RC <- getDESeqResults(dds, has.SizeFactors=FALSE, reset.design=TRUE)
dds_RC <- extractTranscriptionChange(dds_RC, control_name, mutant_name)
RC_file <- paste0("Degron", "_vs_", "WT", "_ribochange.RData")
save(dds_RC, file=RC_file)

# Compare new output with previous
setwd("/home/cmikulski/RiboLabData/cmikulski/work_deseq/Novogene_DEanalysis_041125_061125/Deg_output")
Deg_output <- read.csv("TE_change_Degron_vs_WT.txt", sep="\t")

setwd("/home/cmikulski/RiboLabData/NovogeneSequencing/DESeq2_output/Deg_output")
old_output <- read.csv("TE_change_Degron_vs_WT.txt", sep="\t")

diff <- Deg_output$padj - old_output$padj

sum(!(diff==0), na.rm=TRUE)

# Output was correct. 


