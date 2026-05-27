library(DESeq2)
library(dplyr)

# Set source directory where script and source script reside
source_dir <- "/home/cmikulski/RiboLabData/cmikulski/work_deseq/DEtest_112223"; # Change to your source directory
setwd(source_dir);
source("Ribosomal_Profiling_DESeq2_Analysis_Source.R");

# Count table path - table already made
count_table_path <- "all_gene_counts.csv"

# Make count table accessible as dataframe
count_table <- read.csv(count_table_path)
count_table <- na.omit(count_table)
rnames <- count_table$Row.names
count_table <- count_table[, -1]
rownames(count_table) <- rnames
# Filter to remove rows with low mean values, for minimum read threshold
#Total_level <- 32
Total_level <- 0;
#Poly_level <- 10
Poly_level <- 0;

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
#count_matrix <- getCountMatrixFromTable(count_table,
    #Poly_col_WT, Poly_col_mutant, Total_col_WT, Total_col_mutant)
count_matrix <- data.matrix(count_table)

#count_matrix <- count_matrix[, 2:9]

count_matrix <- filterCountMatrix(count_matrix, 
        c(Total_col_WT, Total_col_mutant), c(Poly_col_WT, Poly_col_mutant),
        Total_level, Poly_level)

# Read in gene annotation data
# Annotation file is from Ensemble BioMart, imported with get_annotation.R
annotation_file <- "scerevisiae_annotation.txt"

has.header <- FALSE;
id_column <- 1;
name_column <- 2;
desc_column <- 3;
gene_list <- rnames;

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
data_directory <- "new_output"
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

setwd("~/RiboLabData/cmikulski/work_deseq/DEtest_112223")

test_results <- read.csv("new_output/TE_change_Degron_vs_WT.txt", sep='\t')
old_output <- read.csv("old_output/TE_change_Degron_vs_WT.txt", sep='\t')

TE_change_sign_Deg <- subset(test_results, padj<=0.05)

diff <- test_results$padj - old_output$padj

sum(!(diff<000000000000000001), na.rm=TRUE)
