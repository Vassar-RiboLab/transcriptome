#*
#*		Functions for DESeq2 analysis with ribosomal profiling data
#*
#*		Function implemented:
#*
#*		1.		getCountMatrixFromFiles()
#*		2.		getCountMatrixFromTable()
#*		3.		filterCountMatrix()
#*		4.		getAnnotationInfo()
#*		5.		getDESeqDataSet()
#*		6.		extractEfficiencyChange()
#*		7.		extractTranscriptionChange()
#*		8.		quickDESeq2Test()
#*		9.		getUORFCountMatrixFromTwoFileSets()
#*		10.		getUorfCountMatrixInFujunFormat()
#*		11.		getDESeqDasetWithSubsetSizeFactors()
#*		12.		getDESeqResults()
#*		13.		getUORFCountMatrixFromOneFileSet()
#*




#'	=======================================================================
#'	/*
#'	 *		1.	getCountTableFromRawCountFiles()
#'	 *		
#'	 *		Read each raw count file and merge them as one matrix
#'	 *
#'	 *		Arguments:
#'	 *
#'	 *		directory_name:
#'	 *		Character vector, the directory name where raw count files
#'	 *		can be found. No other files in this directory.
#'	 *
#'	 *		file_name_pattern:
#'	 *		Character vector, the common pattern of raw count files.
#'	 *
#'	 *		count_column:
#'	 *		Non-negative integer, the column of raw count value.
#'	 *
#'	 *		rowname_column:
#'	 *		Non-negative integer, the column in raw count file for row 
#'	 *		names. 0 for raw count files saved by write.table with 
#'	 *		row.names=TRUE
#'	 *
#'	 *		has.header:
#'	 *		Logical, if the raw count files have column headers.
#'	 *
#'	 *
#'	 *		Return:
#'	 *
#'	 *		A data matrix with row names
#'	 */
#'
getCountMatrixFromFiles <- function(directory_name, file_name_pattern,
				count_column, rowname_column=0, has.header=TRUE)
{
	count_files <- list.files(pattern=file_name_pattern,
						path=directory_name, full.names=TRUE);

	count_table <- NULL;
	for(a_file in 1:length(count_files))
	{
		count_in <- read.table(count_files[a_file], header=has.header,
						sep="\t", quote="");
		count_table <- cbind(count_table, count_in[,count_column]);
	}

	colnames(count_table) <- basename(count_files);

	if(rowname_column == 0) {
		rownames(count_table) <- rownames(count_in);
	} else {
		rownames(count_table) <- count_in[, rowname_column];
	}

	return (count_table);
}




#'	=======================================================================
#'	/*
#'	 *
#'	 *		2.	getCountMatrixFromTable()
#* 	 *
#'	 *		In general, Ribosomal profiling data processing will generate 
#'	 *		a count table that contains both Riboseq and RNAseq counts for 
#'	 *		same contol and treatment samples. This function will extract
#'	 *		a matrix from count table by columns if there are more than two 
#'	 *		treatment groups , or convert the count table to a matrix, and
#'	 *		finally reorder the columns to put control samples first then 
#'	 *		treatment samples.
#'	 *
#'	 *		Arguments:
#'	 *
#'	 *		count_table: 
#' 	 *
#'	 *		data frame or matrix with raw counts from both Riboseq and 
#'	 *		RNAseq data for same samples. Row names (gene_id) must be 
#'	 *		gene names or gene IDs.
#'	 *					 
#'	 *		ribo_control, ribo_treatmen, mRNA_control, mRNA_treatment:
#'	 *
#'	 *		Numeric vector, columns for ribosomal control samples, 
#'	 *		ribosomal treatment samples, mRNA control samples, and
#"	 *		mRNA treatment samples. Must be provided in order to
#'	 *		match the colData for DESeq2 design formula. 
#'	 *		
#'	 *		Return:		
#'	 *
#' 	 *		A matrix with columns in the order of:
#'	 *
#'	 *		mRNA control samples,
#'	 *		mRNA treatment samples, 
#'	 *		ribosomal control samples, 
#'	 *		ribosomal treatment samples
#'	 */
#'
getCountMatrixFromTable <- function(count_table=NULL, 
			ribo_control=NULL, ribo_treatment=NULL,
			mRNA_control=NULL, mRNA_treatment=NULL)
{
	#*	All arguments must be provided
	#*	------------------------------
	if(is.null(count_table) || is.null(ribo_control) || 
		is.null(ribo_treatment) || is.null(mRNA_control) || 
		is.null(mRNA_treatment))
		stop("Missing one or more function argument.");
	
	#*	count_table must be data frame or matrix with
	#*	numeric values
	#*	-----------------------------------------------------
	if(!is.matrix(count_table) && !is.data.frame(count_table) )
		stop("count_table must be a data frame or data matrix.");
	if(!is.numeric(as.matrix(count_table)))
		stop("count_table must be numeric.")
			
	all_sample_columns <- c(ribo_control, ribo_treatment,
			mRNA_control, mRNA_treatment);

	#*	column numbers for each group must be unique
	#*	--------------------------------------------	
	if(length(unique(all_sample_columns)) < length(all_sample_columns))
		stop("One or more columns is defined in two groups.");
		
	#*	column numbers cannot be 0 or negative
	#*	--------------------------------------
	if(length(which(all_sample_columns < 1)) > 0 )
		stop("Column number cannot be 0 or negative.");
		
	#*	column numbers must be in range of count_table
	#*	----------------------------------------------
	if(max(all_sample_columns) >  ncol(count_table))
		stop("Sample columns are out of range.");
	
	count_matrix <- cbind(count_table[,mRNA_control], 
						  count_table[,mRNA_treatment], 
						  count_table[,ribo_control], 
						  count_table[,ribo_treatment]);
	rownames(count_matrix) <- rownames(count_table);
	
	return (as.matrix(count_matrix));
}




#'	=======================================================================
#'	/*
#'	 *		3.	filterCountMatrix()
#'	 *		
#'	 *		Filter the count  matrix by mRNA mean or ribo mean to remove 
#'	 *		the rows with low count of mRNA reads or ribo footprints
#'	 *	
#'	 *		Arguments:
#'	 *
#'	 *		count_matrix:
#'	 *
#'	 *		mRNA_col, ribo_col:
#'	 *		Numeric vector, the columns for mRNA or ribo in count_matrix
#'	 *
#'	 *		mRNA_level, ribo_level:
#'	 *		Non negative numeric, the values used to filter out the rows
#'	 *
#'	 *		Return:
#'	 *
#'	 *		Same data matrix as input but low count rows removed.
#'	 *
#'	 */
filterCountMatrix <- function(count_matrix=NULL, 
					mRNA_col=NULL, ribo_col=NULL, 
					mRNA_level=10, ribo_level=0)
{
	#*	Arguments without default values must be provided
	#*	--------------------------------------------------------------
	if(is.null(count_matrix) || is.null(mRNA_col) || is.null(ribo_col)) 
		stop("Missing count matrix, or mRNA_col or ribo_col.");
	
	#*	All arguments must be numeric
	#*	--------------------------------------------------
	if(!is.numeric(count_matrix) || 
		!is.numeric(mRNA_col) ||  !is.numeric(ribo_col) ||  
		!is.numeric(mRNA_level) || !is.numeric(ribo_level)) 
		stop("All srguments must be numeric.");
	
	#*	No negative number for mRNA_col or ribo_col, column 
	#*	numbers must be in range of count_matrix dimenssion,
	#*	and mRNA_col or ribo_col cannot have overlap
	#*	-------------------------------------------------------
	col_numbers <- c(mRNA_col, ribo_col);
	if(min(col_numbers) <= 0)
		stop("Column numbers cannot be 0 or negative.");
	if(max(col_numbers) > ncol(count_matrix))
		stop("Column number is out of count_matrix dimension.");
	if(length(col_numbers) != length(unique(col_numbers)))
		stop("mRNA_col and ribo_col have overlap.")
	
	#*	mRNA_level and ribo_level must be non-negative
	#*	----------------------------------------------
	if(mRNA_level < 0 || ribo_level < 0)
		stop("Thresholds must be 0 or greater.")
	if(mRNA_level > 0) {
		mRNA_mean <- rowMeans(count_matrix[, mRNA_col]);
		count_matrix <- count_matrix[mRNA_mean >= mRNA_level,];
	}
	if(ribo_level > 0) {
		ribo_mean <- rowMeans(count_matrix[, ribo_col]);
		count_matrix <- count_matrix[ribo_mean >= ribo_level,];
	}

	return (count_matrix);
}




#'	=======================================================================
#'	/*
#'	 *		4.	getAnnotationInfo()
#'	 *
#'	 *		Argument:
#'	 *
#'	 *		annotation_file:
#'	 *		Character vector, names of annotation file with gene ID, 
#'	 *		gene name, and gene description. If the file has column 
#'	 *		headers, number of headers must be same as number of 
#'	 *		columns.
#'	 *
#'	 *		gene_list:
#'	 *		Character vector, list of gene ID or gene names for which
#'	 *		annotation info will be extracted.
#'	 *
#'	 *		Return:
#'	 *
#'	 *		A data frame of columns 3 for gene ID, name and description
#'	 *
#'	 */
#'

getAnnotationInfo <- function(annotation_file, gene_list, transcript_list=NULL,
		has.header=FALSE, id_column=1, name_column=2, description=3)
{
	annotation <- read.table(annotation_file, header=has.header,
					sep="\t", quote="");

	rows <- match(gene_list, as.character(annotation[, id_column]));
	if(length(rows) != length(gene_list))
		stop("Cannot match all genes.")
	
	gene_info <- annotation[rows, ];
	colnames(gene_info) <- c("gene_ID","gene_name", "description");
	gene_info["transcript_ID"] = transcript_list;

	return (gene_info);
}




#'	=======================================================================
#'	/*
#'	 *		5.	getDESeqDataSet()
#'	 *
#'	 *		Arguments:
#'	 *
#'	 *		count_matrix:
#'	 *
#'	 *		A matrix with columns in the order of:
#'	 *
#'	 *			mRNA control samples,
#'	 *			mRNA treatment samples, 
#'	 *			ribosomal control samples, 
#'	 *			ribosomal treatment samples
#'	 *
#'	 *		num_Ribo_wildtype, num_Ribo_mutant, 
#'	 *		num_mRNA_wildtype, num_mRNA_mutant: 
#'	 *		
#'	 *		Positive integer, total number for each sample
#'	 *
#'	 *		annotation_info:
#'	 *		A data frame with columns of 2 for gene name and gene
#'	 *		description, and gene ID as row names.
#'	 *
#'	 *		Return:
#'	 *
#'	 *		A DESeqDataSet object with interaction term design from two
#'	 *		conditions and two groups, as well as gene descriptions. The
#'	 */		
#'	 
getDESeqDataSet <- function(count_matrix, 
			num_Ribo_wildtype, num_Ribo_mutant, 
			num_mRNA_wildtype, num_mRNA_mutant, 
			annotation_info=NULL)
{
	require(DESeq2);
	
	assay <- c(rep("mRNA", time=num_mRNA_wildtype + num_mRNA_mutant),
			  rep("Ribo", time=num_Ribo_wildtype + num_Ribo_mutant));
	genotype <- c(rep("wildtype", time=num_mRNA_wildtype), 
			  rep("mutant", time=num_mRNA_mutant), 
			  rep("wildtype", time=num_Ribo_wildtype), 
			  rep("mutant", time=num_Ribo_mutant) );

	experiment_info <- DataFrame(
		condition=factor(assay, levels=c("mRNA", "Ribo")),
		genotype=factor(genotype, levels=c("wildtype", "mutant")),
		row.names=colnames(count_matrix)
	);
	
	DESeqDataSet <- DESeqDataSetFromMatrix(
				countData=count_matrix, colData=experiment_info, 
				design= ~ genotype + condition + genotype:condition)
	mcols(DESeqDataSet) <- annotation_info;
	
	return (DESeqDataSet);
}




#'	=======================================================================
#'	/*
#'	 *		6.	extractEfficiencychange()
#'	 *
#'	 *		Extract translational efficiency (TE) and TE changes with
#'	 *		interaction term design
#'	 *
#'	 *		Arguments:
#'	 *
#'	 *		dds_object:
#'	 *		A DESeq object returned from running of DESeq(dds) or 
#'	 *		nbinomWaldTest(dds). The design of dds)object must be
#'	 *		~ genotype + condition + genotype:condition.
#'	 *
#'	 *		control_name, mutant_genotype
#'	 *		Character vectors, names of control and mutabt samples
#'	 *
#'	 *	
#'	 *		Return:
#'	 *		DESeqDataSet with new elements added. 
#'	 *
#'	 *
#'	 *		Note: 	All results are save in file and returned object
#'	 *			 	is for saving and debugging purposes.
#'	 *
#'	 */
#'
extractEfficiencyChange <- function(dds_object, control_name, 
			mutant_name, efficiency_type="TE")
{
	TE_pattern  <- paste0("_", efficiency_type, "_with_");
	TEC_pattern <- paste0(efficiency_type, "_change_");
	dds <- dds_object;
	
	#*		The translational efficiency of control sample(s)
	#*		(condition effect for genotype I), use 
	#*
	#*		results(dds, contrast=c("condition","Ribo","mRNA"))  # or 
	#*		results(dds, name="condition_Ribo_vs_mRNA")

	control_TE <- results(dds, contrast=c("condition","Ribo","mRNA"), alpha=0.01);
	result2save_control <- data.frame(control_TE, mcols(dds));

	ctl_out <- paste0(control_name, TE_pattern, mutant_name, ".txt");
	write.table(result2save_control, file=ctl_out, sep="\t", 
				quote=FALSE, row.names=TRUE, col.names=TRUE);


	#* 	The translational efficiency of mutant sample(s) 
	#*	(condition effect for genotype II)
	#*	Per example of results() documentation:
	#*	results(dds, list( c("condition_B_vs_A","genotypeII.conditionB") ))

	mutant_TE <- results(dds, 
		list(c(resultsNames(dds)[3], resultsNames(dds)[4])), alpha=0.01);
	result2save_mutant <- data.frame(mutant_TE, mcols(dds));

	mutant_out <- paste0(mutant_name, TE_pattern, control_name, ".txt");
	write.table(result2save_mutant, file=mutant_out, sep="\t", 
		quote=FALSE, row.names=TRUE, col.names=TRUE);

    	#*	The TEC (translational efficiency change) of mutant sample(s):
    	#* 	the interaction term, answering: is the condition effect *different* 
    	#* 	across genotypes? 
    	#*	--------------------------------------------------------------------
    	#* 		results(dds, name="genotypeII.conditionB") 
    
    	TEC_mutant <- results(dds, name=resultsNames(dds)[4], alpha=0.01);
	result2save_TEC <- data.frame(TEC_mutant, mcols(dds));
	
	TEC_out <- paste0(TEC_pattern, mutant_name, "_vs_", control_name, ".txt");
	write.table(result2save_TEC, file=TEC_out, sep="\t",	
		 quote=FALSE, row.names=TRUE, col.names=TRUE);

	return (dds);
}




#'	=======================================================================
#'	/*
#'	 *		7.	extractTranscriptionChange()
#'	 *
#'	 *		Extract mRNA and Ribo changes with group variables
#'	 *
#'	 *		Arguments:
#'	 *
#'	 *		dds_object:
#'	 *		A DESeq object returned from running of DESeq(dds) or 
#'	 *		nbinomWaldTest(dds). The design of dds_object must be
#'	 *		~ group.
#'	 *
#'	 *		control_name, mutant_genotype
#'	 *		Character vector, names of control and mutabt samples
#'	 *
#'	 *	
#'	 *		Return:
#'	 *		DESeqDataSet with new elements added. 
#'	 *
#'	 *
#'	 *		Note: 	All results are save in file and returned object
#'	 *			 	is for saving and debugging purposes.
#'	 *
#'	 */
extractTranscriptionChange <- function(dds_object, 
			control_name, mutant_name,
			change_one="mRNA", change_two="Ribo")
{
	pattern_one <- paste0("_", change_one, "_change_vs_");
	pattern_two <- paste0("_", change_two, "_change_vs_");

	dds <- dds_object;

	#*	new design by group variables
	#*	------------------------------------------------
	#group <- paste0(dds$genotype, dds$condition)
	#dds$group <- factor(group);
	#design(dds) <- ~ group;
	
	pair_names <- unique(as.character(dds$group));
	
	mRNA_change <- results(dds, 
		contrast=c("group", pair_names[2], pair_names[1]), alpha=0.01);
	result2save_mRNA <- data.frame(mRNA_change, mcols(dds));
	
	mRNA_out <- paste0(mutant_name, pattern_one, control_name,".txt");
	write.table(result2save_mRNA, file=mRNA_out, sep="\t",	quote=FALSE, 
					row.names=TRUE, col.names=TRUE);
		
	Ribo_change <- results(dds,
		contrast=c("group", pair_names[4], pair_names[3]), alpha=0.01);
	result2save_Ribo <- data.frame(Ribo_change, mcols(dds));
	
	Ribo_out <- paste0(mutant_name, pattern_two, control_name,".txt");
	write.table(result2save_Ribo, file=Ribo_out, sep="\t",	quote=FALSE, 
			row.names=TRUE, col.names=TRUE);

	return (dds);
}




#'	=======================================================================
#'	/*	
#'	 *		8.	quickDESeq2Test()
#'	 *
#'	 *		Perform DESeq analysis with one call
#'	 *
#'	 *		Arguments:
#'	 *
#'	 *		count_table:
#'	 *		Numeric matrix with mRNA counts and Ribo Fp counts.
#'	 *
#'	 *		Ribo_wildtype, Ribo_mutants, 
#'	 *		RNA_wildtype, mRNA_mutants:
#'	 *		Positive integer vectors, column numbers of counts 
#'	 *		for each group in count matrix
#'	 *	
#'	 *		control_name, mutant_genotype
#'	 *		Character vector, names of control and mutabt samples
#'	 *
#'	 *		mRNA_level, Ribo_level:
#'	 *		Numeric, thresholds to filter out the RNA read and Ribo 
#'	 *		fragment counts
#'	 *					
#'	 *		annotation_file:
#'	 *		Character vector, name of gene annotation file
#'	 *	
#'	 *		
#'	 *		Return:	
#'	 *		None. All outputs will be saved in files.
#'	 */
#'	 

quickDESeq2Test <- function(count_table, 
			Ribo_wildtype, Ribo_mutants, 
			mRNA_wildtype, mRNA_mutants, 
			control_name, mutant_name,
			mRNA_level, Ribo_level,			
			annotation_file)
{
	count_matrix <- getCountMatrixFromTable(count_table, 
			Ribo_wildtype, Ribo_mutants, 
			mRNA_wildtype, mRNA_mutants);

	count_matrix <- filterCountMatrix(count_matrix, 
			mRNA_col, ribo_col,
			mRNA_level, Ribo_level);

	gene_list <- rownames(count_matrix);
	gene_info <- getAnnotationInfo(annotation_file, gene_list);
	
	num_Ribo_wildtype <- length(Ribo_wildtype);
	num_Ribo_mutant   <- length(Ribo_mutants);
	num_mRNA_wildtype <- length(mRNA_wildtype);
	num_mRNA_mutant   <- length(mRNA_mutants);

	dds <- getDESeqDataSet(count_matrix, num_Ribo_wildtype, 
			num_Ribo_mutant, num_mRNA_wildtype, num_mRNA_mutant, 
			gene_info);

	dds_TE <- extractTEandTEchange(dds, control_name, mutant_name);
	TE_file <- paste0(mutant_name, "_vs_", control_name, "_TE_change.RData");
	save(dds_TE, file=TE_file);
	
	dds_RC <- extractRNAandRiboChange(dds, control_name, mutant_name);
	RC_file <- paste0(mutant_name, "_vs_", control_name, "_riboChange.RData")
	save(dds_RC, file=RC_file);
	
	normalized_counts <- counts(dds_TE, normalized=TRUE);
	write.table(normalized_counts, sep="\t", quote=FALSE,
		row.names=TRUE, col.names=TRUE,
		file=paste0(mutant_name,"_normalized_counts_from_DESeq2.txt"));
}




#'		=====================================================================
#'
#'		9.	getUORFCountMatrixFromTwoFileSets()
#'
#'			Generate count table from single count files for DESeq2 analysis 
#'			with default normalization or normalization by subsets. Count 
#'			files must include both uorf count files and gene cds count files.
#'			Unique file name patterns should be contained in uorf count files
#'			and gene cds count files for distinguishing them each other. Also
#'			row names of uorf counts must contain gene name and uorf name, and
#'			a common pattern between gene name and uorf name. Each gene name
#'			in row names of uorf counts must be in row names of cds counts.
#'					
#'		Argument:
#'
#'			file_directory:	
#'			character vector, directory where single count files are stored.
#'						
#'			ourf_file_pattern, cds_file_pattern:	
#'			character vectors, pattern in each type of count files.
#'
#'			count_column: 
#'			Possitive interger greater than 0. the column of raw count in 
#'			count file.
#'
#'			rowname_column: 
#'			Possitive interger, which column will be used as row names.
#'			Set to 0 if count files are output from R write.table() with 
#'			row.names=TRUE. 
#'
#'			has.header:
#'			Logic, if the input files has headers.
#'
#'			seperator:
#'			character vector, unique pattern to separate gene name and
#'			uorf if in uorf names. It CANNOT be any character in part 
#'			of gene name or uorf id in uorf names.
#'
#'		Return:
#'
#'		A data matrix with raw foot print counts. The left half of the matrix
#'		is fp counts of uorf regions for each sample and the right half is
#'		teh fp counts of matched gene cds regions.
#'
#'		Example:
#'
#'		file_directory <- paste0("W:/NICHD/Dr_Hinnebusch/Fardin/",
#'			"Fardin_Data_Uorf_Analysis/Fardin_eIF2A_uorf_DESeq2");
#'		
#'		uorf_count_matrix <- getUorfCountMatrixFromFiles(file_directory); 
#'							
#'
#'

getUORFCountMatrixFromTwoFileSets <- function(file_directory, 
			uorf_file_pattern="uorf_conserved_fpcounts.txt", 
			cds_file_pattern="cds_for_uorf_fpcounts.txt",
			count_column=2, rowname_column=0, 
			has.header=TRUE, seperator="\\.")
{
	#*	fp counts based on uorf regions
	#*	-----------------------------------------------------
	uorf_counts <- getCountMatrixFromFiles(file_directory, 
				uorf_file_pattern, count_column=2, 
				rowname_column=0, has.header=TRUE);
	colnames(uorf_counts) <- sub(uorf_file_pattern, "_uorf",
							colnames(uorf_counts));

	#*	fp counts based on transcript cds regions
	#*	-----------------------------------------------------
	cds_counts  <- getCountMatrixFromFiles(file_directory, 
							cds_file_pattern, count_column, 
							rowname_column, has.header);
	colnames(cds_counts) <- sub(cds_file_pattern, "_cds",
							colnames(cds_counts));
	
	#*	match rows by gene name and merge two matrix as one
	#*	-------------------------------------------------------
	cds_gene <- rownames(cds_counts);
	uorf_gene <- sub(paste0(seperator, ".{,1}"), "", 
						rownames(uorf_counts));

	cds_rows <- match(uorf_gene, cds_gene);
	if(length(is.na(cds_rows)) > 0)
		message("Some uorf do not match any gene.")
	count_matrix <- cbind(uorf_counts, cds_counts[cds_rows]);
	
	return (count_matrix);
}




#'		=====================================================================
#'
#'		10.	getUorfCountMatrixInFujunFormat()
#'
#'			Generate count table from single count files with Fujun's method
#'			for DESeq2 analysis. Each count file contains both uorf fp counts
#'			and gene cds fp counts, usually based on a bed file containing
#'			both uorf and cds definition. Each row name for uorf rows must 
#'			have a gene name and uorf identifier, and the gene names in uorf
#'			rows must be in row names of cds counts.
#'
#'			The final count matrix will have four parts:
#'
#'			1)	Top left:		fp counts of uorf region for each sample
#'			2)	Top right:		fp counts of matched gene cds region
#'			3)	Bottom left:	fp counts of all gene cds region
#'			4)	Bottom right:	fp counts of all gene cds region
#'
#'		Argument:
#'
#'			file_directory:	
#'			character vector, directory where single count files are stored.
#'						
#'			uorf_file_pattern:	
#'			character vectors, pattern in uorf fp count files.
#'
#'			mRNA_file_pattern:
#'			character vectors, pattern in mRNA count files. If null, relavent
#'			part will be extracted from cds part of uorf counts.
#'
#'			count_column: 
#'			Possitive interger greater than 0. the column of raw count in 
#'			count file.
#'
#'			rowname_column: 
#'			Possitive interger, which column will be used as row names.
#'			Set to 0 if count files are output from R write.table() with 
#'			row.names=TRUE. 
#'
#'			has.header: 
#'			logic, if both count files has column headers.
#'
#'			separator:
#'			character vector, unique pattern in uorf names used to 
#'			extract gene names. uorf names must follow the format of
#'			gene_name + separator + unique uorf id. The seperator
#'			cannot be a pattern existing in any gene names.
#'
#'		Return:
#'		
#'		A data frame with contents described above.
#'
#'

getUorfCountMatrixInFujunFormat <- function(file_directory, 
			uorf_file_pattern="uorf_conserved_fpcounts.txt", 
			cds_file_pattern="cds_for_uorf_fpcounts.txt",
			count_column=2, rowname_column=0, has.header=TRUE)
{
	#*	fp counts based on uorf regions
	#*	-----------------------------------------------------
	uorf_counts <- getCountMatrixFromFiles(file_directory, 
				uorf_file_pattern, count_column=2, 
				rowname_column=0, has.header=TRUE);
	colnames(uorf_counts) <- sub(uorf_file_pattern, "_uorf",
							colnames(uorf_counts));

	#*	fp counts based on transcript cds regions
	#*	-----------------------------------------------------
	cds_counts  <- getCountMatrixFromFiles(file_directory, 
							cds_file_pattern, count_column, 
							rowname_column, has.header);
	colnames(cds_counts) <- sub(cds_file_pattern, "_cds",
							colnames(cds_counts));
	
	#*	merge two matrix as one
	#*	-------------------------------------------------------
	count_matrix <- cbind(uorf_counts, cds_counts);

	return (count_matrix);
}



#'		=====================================================================
#'
#'		11.		getDESeqDasetWithSubsetSizeFactors()
#'							
#'		Generate DESeqDataSet from count matrix and assign size factors
#'		by condition (e.g., cds fp counts and uorf fp counts)
#'							
#'
#'		Arguments:
#'							
#'		count_matrix: 
#'		Numeric matrix with rows for genes and columns for samples, 
#'		raw count data for both conditions
#'
#'		sample_list: 
#'		Character vectors, sample type for each sample (column) in 
#'		count_matrix. The order must match to colnames(count_matrix)
#'
#'				
#'		Return:
#'		A DESeqDataSet object with size factors.
#'							
#'
#'
getDESeqDasetWithSubsetSizeFactors <- function(count_matrix, 
			sample_list=c(rep("cds_wt",  2), rep("cds_mt",  2), 
						  rep("uorf_wt", 2), rep("uorf_mt", 2)))
{
	#'	Order the columns of count matrix
	cds_wt  <- grep("cds_wt", sample_list);
	cds_mt  <- grep("cds_mt", sample_list);
	uorf_wt <- grep("uorf_wt", sample_list);
	uorf_mt <- grep("uorf_mt", sample_list)
	
	cds_col  <- c(cds_wt, cds_mt);
	uorf_col <- c(uorf_wt, uorf_mt);
	if(length(c(cds_col, uorf_col)) != ncol(count_matrix))
		stop("Samples in sample_list and count_matrix does not match.");
		
	count_matrix <- count_matrix[, c(cds_col, uorf_col)];

	cds_samples <- count_matrix[,cds_col];
	cds_dds <- DESeqDataSetFromMatrix(
		countData=cds_samples, 
		colData=DataFrame(
			group=factor(c(rep("wildtype", length(cds_wt)), 
						 rep("mutant", length(cds_mt)))), 
			row.names=colnames(cds_samples)), 
		design= ~group);
	cds_dds <- estimateSizeFactors(cds_dds);

	uorf_samples <- count_matrix[,uorf_col]
	uorf_dds <- DESeqDataSetFromMatrix(
		countData=uorf_samples, 
		colData=DataFrame(
			group=factor(c(rep("wildtype", length(uorf_wt)), 
						 rep("mutant", length(uorf_mt)))), 
			row.names=colnames(uorf_samples)), 
		design= ~group)
	uorf_dds <- estimateSizeFactors(uorf_dds);

	working_dds <- getDESeqDataSet(count_matrix, 
			length(uorf_wt), length(uorf_mt), 
			length(cds_wt), length(cds_mt), 
			annotation_info=NULL)

	working_dds$sizeFactor <- c(cds_dds$sizeFactor, 
					uorf_dds$sizeFactor);

	return (working_dds);
}




#'	=======================================================================
#'	/*	
#'	 *		12.	getDESeqResults()
#*	 *
#*	 *		Get DESeq object from DESeq() with a DESeqDataSet returned 
#'	 *		from getDESeqDataSet() or perform estimateDispersion() and  
#'	 *		nbinomWaldTest() with the DESeqDataSet returned from the
#'	 *		getDESeqDasetWithSubsetSizeFactors() function call.
#'	 *			  
#'	 * 
#'	 *		Arguments:
#'	 *	
#'	 *		deseq_dataset:
#'	 *		A DESeq object returned from getDESeqDataSet() or from
#'	 *		getDESeqDasetWithSubsetSizeFactors()
#'	 *
#'	 *		has.SizeFactors:
#'	 *		Logic, if the deseq_daaset has size factor or not
#'	 *
#'	 *		reset.design:
#'	 *		Logic, if need reset design model. The default design is
#'	 *		~ genotype + condition + genotype:condition whihc is for 
#'	 *		translational efficiency test. For tranascription test,
#'	 *		it must be changed to ~group
#'	 *
#'	 *		Return:
#'	 *		A DESeq object with all test results
#'	 */

getDESeqResults <- function(deseq_dataset, has.SizeFactors=FALSE,
		reset.design=FALSE, fit_type="parametric")
{
	dds <- deseq_dataset;
	
	#*	new design by group variables
	#*	-----------------------------------------
	if(reset.design == TRUE) {
		group <- paste0(dds$genotype, dds$condition)
		dds$group <- factor(group);
		design(dds) <- ~ group;	
	}

	if(has.SizeFactors == FALSE) {
		dds <- DESeq(dds, fitType=fit_type);
	} else {
		dds <- estimateDispersions(dds, fitType=fit_type);
		dds <- nbinomWaldTest(dds);
	}
	
	return (dds);
}




#'	=======================================================================
#'	/*	
#'	 *		13.		getUORFCountMatrixFromOneFileSet()
#'	 *
#'	 *		Generate uorf count matrix from files which contains fp counts
#'	 *		for uorf and cds based on one bed file. Genes of uorf must be
#'	 *		included in both uorf rows and gene rows such as defined in 
#'	 *		yeast_all_plus_uorf2721.bed file.
#'	 *
#'	 *
#'	 *		Arguments:
#'	 *
#'	 *		directory_name:
#'	 *		Character vector, the directory name where raw count files
#'	 *		can be found. No other files in this directory.
#'	 *
#'	 *		file_name_pattern:
#'	 *		Character vector, the common pattern of raw count files.
#'	 *
#'	 *		count_column:
#'	 *		Non-negative integer, the column of raw count value.
#'	 *
#'	 *		rowname_column:
#'	 *		Non-negative integer, the column in raw count file for row 
#'	 *		names. 0 for raw count files saved by write.table with 
#'	 *		row.names=TRUE
#'	 *
#'	 *		has.header:
#'	 *		Logical, if the raw count files have column headers.
#'	 *
#'	 *		gene_ID_patter:
#'	 *		Character vector, unique pattern of gene ID used to 
#'	 *		distinguish gene ID from uorf ID
#'	 *
#'	 *		uorf_ID_patter:
#'	 *		Character vector, unique pattern of uorf ID used to 
#'	 *		distinguish uorf ID from gene ID
#'	 *
#'	 *
#'	 *
getUORCountMatrixFromOneFileSet <- function(directory_name, 
			uorf_file_pattern, mrna_file_pattern=NULL, 
			count_column=2, rowname_column=0, has.header=TRUE, 	
			uorf_ID_patter1="^.{4}-", uorf_ID_patter2=NULL)
{
	uorf_counts <- getCountMatrixFromFiles(directory_name, 
							uorf_file_pattern, count_column, 
							rowname_column, has.header);
	
	colnames(uorf_counts) <- paste0(colnames(uorf_counts), "_uorf");
	
	uorf_genes <- sub(uorf_ID_patter1, "", rownames(uorf_counts));
	if(!is.null(uorf_ID_patter2)) 
		uorf_genes <- sub(uorf_ID_patter2, "", uorf_genes);
	
	if(is.null(mrna_file_pattern)) {
		cds_rows <- match(uorf_genes, rownames(uorf_counts));
		cds_part <- uorf_counts[cds_rows,];
		colnames(cds_part) <- sub("_uorf$", "_cds", colnames(cds_part));
	} else {
		mrna_counts <- getCountMatrixFromFiles(directory_name, 
							mrna_file_pattern, count_column, 
							rowname_column, has.header);
		colnames(mrna_counts) <- paste0(colnames(mrna_counts), "_mrna");
		
		cds_rows <- match(uorf_genes, rownames(mrna_counts));
		cds_part <- mrna_counts[cds_rows,];
	}
	
	count_matrix <- cbind(uorf_counts, cds_part);

	return (count_matrix);
}








#*	End of Ribosomal_Profiling_DESeq2_Analysis_Source.R
#*
#*	=========================================================================










