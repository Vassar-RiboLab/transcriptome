## Template scripts for running the current iteration of the Long-read Clustering pipeline.

The current implementation uses HDBSCAN to cluster long-reads based on their transcriptome start and end sites.

Detailed instructions for modifying the scripts for personal use are included in the scripts' comments.

__Usage:__
  * You must change the paths in both the _cluster\_transcripts\_template.sh_ and the _run\_wf-transcriptomes\_on\_cluster\_output\_template.sh_ scripts to reflect the locations of your input data (reads output by MinKNOW, and genome reference files).
    * Modify the sample sheet to reflect your sample barcode names.
  * First run the cluster\_transcripts script, then pipe the output into the run\_wf-transcriptomes script.
    * The cluster\_transcripts script performs the HDBSCAN clustering to generate a reference transcriptome (GTF).
    * This reference transcriptome is given to wf-transcriptomes (fixed\_annotation mode to avoid Bambu transcript discovery) for quantification via Bambu. 

__Motivation:__

We are primarily interested in the _de\_analysis_ count files for calculating Translational Efficiency change with DESeq2.
  * wf-trascriptomes uses DESeq2 for its de\_analysis, although it currently does not support custom model design which we use to compute TE change, so we opt to run DESeq2 separately on the output (see PolyProfiling\_example.R in transcriptome/DE\_analysis)
  * These count files may be used as quality control and to measure accuracy of the pipeline.
    * For one, we can measure correlation between biological replicates to assess consistency. Differences here usually indicate problems during sequencing.
    * We can also use the DESeq2 output to compare with Ribosome Profiling TE change, and TE change from other (short-read) Polysome Profiling experiments.

We are secondarily interested in the w\_f-transcriptome _SQANTI3_ output to evaluate our method against other transcriptome generation techniques.
  * Our next step should be to compare the accuracy/precision/plausability of our generated transcriptomes to UNAGI, Bambu, etc. based on SANTI3 output.
  * Additionally, we may iteratively improve upon this pipeline by experimenting with different clustering techniques (K-means, simple dynamic window, etc.) or implementing smarter filters (e.g. borrowing from UNAGI), evaluating performance based on the SQANTI3 output.

