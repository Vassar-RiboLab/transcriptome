#* 1. addChangeClass(df, log2FoldChange, pval, TE_change)
#* 
#* Function that adds a TE change up, down, or unchanged column to a dataset, 
#* using provided log2FoldChange and p-value columns within the dataset. 
#* 
#* Arguments: 
#* 
#* df:
#* DataFrame object containing log2FoldChange and p-val columns.
#* 
#* l2fc:
#* String - df column containing log2FoldChange values.
#* 
#* pval:
#* String - df column containing p-values.
#* 
#* TE_change:
#* String - Name of final TE change column that is added to df.
#* 
#* 
#* Return:
#* DataFrame object - df with TE change column.
#*

addChangeClass <- function(df, l2fc, pval, TE_change) {
  r <- df
  r$up<-ifelse(r[[l2fc]] > 0 & r[[pval]] < 0.05, "Positive","notup")
  r$down<-ifelse(r[[l2fc]] < 0 & r[[pval]] < 0.05, "Negative","notdown")
  r$unchanged<-ifelse(r$up == "Positive" | r$down == "Negative", "changed", "Insignificant")
 
  df[[TE_change]]<-ifelse(r$unchanged == "Insignificant", "Insignificant", 
           ifelse(r$down=="Negative", "Negative", "Positive"))
  
  return(df);
}

#* 2. addChangeBinary(df, log2FoldChange, pval, TE_change)
#* 
#* Function that adds a TE change up, down, or unchanged column to a dataset, 
#* using provided log2FoldChange and p-value columns within the dataset. 
#* 
#* Only differs from addChangeClass by log2FoldChange cutoff. If greater than 0 and
#* pval < 0.05, then up. If less than 0 and pval < 0.05, then down. If pval > 0.05, 
#* or log2FoldChange = 0 (very unlikely), then unchanged.
#* 
#* This function is primarily used for binary classification models. The user is
#* expected to eliminate the unchanged category because it contains noisy data
#* that confuses the model.
#* 
#* Arguments: 
#* 
#* df:
#* DataFrame object containing log2FoldChange and p-val columns.
#* 
#* l2fc:
#* String - df column containing log2FoldChange values.
#* 
#* pval:
#* String - df column containing p-values.
#* 
#* TE_change:
#* String - Name of final TE change column that is added to df.
#* 
#* 
#* Return:
#* DataFrame object - df with TE change column.
#*

addChangeBinary <- function(df, l2fc, pval, TE_change) {
  r <- df
  r$up<-ifelse(r[[l2fc]] > 0 & r[[pval]] < 0.05, "up","notup")
  r$down<-ifelse(r[[l2fc]] < 0 & r[[pval]] < 0.05, "down","notdown")
  r$unchanged<-ifelse(r$up == "up" | r$down == "down", "changed", "unchanged")
  
  df[[TE_change]]<-ifelse(r$unchanged == "unchanged", "unchanged", 
                          ifelse(r$down=="down", "down", "up"))
  
  df <- df[df[[TE_change]] != "unchanged",]
  
  return(df);
}
