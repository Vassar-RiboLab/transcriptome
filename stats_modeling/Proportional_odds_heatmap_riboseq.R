library(dplyr)
library(ggplot2)
library(ggpubr)
library(tidyr)
library(MASS)
library(scales)
library(latex2exp)

# 12/11/25 here, I want to show the relationships between all experiment TEC's (Riboseq, shortread, TMT-MS, DIA, eventually longread)
# and the mRNA variables (5'UTR length, CDS length, average PARS, etc.) in a single heatmap.
# I want to use multinomial regression (negative vs. unchanged vs. positive) - how can I represent as a single value?

# Changed to display significance based on adjusted 
# Wald Test p-vals from model t-values next to OR
plot_ordered_heatmap <- function(data, input_vars, outcome_vars) {
  
  results_list <- list()
  
  # --- STEP 1: LOOP & COLLECT RAW P-VALUES ---
  for (outcome in outcome_vars) {
    for (input in input_vars) {
      tryCatch({
        fmla <- as.formula(paste(outcome, "~", input))
        model <- MASS::polr(fmla, data = data, Hess = TRUE)
        
        # Calculate Raw P-value
        ctable <- coef(summary(model))
        row_idx <- which(rownames(ctable) == input)
        if(length(row_idx) == 0) row_idx <- 1 
        t_value <- ctable[row_idx, "t value"]
        raw_p <- 2 * pnorm(abs(t_value), lower.tail = FALSE)
        
        # Get OR
        beta <- coef(model)[input]
        if(is.na(beta)) beta <- coef(model)[1]
        or <- exp(beta)
        
        results_list[[paste(outcome, input)]] <- data.frame(
          Outcome = outcome,
          Input = input,
          OR = unname(or),
          LogOR = unname(beta),
          RawP = raw_p   # <--- Store the RAW p-value, don't make stars yet!
        )
        
      }, error = function(e) {
        # Handle errors
        results_list[[paste(outcome, input)]] <- data.frame(
          Outcome = outcome, Input = input, OR = NA, LogOR = NA, RawP = NA
        )
      })
    }
  }
  
  # Bind all results together
  plot_data <- do.call(rbind, results_list)
  
  # --- STEP 2: APPLY CORRECTION (FDR) ---
  
  # Adjust p-values using Benjamini-Hochberg (FDR)
  # We only adjust non-NA values
  plot_data$AdjP <- p.adjust(plot_data$RawP, method = "fdr")
  
  # --- STEP 3: GENERATE STARS BASED ON ADJUSTED P ---
  
  plot_data <- plot_data %>%
    mutate(
      Stars = case_when(
        AdjP < 0.001 ~ "***",
        AdjP < 0.01  ~ "**",
        AdjP < 0.05  ~ "*",
        TRUE         ~ ""
      ),
      Label = paste0(round(LogOR, 2), Stars)
    )
  
  p <- ggplot(plot_data, aes(x = Outcome, y = Input, fill = LogOR)) +
    geom_tile(color = "white") +
    geom_text(aes(label = Label), color = "black", size = 4) +
    scale_fill_gradient2(
      low = "#B2182B",   # Red (Low OR / Shift Lower)
      mid = "#F7F7F7",   # White (Neutral)
      high = "#2166AC",  # Blue (High OR / Shift Higher)
      midpoint = 0,
      na.value = "grey50",
      limits = c(-1,1),
      name = "Log Odds Ratio",
      oob = scales::squish
    ) +
    theme_minimal() +
    labs(
      x = "Mutations",
      y = "mRNA features"
    ) +
    theme(
      text = element_text(size=14),
      axis.text.x = element_text(angle = 0, hjust = 0.5),
      panel.grid = element_blank()
    )
  return(p)
}

# Apply to our data
df <- read.csv("~/RiboLabData/cmikulski/Data/Big_datasets/Super_dataset_with_CSHL_utr_stats.csv")

# Need to create TE change classes
source("~/RiboLabData/cmikulski/source/TE_utils.R")

# The classes are c("Negative", "Insignificant", "Positive")
# Create classes for each TEC set
df_change <- df
df_change <- addChangeClass(df_change, "Degron_log2FoldChange", "Degron_padj", "Degron")
df_change <- addChangeClass(df_change, "DK_log2FoldChange", "DK_padj", "DDKK")
df_change <- addChangeClass(df_change, "L2FC_TE_4798_rseq2025", "padj_TE_4798_rseq2025", "Delta8")
df_change <- addChangeClass(df_change, "L2FC_TE_H725P_rseq2025", "padj_TE_H725P_rseq2025", "H725P")

# Mutate and rename the variables
df_change <- df_change %>% 
  mutate(
    # Reference_UTR5length = as.vector(scale(log2(abs(utr5_length + 1)))), 
    UTR5_length = as.vector(scale(log2(Pelechano_UTR5length_median + 1))),
    UTR3_length = as.vector(scale(log2(Pelechano_UTR3length_median + 1))),
    UTR5_STDEV = as.vector(scale(Pelechano_UTR5length_SD)),
    UTR3_STDEV = as.vector(scale(Pelechano_UTR3length_SD)),
     ORF_length = as.vector(scale(log2(SGD_ORFlength.x + 1))),
     max_utr5_PARS = as.vector(scale(max_utr5_PARS)),
     max_utr3_PARS = as.vector(scale(max_utr3_PARS)),
     max_pars = as.vector(scale(max_utr5_PARS)),
     start30_PARS = as.vector(scale(start30_PARS)),
     context_score = as.vector(scale(context)),
     near_cognate_uORF_count = as.vector(scale(log2(nearcog_uORFs + 1))),
     mean_utr5_PARS = as.vector(scale(mean_utr5_PARS)),
     mean_utr3_PARS = as.vector(scale(mean_utr3_PARS)),
     mean_CDS_PARS = as.vector(scale(mean_CDS_PARS)),
     max_CDS_PARS = as.vector(scale(max_CDS_PARS)),
     plus30_PARS = as.vector(scale(plus30_PARS)), 
     first30_PARS = as.vector(scale(first30_PARS)) 
         )

# Define which input variables to use in the heatmap
# Variables selected based on random forest importance ranks and domain knowledge
inputs <- c(
            "UTR5_length", 
            "UTR3_length",
            "max_utr5_PARS", 
            "start30_PARS", 
            "plus30_PARS",
            "UTR5_STDEV",
            "UTR3_STDEV",
            "ORF_length", 
            "context_score", 
            "near_cognate_uORF_count",
            "mean_utr5_PARS",
            "mean_utr3_PARS",
            "mean_CDS_PARS",
            "max_CDS_PARS",
            "plus30_PARS",
            "first30_PARS"
            )
            

# Need to factor outcome lists
df_change$Degron <- factor(df_change$Degron, 
                                   levels = c("Negative", "Insignificant", "Positive"),
                                   ordered = TRUE)
levels(df_change$Degron)

df_change$DDKK <- factor(df_change$DDKK, 
                                   levels = c("Negative", "Insignificant", "Positive"),
                                   ordered = TRUE)
levels(df_change$DDKK)

df_change$Delta8 <- factor(df_change$Delta8, 
                                   levels = c("Negative", "Insignificant", "Positive"),
                                   ordered = TRUE)
levels(df_change$Delta8)

df_change$H725P <- factor(df_change$H725P, 
                                   levels = c("Negative", "Insignificant", "Positive"),
                                   ordered = TRUE)

levels(df_change$H725P)

#List of outcome variables (different experiment TEC's)
outcomes <- c("DDKK", "Degron", "Delta8", "H725P")

# Make plot
heatmap <- plot_ordered_heatmap(df_change, inputs, outcomes)
heatmap

setwd("~/Research/Aitken_lab/Thesis/Thesis_latex/figures/LogOdds_Heatmap/")

# Save plot to pdf
ggsave("Rseq2023_log_odds_heatmap.png",
        heatmap, 
        width=8,
        height=6,
        device=png)


# Pearson correlation heatmap

# 1. Filter for only the valid inputs that exist in the dataframe
valid_inputs <- intersect(inputs, colnames(df_change))

# 2. Subset the data and drop NAs to calculate correlation
feat_data <- df_change %>%
  dplyr::select(all_of(valid_inputs)) %>%
  drop_na()

# 3. Calculate the Pearson correlation matrix
cor_matrix <- cor(feat_data, method = "pearson")

# 4. Convert the matrix into a long format dataframe for ggplot
cor_df <- as.data.frame(as.table(cor_matrix))
colnames(cor_df) <- c("Feature1", "Feature2", "Correlation")

# 5. Plot the correlation heatmap
corr_plot <- ggplot(cor_df, aes(x = Feature1, y = Feature2, fill = Correlation)) +
  geom_tile(color = "white") +
  
  # Add the actual correlation numbers to the tiles
  geom_text(aes(label = round(Correlation, 2)), color = "black", size = 3) +
  
  # Use the same Blue/Red diverging scale you used in your log-odds plot
  scale_fill_gradient2(
    low = "#B2182B",   # Red (Strong negative correlation)
    mid = "#F7F7F7",   # White (No correlation)
    high = "#2166AC",  # Blue (Strong positive correlation)
    midpoint = 0,
    limits = c(-1, 1),
    name = "Pearson\nCorrelation"
  ) +
  theme_minimal() +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme(
    text = element_text(size = 12),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  )

print(corr_plot)
