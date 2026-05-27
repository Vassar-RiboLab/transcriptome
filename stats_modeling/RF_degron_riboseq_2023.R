library(dplyr)
library(stats)
library(caret)
library(randomForest)

setwd("~/RiboLabData/cmikulski/Results_and_graphs/ASBMB/RF_importance_ranking/")

source("~/RiboLabData/cmikulski/source/TE_utils.R")

df <- read.csv("~/RiboLabData/cmikulski/Data/Colossal_dataset_with_custom_pipeline_CSHL2023_utr5lengths.csv")


df <- addChangeBinary(df, "Degron_log2FoldChange", "Degron_padj", "Degron_changed")



mutation_name = "Degron_changed"

data <- df %>% dplyr::select(all_of(mutation_name), 
              fputr_pct_gc_CSHL_degron,
              tputr_pct_gc_CSHL_degron,
              fputr_length_CSHL_degron,
              tputr_length_CSHL_degron,
             start30, 
             plus30, 
             max30, 
             first30,
             #"mean_pars", "total_pars", "max_pars",
             context, 
             utr5_length, 
             #"Pelechano_UTR5length", 
             Jiri_CDSlength,
             #"Jiri_transcript_length", 
             AMAYAA, 
             #"Gilbert_eIF3bound", 
             #"isoform_count", 
             #"cognate_uORFs",
             nearcog_uORFs)
              

data$utr5_length <- abs(data$utr5_length)


# Relevel TE change groups to make unchanged reference
#data$changed <- factor(data$changed)
#data$changed <- relevel(data$changed, ref="unchanged")
data$changed <- factor(data[[mutation_name]])
data[c(mutation_name)] <- list(NULL)

data <- data[!is.na(data$changed),]
predictors <- setdiff(names(data), "changed")

#data <- data [!is.na(data$changed),]
#predictors <- setdiff(names(data), "changed")

# Need to clean data
for (col in predictors) {
  # Check if the column has any NAs
  if (any(is.na(data[[col]]))) {
    
    # If it's a numeric column, impute with the median
    if (is.numeric(data[[col]])) {
      median_val <- median(data[[col]], na.rm = TRUE)
      data[[col]][is.na(data[[col]])] <- median_val
      print(paste("Imputed NAs in numeric column:", col))
    }
    
    # If it's a factor/character column, convert NAs to a new level called "Missing"
    else if (is.factor(data[[col]])) {
      # Add a new level to the factor for "Missing"
      levels(data[[col]]) <- c(levels(data[[col]]), "Missing")
      data[[col]][is.na(data[[col]])] <- "Missing"
      print(paste("Converted NAs to 'Missing' level in factor column:", col))
    }
    else if (is.character(data[[col]])) {
      data[[col]][is.na(data[[col]])] <- "Missing"
      print(paste("Converted NAs to 'Missing' in character column:", col))
    }
  }
}

sapply(data, function(x) sum(is.na(x)))

# 1. Shuffle and split data into training and testing sets
set.seed(123)
random_indices <- sample(nrow(data))
data <- data[random_indices, ]

# Save this dataset
# write.csv(data, "Riboseq_Degron_DataSet_Imputed.csv", row.names = FALSE)

train_index <- createDataPartition(data$changed, p = 0.8, list = FALSE, times = 1)

train_set <- data[train_index,]
test_set <- data[-train_index,]

cat(sprintf("Training set dimensions: %d rows, %d columns\n", nrow(train_set), ncol(train_set)))
cat(sprintf("Testing set dimensions: %d rows, %d columns\n\n", nrow(test_set), ncol(test_set)))


#----------------------------------------------------#
#------------Random forest---------------------------#
#----------------------------------------------------#

set.seed(42)
rf_model <- randomForest(
  changed ~ .,
  data = train_set,
  importance = TRUE,
  ntree = 500,
  mtry = 6,
  proximity = FALSE
  #,classwt = weights_per_class
)


# 3. Make predictions and evaluate model
predictions <- predict(rf_model, newdata = test_set)


evaluation <- caret::confusionMatrix(predictions,
                              test_set$changed
                              )

cat("Confusion Matrix and Statistics:\n")
print(evaluation)

# Plot Mean Decrease In Accuracy Importance

imp_data <- as.data.frame(randomForest::importance(rf_model))

imp_data$Feature <- rownames(imp_data)

p<-ggplot(imp_data, aes(x = reorder(Feature, MeanDecreaseAccuracy), y = MeanDecreaseAccuracy)) +
  geom_col(fill = "steelblue", width = 0.7) + 
  coord_flip() +  # This is the magic that makes it sideways
  theme_minimal() +
  labs(title = "Random Forest Degron Feature Importance",
       x = "Features",
       y = "Mean Decrease in Accuracy")
p

ggsave("Degron_feature_importance.pdf", plot = p, width = 8, height = 6)