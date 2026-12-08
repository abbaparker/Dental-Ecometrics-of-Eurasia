# Apply ensemble of models to reconstruct paleoenvironments for fossil faunas

# This script takes fossil sites' community trait averages and applies the models saved 
# from script 1 to estimate MAT and MAP at those sites

library(tidyverse)
library(mgcv)
library(earth)
library(kernlab)
library(ranger)
library(gbm)
theme_set(theme_bw())

# inputs
target <- "BIO12_Mean"


setwd("C:/Users/abigpark/OneDrive - University of Helsinki/Dental Ecometrics")

sites <- read.csv(
  "./fossil data/NOWsites_Genus_EcoStats_Nov26.csv",
  row.names = 1,
  check.names = FALSE
)

# Calculate MAT and MAP estimates from published equations
# see: https://doi.org/10.1098/rspb.2012.0211 and https://doi.org/10.1111/jbi.13586 
sites <- sites |> mutate(MAT_Liu = 24.7 +13.8*HYP -25.1*LOP,
                         MAP_Liu = 2727.7 - 411.9*HYP - 859.7*LOP,
                         MAT_Oksanen = 27 - 28.5*ALX,
                         MAP_Oksanen = 2491 - 289*HYP - 841*LOP)

dir.create("reconstructions_precip",
  showWarnings = FALSE)

# Locate models
model_files <- list.files(
  "models_precip",
  pattern = "\\.rds$",
  recursive = TRUE,
  full.names = TRUE
)

#model_files <- model_files[!grepl("_SVM\\.rds$", model_files)]

# Set up prediction by model form
predict_saved_model <- function(
    model,
    model_type,
    newdata
){
  
  if(model_type == "GLM"){
    return(as.vector(
      predict(model, newdata = newdata)
    ))
  }
  
  if(model_type == "GAM"){
    return(as.vector(
      predict(model, newdata = newdata)
    ))
  }
  
  if(model_type == "SVM"){
    return(as.vector(
      predict(model, newdata = newdata)
    ))
  }
  
  if(model_type == "MARS"){
    return(as.vector(
      predict(model, newdata = newdata)
    ))
  }
  
  if(model_type == "RF"){
    return(as.vector(
      predict(
        model,
        data = newdata
      )$predictions
    ))
  }
  
  if(model_type == "GBM"){
    return(as.vector(
      predict(
        model,
        newdata = newdata,
        n.trees = model$n.trees
      )
    ))
  }
  
}

# Apply all saved models ####
prediction_list <- list()

for(i in seq_along(model_files)){
  model_file <- model_files[i]
  cat(
    "Predicting with",
    basename(model_file),
    "\n"
  )
  
  # Save model metadata
  dataset_name <- basename(
    dirname(model_file)
  )
  
  community_sample <- ifelse(
    grepl("Genus", dataset_name),
    "Genus","Species")
  range_set <- ifelse(
    grepl("_PN$", dataset_name),
    "PN","C")
  
  div_filter <- ifelse(
    grepl("div2", dataset_name),
    2,4)
  
  model_name <- tools::file_path_sans_ext(basename(model_file))
  
  model_type <- sub(
    ".*_",
    "",
    model_name)
  
  fold_scheme <- as.numeric(
    sub(
      ".*_Scheme([0-9]+)_Fold.*",
      "\\1",
      model_name))
  
  test_fold <- as.numeric(
    sub(
      ".*_Fold([0-9]+)_.*",
      "\\1",
      model_name ))
  
  # load model from file
  fit <- readRDS(model_file)
  
  # Make predictions
  preds <- predict_saved_model(
    model = fit,
    model_type = model_type,
    newdata = sites
  )
  
 # save predictions
  prediction_list[[i]] <- data.frame(
    HID = sites$HID,
    Community_Sample = community_sample,
    Range_Set = range_set,
    Div_Filter = div_filter,
    Dataset = dataset_name,
    Fold_Scheme = fold_scheme,
    Test_Fold = test_fold,
    Model = model_type,
    Prediction = preds
  )
  
}

# combine all predictions
fossil_predictions <- bind_rows(prediction_list)

write.csv(
  fossil_predictions,
  file.path("reconstructions_precip",
    paste0( target,"_AllModelPredictions.csv")), # change this name manually
  row.names = FALSE)

# Build ensemble predictions
ensemble_predictions <- fossil_predictions %>%
  group_by(
    HID,
    Community_Sample,
    Range_Set,
    Div_Filter,
    Dataset,
    Fold_Scheme,
    Test_Fold
  ) %>%
  
  summarise(
    Prediction = mean(Prediction),
    .groups = "drop") %>%
  
  mutate(Model = "Ensemble")

all_fossil_predictions <- bind_rows(
  fossil_predictions,
  ensemble_predictions
)

# Summarize prediction distributions
fossil_summary <- all_fossil_predictions %>%
  
  group_by(HID, 
    Community_Sample,
    Range_Set,
    Div_Filter,
    Dataset,
    Model) %>%
  
  summarise(  #find these summary values
    Mean = mean(Prediction, na.rm=T),
    Median = median(Prediction, na.rm=T),
    SD = sd(Prediction, na.rm=T),
    Lower95 = quantile(Prediction,0.025, na.rm=T),
    Upper95 = quantile( Prediction,0.975, na.rm=T),
    N = n(),
    .groups = "drop")

write.csv(
  fossil_summary,
  file.path(
    "reconstructions_precip",
    paste0(target,"_SummaryPredictions_3var.csv")),  #also change this
  row.names = FALSE)

# Summary of all reconstructions per site
site_summary <- all_fossil_predictions %>%
  group_by(HID) %>%
  summarise(  #find these summary values
    Mean = mean(Prediction, na.rm=T),
    Median = median(Prediction, na.rm=T),
    SD = sd(Prediction, na.rm=T),
    Lower95 = quantile(Prediction,0.025, na.rm=T),
    Upper95 = quantile( Prediction,0.975, na.rm=T),
    N = n(),
    .groups = "drop")

############################################################
# Best ensemble only
# Replace these values with the best-performing dataset
# identified in Script 2
############################################################
best_ensemble <- read.csv("./results_precip/BIO12_Best_Ensemble_Nov26.csv")

best_sites <- fossil_summary %>%
  filter(Community_Sample == best_ensemble$Community_Sample[1],
    Range_Set == best_ensemble$Range_Set[1],
    Div_Filter == best_ensemble$Div_Filter[1],
    Model == "Ensemble")
colnames(best_sites) <- c("HID", "Community_Sample", "Range_Set", "Div_Filter",      
                          "Dataset", "Model", "Mean_1ens", "Median_1ens",          
                          "SD_1ens","Lower95_1ens","Upper95_1ens", "N_1ens") 

write.csv(best_sites,
  file.path("reconstructions_precip",paste0(target,
      "_BestEnsemblePredictions.csv")), row.names = FALSE)


# Reconstruction plot with uncertainty comparison-- Temperature ####

# Merge published linear model predictions with summary from all ensembles
sites_plot <- merge(sites, site_summary, by="HID")
# Also merge value from best ensemble
sites_pl <- merge(sites_plot, best_sites[,(c(1,7:12))], by="HID")

nihewan <- read.csv("./fossil data/NihewanSites_Ages.csv")

nihewan_fossils <- sites_pl %>% filter(HID %in% nihewan$NAME)

# Plot 
ggplot(nihewan_fossils,
  aes(y = reorder(HID, Mean_1ens)))+
  
  # Full reconstruction uncertainty range
  geom_errorbar(
    aes(xmin = Lower95, xmax = Upper95),
    linewidth = 1,
    alpha = 0.4) +
  
  # Mean reconstruction as black vertical tick
  geom_point(aes(x = Mean),
    shape = 124,
    size = 5,
    colour = "black") +
  
  # Best ensemble estimate
  geom_point(
    aes(x = Mean_1ens),
    size = 4.5, shape=16,
    color = "dodgerblue"
  ) +
  
  # Add Liu et al. estimate
  geom_point(
    aes(x = MAT_Liu),
    size = 4, shape=18, 
    color = "darkorchid"
  ) +
  
  # Add Oksanen et al. estimate
  geom_point(
    aes(x = MAT_Oksanen),
    size = 4, shape=18,
    color = "forestgreen"
  ) +
  coord_cartesian(xlim = c(-10,30))+
  labs(x = "Reconstructed Mean Annual Temperature (°C)",
    y = "Site",) +
  theme(axis.text.y = element_text(size = 11),
      axis.title = element_text(size = 13),
    plot.title = element_text(face = "bold")
  )


############################################################
# Reconstruction plot with uncertainty comparison-- Precipitation
############################################################

# Merge published linear model predictions with summary from all ensembles
sites_plot <- merge(sites, site_summary, by="HID")
# Also merge value from best ensemble
sites_pl <- merge(sites_plot, best_sites[,(c(1,7:12))], by="HID")

nihewan_fossils <- sites_pl %>% filter(HID %in% nihewan$NAME)

# Plot 
ggplot(nihewan_fossils,
       aes(y = reorder(HID, Mean_1ens)))+
  
  # Full reconstruction uncertainty range
  geom_errorbar(
    aes(xmin = Lower95, xmax = Upper95),
    linewidth = 1,
    alpha = 0.4) +
  
  # Mean reconstruction as black vertical tick
  geom_point(aes(x = Mean),
             shape = 124,
             size = 5,
             colour = "black") +
  
  # Best ensemble estimate
  geom_point(
    aes(x = Mean_1ens),
    size = 4.5, shape=16,
    color = "dodgerblue"
  ) +
  
  # Add Liu et al. estimate
  geom_point(
    aes(x = MAT_Liu),
    size = 4, shape=18, 
    color = "darkorchid"
  ) +
  
  # Add Oksanen et al. estimate
  geom_point(aes(x = MAT_Oksanen),
    size = 4, shape=18,
    color = "forestgreen") +
  coord_cartesian(xlim = c(-50,1000))+
  labs(x = "Reconstructed Mean Annual Precipitation (mm/yr)",
       y = "Site",) +
  theme(axis.text.y = element_text(size = 11),
        axis.title = element_text(size = 13),
        plot.title = element_text(face = "bold")
  )
