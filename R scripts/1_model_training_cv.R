# Ecometric modelling setup
# This script initializes modelling, relating community means for dental traits to
# a climate variable for observed modern training data.

# The training data are already divided into train/test sets, using hexagonal
# spatial blocking for cross-validation, in FoldID_ columns (10x)

# Implementing the following model forms: GLM, GAM, MARS, SVM, RF, GBM

# Script saves the models trained for every training set in the folder models_temp

# load libraries
library(future)
library(furrr)
library(mgcv)
library(earth)
library(e1071)
library(kernlab)
library(gbm)
library(ranger)
library(tidyverse)
set.seed(56)

rm(list = ls())
gc() #free up memory

#parallelize training
plan(
  multisession,
  workers = 6
)

setwd("C:/Users/abbap/OneDrive - University of Helsinki/Dental Ecometrics")

dataset_files <- c("subsetGenus_div2_elev2500_Eurasia_C.csv", "subsetGenus_div2_elev2500_Eurasia_PN.csv",
      "subsetGenus_div4_elev2500_Eurasia_C.csv", "subsetGenus_div4_elev2500_Eurasia_PN.csv", 
      "subsetSpecies_div2_elev2500_Eurasia_C.csv",  "subsetSpecies_div2_elev2500_Eurasia_PN.csv",
      "subsetSpecies_div4_elev2500_Eurasia_C.csv",  "subsetSpecies_div4_elev2500_Eurasia_PN.csv")

# load all data subsets
all_subsets <- setNames(vector("list", length(dataset_files)), dataset_files)

for (f in dataset_files){
  all_subsets[[f]] <- read.csv(file.path("./model_inputs", f), row.names = 1, check.names = FALSE)
}

#Which environmental variable will you model?
target <- "BIO01_Mean"

#which community variables are used for prediction, per model form?
all_predictors <- c("HYP", "ALX", "OL", "SF", "BUN", "OT")

predictor_sets <- list(  # allows different dental traits to predict for C vs. PN
  
  C = list(
    GLM  = c("BUN","ALX", "SF"),
    GAM  = c("BUN","ALX", "SF"),
    SVM  = c("BUN","ALX", "SF", "HYP"),
    MARS = c("BUN","ALX", "SF"),
    RF   = all_predictors,
    GBM  = all_predictors
  ),
  
  PN = list(
    
    GLM  = c("ALX","OT", "SF"),
    GAM  = c("ALX","OT", "SF"),
    SVM  = c("BUN","ALX", "SF", "HYP", "OT"),
    MARS = c("ALX","OT", "SF"),
    RF   = all_predictors,
    GBM  = all_predictors
  )
  
)

# Parameters for models

glm_degree <- 3 # 3 for cubic polynomial regression for GLM

# here, using default smooth for GAM
#gam_k <- 20 #alternatives for GAM
#gam_bs <- "tp"

mars_degree <- 3 #MARS model allows interaction between 2 predictors

rf_trees <- 1000 # for Random Forest model
rf_mtry <- 1 # one variable split per node in RF

gbm_trees <- 2000 # for Gradient Boosting Machines
gbm_depth <-  3
gbm_shrinkage <-  0.02

# Build formulas for models

make_standard_formula <- function(response, predictors){
  as.formula( paste(response,"~",paste(predictors, collapse = " + ") ))
}

make_glm_formula <- function(response, predictors, degree){
  glm_terms <- paste0( "poly(", predictors, ", ", degree, ")" )
  as.formula(paste(response,"~", paste(glm_terms, collapse = " + ") ))
}

make_gam_formula <- function(response, predictors){
  gam_terms <- paste0("s(",predictors,")")
  as.formula(paste(response,"~", paste(gam_terms, collapse = " + ") ))
}

# Function to train with cross-validation

CV_jobs <- expand.grid(
  dataset_file = dataset_files,
  fold_scheme = 1:10,
  test_fold = 1:5,
  stringsAsFactors = FALSE
)

cat("Created", nrow(CV_jobs),"cross-validation jobs\n")

# should be: 8 datasets × 10 fold schemes × 5 folds
# = 400 jobs

# Function to run single CV iteration for all model forms ####

run_CV <- function(
    subset,
    dataset_file,
    fold_scheme,
    test_fold
){
  
  cat(
    "Running:", dataset_file,
    "Scheme",fold_scheme,
    "Fold",test_fold,
    "\n"
  )
  
  #Parse subset metadata
    community_sample <- ifelse(
      grepl("Genus", dataset_file),
      "Genus", "Species"
    )
    
    range_set <- ifelse(
      grepl("_PN.csv$", dataset_file),
      "PN","C"
    )
    
    div_filter <- ifelse(
      grepl("div2", dataset_file),
      2, 4
    )
    
    dataset_name <- tools::file_path_sans_ext(
      basename(dataset_file)
    )
    
  # predictors can vary with PN vs. C
    range_predictors <- predictor_sets[[range_set]]
    
  # define train/test folds
    fold_col <- paste0("FoldID_",fold_scheme)
    fold_values <- subset[[fold_col]]
    
    train_df <- subset[
      !is.na(fold_values) &
      fold_values != test_fold,]
    
    test_df  <- subset[
      !is.na(fold_values) &
      fold_values == test_fold, ]
    
  # output directory
    model_dir <- file.path(
      "models_temp_NOV20",
      dataset_name
    )
    
    dir.create(
      model_dir,
      recursive = TRUE,
      showWarnings = FALSE
    )
    
  # list to store results
    prediction_list <- list()
    
  #train GLM
    glm_formula <- make_glm_formula(
      target, range_predictors$GLM, glm_degree
    )
    
    glm_fit <- glm(
      glm_formula, data = train_df, family = gaussian()
    )
    
    saveRDS(
      glm_fit,
      file.path(model_dir,
        paste0(target,
          "_Scheme", fold_scheme,
          "_Fold", test_fold,
          "_GLM.rds")
      )
    )
    
    #test GLM
    cat("Starting GLM\n")
    glm_pred <- predict(glm_fit, newdata = test_df)
    
    prediction_list[[length(prediction_list)+1]] <- data.frame(
      HID = test_df$HID,
      Community_Sample = community_sample,
      Range_Set = range_set,
      Div_Filter = div_filter,
      Dataset = dataset_name,
      Fold_Scheme = fold_scheme,
      Test_Fold = test_fold,
      Model = "GLM",
      Observed = test_df[[target]],
      Prediction = glm_pred,
      Anomaly = glm_pred - test_df[[target]]
    )
    
    rm(glm_fit)
    gc()
   
  # train GAM
    gam_formula <- make_gam_formula(
      target,range_predictors$GAM )
    
    gam_fit <- mgcv::gam(
      gam_formula,
      data = train_df,
      method = "REML")
    
    saveRDS(
      gam_fit,
      file.path(model_dir,
        paste0(target,
          "_Scheme", fold_scheme,
          "_Fold", test_fold,
          "_GAM.rds")
      )
    )
    
    #test GAM
    cat("Starting GAM\n")
    gam_pred <- predict(gam_fit,newdata = test_df)
    
    prediction_list[[length(prediction_list)+1]] <- data.frame(
      HID = test_df$HID,
      Community_Sample = community_sample,
      Range_Set = range_set,
      Div_Filter = div_filter,
      Dataset = dataset_name,
      Fold_Scheme = fold_scheme,
      Test_Fold = test_fold,
      Model = "GAM",
      Observed = test_df[[target]],
      Prediction = gam_pred,
      Anomaly = gam_pred - test_df[[target]]
    )
    
    rm(gam_fit)
    gc()
    
   # train SVM
    svm_formula <- make_standard_formula(
      target, range_predictors$SVM)
    
    svm_fit <- ksvm(
      svm_formula,data = train_df)
    
    saveRDS(
      svm_fit,
      file.path(model_dir,
        paste0(target,
          "_Scheme", fold_scheme,
          "_Fold", test_fold,
          "_SVM.rds")
      )
    )
    
    #test SVM
    svm_pred <- predict(svm_fit,newdata = test_df)
    
    prediction_list[[length(prediction_list)+1]] <- data.frame(
      HID = test_df$HID,
      Community_Sample = community_sample,
      Range_Set = range_set,
      Div_Filter = div_filter,
      Dataset = dataset_name,
      Fold_Scheme = fold_scheme,
      Test_Fold = test_fold,
      Model = "SVM",
      Observed = test_df[[target]],
      Prediction = svm_pred,
      Anomaly = svm_pred - test_df[[target]]
    )
    
    rm(svm_fit)
    gc()
    
  # train MARS
    mars_formula <- make_standard_formula(
      target, range_predictors$MARS)
      
      mars_fit <- earth::earth(
        mars_formula,
        data = train_df,
        degree = mars_degree )
      
      saveRDS(
        mars_fit,
        file.path(model_dir,
          paste0(target,
            "_Scheme", fold_scheme,
            "_Fold", test_fold,
            "_MARS.rds")
        )
      )
    #test MARS
      mars_pred <- predict(mars_fit, newdata = test_df)
      
      prediction_list[[length(prediction_list)+1]] <- data.frame(
        HID = test_df$HID,
        Community_Sample = community_sample,
        Range_Set = range_set,
        Div_Filter = div_filter,
        Dataset = dataset_name,
        Fold_Scheme = fold_scheme,
        Test_Fold = test_fold,
        Model = "MARS",
        Observed = test_df[[target]],
        Prediction = as.vector(mars_pred),
        Anomaly = as.vector(mars_pred) - test_df[[target]]
      )
      
      rm(mars_fit)
      gc()
      
    # train RF
      rf_formula <- make_standard_formula(
        target, range_predictors$RF)
      
      rf_fit <- ranger::ranger(
        formula = rf_formula,
        data = train_df,
        num.trees = rf_trees,
        mtry = rf_mtry,
        seed = 123
      )
      
      saveRDS(
        rf_fit,
        file.path(model_dir,
          paste0(target,
            "_Scheme", fold_scheme,
            "_Fold", test_fold,
            "_RF.rds")
        )
      )
      
    # test RF
      rf_pred <- predict(rf_fit,data = test_df)$predictions
      
      prediction_list[[length(prediction_list)+1]] <- data.frame(
        HID = test_df$HID,
        Community_Sample = community_sample,
        Range_Set = range_set,
        Div_Filter = div_filter,
        Dataset = dataset_name,
        Fold_Scheme = fold_scheme,
        Test_Fold = test_fold,
        Model = "RF",
        Observed = test_df[[target]],
        Prediction = rf_pred,
        Anomaly = rf_pred - test_df[[target]]
      )
      
      rm(rf_fit)
      gc()
      
  # train GBM
      gbm_formula <- make_standard_formula(
        target, range_predictors$GBM)
      
      gbm_fit <- gbm::gbm(
        formula = gbm_formula,
        data = train_df,
        distribution = "gaussian",
        n.trees = gbm_trees,
        interaction.depth = gbm_depth,
        shrinkage = gbm_shrinkage,
        verbose = FALSE
      )
      
      saveRDS(
        gbm_fit,
        file.path( model_dir,
          paste0(target,
            "_Scheme", fold_scheme,
            "_Fold", test_fold,
            "_GBM.rds"
          )
        )
      )
      
    # test GBM
      gbm_pred <- predict(gbm_fit, newdata = test_df, n.trees = gbm_trees)
      
      prediction_list[[length(prediction_list)+1]] <- data.frame(
        HID = test_df$HID,
        Community_Sample = community_sample,
        Range_Set = range_set,
        Div_Filter = div_filter,
        Dataset = dataset_name,
        Fold_Scheme = fold_scheme,
        Test_Fold = test_fold,
        Model = "GBM",
        Observed = test_df[[target]],
        Prediction = gbm_pred,
        Anomaly = gbm_pred - test_df[[target]]
      )
      
      rm(gbm_fit)
      gc()
      
    # Return results
      dplyr::bind_rows(prediction_list)
}

# Test in single fold####
#test_result <- run_CV(
#  subset = all_subsets[[1]],
#  dataset_file = "UUSsubsetGenus_div2_elev2500_Eurasia_C.csv",
#  fold_scheme = 1,
#  test_fold = 1
#)


# Run for all folds ####

CV_results <- future_map_dfr(
  
  seq_len(nrow(CV_jobs)),
  
  function(i){
    
    dataset_file <- CV_jobs$dataset_file[i]
    
    run_CV(
      subset = all_subsets[[dataset_file]],
      dataset_file = dataset_file,
      fold_scheme = CV_jobs$fold_scheme[i],
      test_fold = CV_jobs$test_fold[i]
    )
    
  },
  
  .progress = TRUE,
  .options = furrr_options(seed = 56) #reproducible
)


# Save results
date_stamp <- format(Sys.Date(), "%Y-%m-%d")

write.csv(CV_results,
  file.path("./results_temp/",
    paste0(target,"_CV_predictions_",date_stamp,"deg2_3var.csv")
  ), row.names = FALSE)
