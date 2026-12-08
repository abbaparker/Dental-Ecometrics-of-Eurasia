# Model comparison

# Begin with the results saved from script 1
# Here, we build ensemble predictions, averaging the predictions of the 6
# model forms for each case. Then, we compare the anomalies of the ensemble 
# vs. the 6 individual models. # Finally, we make plots summarizing C vs. PN,
# Genus vs. Species, and diversity filters. 

library(rstatix)
library(grid)
library(gridExtra)
library(tidyverse)
library(sf)
library(raster)
library(scico)
library(plotmo)
theme_set(theme_bw())

setwd("C:/Users/abigpark/OneDrive - University of Helsinki/Dental Ecometrics")
setwd("C:/Users/abbap/OneDrive - University of Helsinki/Dental Ecometrics")

# load results
cv_results <- read.csv("./results_temp/BIO01_Mean_CV_predictions_2026-11-23_3var.csv")

# Ensemble

ensemble_results <- cv_results |>
  
  group_by(
    HID,
    Community_Sample,
    Range_Set,
    Div_Filter,
    Dataset,
    Fold_Scheme,
    Test_Fold
  ) |>
  
  summarise(
    Observed = first(Observed),
    Prediction = mean(Prediction),
    .groups = "drop"
  ) |>
  
  mutate(
    Model = "Ensemble",
    Anomaly = Prediction - Observed
  )

# Ensemble to results table
all_results <- bind_rows(cv_results,ensemble_results)

# Calculate performance statistics
# By input dataset
performance <- all_results |>  # This is table S1
  
  group_by(
    Community_Sample,
    Range_Set,
    Div_Filter,
    Dataset,
    Model
  ) |>
  
  summarise(
    MAE = mean(abs(Anomaly), na.rm=T),
    RMSE = sqrt(mean(Anomaly^2, na.rm=T)),
    Bias = mean(Anomaly, na.rm=T),
    SD = sd(Anomaly, na.rm=T),
    R2 = cor(Observed, Prediction, use="complete.obs")^2,
    
    .groups = "drop"
   )

#by individual fold
fold_performance <-  all_results |>
  
  group_by(
    Community_Sample,
    Range_Set,
    Div_Filter,
    Dataset,
    Fold_Scheme,
    Test_Fold,
    Model
  ) |>
  
  summarise(
    MAE = mean(abs(Anomaly)),
    RMSE = sqrt(mean(Anomaly^2)),
    Bias = mean(Anomaly),
    SD = sd(Anomaly),
    R2 = cor(Observed,Prediction)^2,
    N = n(),
    .groups = "drop"
  )

model_stats <- all_results %>%
  group_by(Model) %>%
  summarise(
    mean = mean(Anomaly, na.rm = TRUE),
    RMSE = sqrt(mean(Anomaly^2, na.rm=T)),
    sd = sd(Anomaly, na.rm = TRUE),
    .groups = "drop"
  )

date_stamp <- format(Sys.Date(), "%Y-%m-%d")
write.csv( performance,
  paste0("./results_temp/BIO01_Model_Performance_", date_stamp, "_3var.csv"),
  row.names = FALSE
)
# performance <- read.csv("./results_precip/BIO12_Model_Performance_2026-11-22.csv")

# Violin plot of anomalies
# defined order for plots
model_order <- c(
  "GLM",
  "GAM",
  "MARS",
  "SVM",
  "RF",
  "GBM",
  "Ensemble"
)

all_results$Model <- factor(all_results$Model,levels = model_order)
model_stats$Model <- factor(model_stats$Model,levels = model_order)

anom_viol_sub <- ggplot(all_results, aes(x = Model,y = Anomaly,fill = Model)) +
  geom_violin() +
  geom_boxplot(width = 0.15,outlier.shape = NA) +
  facet_wrap(~ Dataset,scales = "free_y") +
  theme(
    axis.text.x =
      element_text(angle = 45,hjust = 1 )
  )
anom_viol_sub

anom_viol<- ggplot(all_results, aes(x = Model,y = Anomaly,fill = Model)) +
  geom_violin(width=0.85) +
  geom_boxplot(width = 0.15,outlier.shape = NA) +
  labs(x = "Model Form", y = "Prediction Error", fill = "Model") +
  ylim(-30, 30)+ #-25, 25 for temp
  theme( legend.position = "none",
    axis.text.x = element_text(angle = 40,hjust = 1 ), color="black", size=11)+
  scale_fill_brewer(palette = "Set3",labels = c("GLM", "GAM", "MARS", "SVM", "RF", "GBM", "Ensemble")) +
 # geom_text(data = model_stats, aes(x = Model, y = 23, label = paste0(
#      "Bias: ", format(signif(mean, 2), scientific = TRUE),
 #     "\nRMSE: ", round(RMSE, 2))),
#    size=3, hjust=0)
  geom_label(data = model_stats, aes(x = Model,y = 25,
    label = paste0(
      "Bias: ", format(signif(mean, 2)),
      "\nRMSE: ", round(RMSE, 2) ) ),
  size = 3.2, linewidth = 0.1)

anom_viol

# Statistical comparison between input datasets-- 
  # check for significant difference in anomaly
  # distributions, using Kruskal test (on ranks)
model_tests <- all_results |>
  mutate(AbsAnom = abs(Anomaly)) |>
  group_by(Dataset) |>
  kruskal_test(AbsAnom ~ Model)

write.csv(model_tests,"./results_temp/BIO01_ModelStats_Nov26_3var.csv",row.names = FALSE)

# best model by dataset
best_models <- performance |>
  group_by(Dataset) |>
  slice_min(MAE,n = 1)

# Bar plots-- compare input subsets
# possible addition: error bars?

# C vs. PN
C_PN_summary <- performance |>
  group_by(Range_Set,Model) |>
  
  summarise(
    MAE = mean(MAE),
    RMSE = mean(RMSE),
    SD = mean(SD),
    .groups = "drop")

CPN <- ggplot(C_PN_summary, aes(Model, MAE, fill = Range_Set)) +
  geom_col(
    position = "dodge")+
  theme(axis.title.y= element_text(
       color="black"
  ))+ ylab(" ") +xlab(element_blank())+
  labs(fill = "Range set    ")+ scale_x_discrete(limits = model_order)

#ggsave(
 # "./figures/BIO01_C_vs_PN_MAE.png",
#  width = 8,
#  height = 5)

# G s. S

genus_species_summary <- performance |>
  group_by(Community_Sample,Model) |>
  summarise(
    MAE = mean(MAE),
    RMSE = mean(RMSE),
    .groups = "drop")

genus_species_summary <- performance |> 
  group_by(Community_Sample,Model
  ) |>
  
  summarise(
    MAE = mean(MAE),
    RMSE = mean(RMSE),
    .groups = "drop" )

GS <- ggplot(genus_species_summary,
  aes(Model,MAE,fill = Community_Sample)) +
  geom_col(position = "dodge")+
  ylab("Mean Absolute Error")+
  xlab(element_blank())+
  labs(fill = "Communities")+
  theme(axis.title.y= element_text(
    color="black", size=12
  ))+ scale_x_discrete(limits = model_order)

# Diversity filter
div_summary <- performance |>
  group_by(Div_Filter,Model) |>
  summarise(
    MAE = mean(MAE),
    RMSE = mean(RMSE),
    .groups = "drop")

DIV <- ggplot(div_summary,
  aes(
    Model,
    MAE,
    fill = factor(Div_Filter))) +
  geom_col(position = "dodge") +
  labs(fill = "Diversity filter")+
  theme(axis.title.y= element_text(color="black"
  ))+ ylab(" ")+ scale_x_discrete(limits = model_order)

# plot together
A <- arrangeGrob(CPN, top = grid::textGrob("A",
        x= 0.08, hjust=0, gp = gpar(fontsize=14, fontface="bold")))
B <- arrangeGrob(GS, top = grid::textGrob("B",
        x= 0.08, hjust=0, gp = gpar(fontsize=14, fontface="bold")))
C <- arrangeGrob(DIV, top = grid::textGrob("C",
        x= 0.08, hjust=0, gp = gpar(fontsize=14, fontface="bold")))           
                   
combined_bars <- grid.arrange(A,B,C,ncol = 1)

# which ensemble is best?
best_ensemble <- performance |>
  filter(Model == "Ensemble"  ) |>
  slice_min(
    MAE,
    n = 1 )

write.csv(
  best_ensemble,
  "./results_temp/BIO01_Best_Ensemble_Nov26.csv",
  row.names = FALSE)


# Plot demonstrating spatial blocking in cross-validation ####
# with example model response curves

# Data for plotting-- choose one input dataset from list
dataset_files <- c("subsetGenus_div2_elev2500_Eurasia_C.csv", "subsetGenus_div2_elev2500_Eurasia_PN.csv",
                   "subsetGenus_div4_elev2500_Eurasia_C.csv", "subsetGenus_div4_elev2500_Eurasia_PN.csv", 
                   "subsetSpecies_div2_elev2500_Eurasia_C.csv",  "subsetSpecies_div2_elev2500_Eurasia_PN.csv",
                   "subsetSpecies_div4_elev2500_Eurasia_C.csv",  "subsetSpecies_div4_elev2500_Eurasia_PN.csv")

# load all data subsets
all_subsets <- setNames(vector("list", length(dataset_files)), dataset_files)

for (f in dataset_files){
  all_subsets[[f]] <- read.csv(file.path("./model_inputs", f), row.names = 1, check.names = FALSE)
}

defaultCRS <- CRS("+proj=longlat +datum=WGS84 +ellps=WGS84 +units=m +no_defs")
sf_use_s2(TRUE)
# Here, using species, div2, PN
sub_spatial <- sf::st_as_sf(all_subsets[[6]], coords = c("X", "Y"), 
                               crs=defaultCRS)
# Plot map colored by CV blocks
cols <- c(
  "#1F1433",
  "#4066A0",
  "#4CA1A3",
  "#7BC86F",
  "#D7E343")

foldmap <- ggplot()+ geom_sf(data=sub_spatial, aes(color=factor(FoldID_1)))+
  coord_sf(xlim=c(-12, 170), ylim= c(-10,80), expand=F)+ ggtitle("A")+
  scale_color_manual(values=cols, name = "Fold")+
  theme(plot.margin = ggplot2::margin(2,2,2,2,"pt"))+
  theme(legend.position = "none")
foldmap
# Read GLM models for this subset ####
model_files <- list.files(
  "models_precip_NOV20/subsetSpecies_div2_elev2500_Eurasia_PN",
  pattern = "\\GLM.rds$",  #chose model form by abrevation
  recursive = TRUE,
  full.names = TRUE
)

fold1 <- readRDS(model_files[1])
fold2 <- readRDS(model_files[2])
fold3 <- readRDS(model_files[3])
fold4 <- readRDS(model_files[4])
fold5 <- readRDS(model_files[5])

# range of trait values for x axis
x_grid <- seq(
  min(sub_spatial$HYP, na.rm = TRUE),
  max(sub_spatial$HYP, na.rm = TRUE),
  length.out = 50
)

# Predict all 5 models on this range of trait
# holding other traits constant
make_pred_df <- function(mod, fold_name) {
  resp <- data.frame(
    HYP = x_grid,
    OL  = mean(sub_spatial$OL,  na.rm = TRUE),
    BUN = mean(sub_spatial$BUN, na.rm = TRUE)
  )
  resp$fit <- predict(mod, newdata = resp, type = "response")
  resp$Fold <- fold_name
  resp
}

plot_resp <- bind_rows(
  make_pred_df(fold1, "Fold 1"),
  make_pred_df(fold2, "Fold 2"),
  make_pred_df(fold3, "Fold 3"),
  make_pred_df(fold4, "Fold 4"),
  make_pred_df(fold5, "Fold 5")
)

# 5-response curve plot
resp_glm <- ggplot(plot_resp,
       aes(HYP, fit, colour = Fold)) +
  geom_line(linewidth = 1.1) +
  scale_color_manual(values = cols) +
  theme_bw() + ggtitle("B")+ theme(aspect.ratio = 1)+
  labs(x = "HYP", y = "Predicted MAP (mm/yr)") +
  theme(legend.position = "none")

# Same for GAM ####
model_files <- list.files(
  "models_precip_NOV20/subsetSpecies_div2_elev2500_Eurasia_PN",
  pattern = "\\GAM.rds$",  #chose model form by abrevation
  recursive = TRUE,
  full.names = TRUE
)

fold1 <- readRDS(model_files[1])
fold2 <- readRDS(model_files[2])
fold3 <- readRDS(model_files[3])
fold4 <- readRDS(model_files[4])
fold5 <- readRDS(model_files[5])

# range of trait values for x axis
x_grid <- seq(
  min(sub_spatial$HYP, na.rm = TRUE),
  max(sub_spatial$HYP, na.rm = TRUE),
  length.out = 50
)

# Predict all 5 models on this range of trait
# holding other traits constant
make_pred_df <- function(mod, fold_name) {
  resp <- data.frame(
    HYP = x_grid,
    OL  = mean(sub_spatial$OL,  na.rm = TRUE),
    BUN = mean(sub_spatial$BUN, na.rm = TRUE)
  )
  resp$fit <- predict(mod, newdata = resp, type = "response")
  resp$Fold <- fold_name
  resp
}

plot_resp <- bind_rows(
  make_pred_df(fold1, "Fold 1"),
  make_pred_df(fold2, "Fold 2"),
  make_pred_df(fold3, "Fold 3"),
  make_pred_df(fold4, "Fold 4"),
  make_pred_df(fold5, "Fold 5")
)

# 5-response curve plot
resp_gam <- ggplot(plot_resp,
                   aes(HYP, fit, colour = Fold)) +
  geom_line(linewidth = 1.1) +
  scale_color_manual(values = cols) +
  theme_bw() + ggtitle("C")+ theme(aspect.ratio = 1)+
  labs(x = "HYP", y = "")+
  theme(legend.position = "none")

# Same for MARS ####
model_files <- list.files(
  "models_precip_NOV20/subsetSpecies_div2_elev2500_Eurasia_PN",
  pattern = "\\MARS.rds$",  #chose model form by abrevation
  recursive = TRUE,
  full.names = TRUE
)

fold1 <- readRDS(model_files[1])
fold2 <- readRDS(model_files[2])
fold3 <- readRDS(model_files[3])
fold4 <- readRDS(model_files[4])
fold5 <- readRDS(model_files[5])

# range of trait values for x axis
x_grid <- seq(
  min(sub_spatial$HYP, na.rm = TRUE),
  max(sub_spatial$HYP, na.rm = TRUE),
  length.out = 50
)

# Predict all 5 models on this range of trait
# holding other traits constant
make_pred_df <- function(mod, fold_name) {
  resp <- data.frame(
    HYP = x_grid,
    OL  = mean(sub_spatial$OL,  na.rm = TRUE),
    BUN = mean(sub_spatial$BUN, na.rm = TRUE)
  )
  resp$fit <- predict(mod, newdata = resp, type = "response")
  resp$Fold <- fold_name
  resp
}

plot_resp <- bind_rows(
  make_pred_df(fold1, "Fold 1"),
  make_pred_df(fold2, "Fold 2"),
  make_pred_df(fold3, "Fold 3"),
  make_pred_df(fold4, "Fold 4"),
  make_pred_df(fold5, "Fold 5")
)

# 5-response curve plot
resp_mars <- ggplot(plot_resp,
                   aes(HYP, fit, colour = Fold)) +
  geom_line(linewidth = 1.1) +
  scale_color_manual(values = cols) +
  theme_bw() + ggtitle("D")+ theme(aspect.ratio = 1)+
  labs(x = "HYP", y = "Predicted MAP (mm/yr)")+
  theme(legend.position = "none")

# Same for RF ####
model_files <- list.files(
  "models_precip_NOV20/subsetSpecies_div2_elev2500_Eurasia_PN",
  pattern = "\\GBM.rds$",  #chose model form by abrevation
  recursive = TRUE,
  full.names = TRUE
)

fold1 <- readRDS(model_files[1])
fold2 <- readRDS(model_files[2])
fold3 <- readRDS(model_files[3])
fold4 <- readRDS(model_files[4])
fold5 <- readRDS(model_files[5])

# range of trait values for x axis
x_grid <- seq(
  min(sub_spatial$HYP, na.rm = TRUE),
  max(sub_spatial$HYP, na.rm = TRUE),
  length.out = 50
)

# Predict all 5 models on this range of trait
# holding other traits constant
make_pred_df <- function(mod, fold_name) {
  resp <- data.frame(
    HYP = x_grid,
    OL  = mean(sub_spatial$OL,  na.rm = TRUE),
    BUN = mean(sub_spatial$BUN, na.rm = TRUE),
    ALX = mean(sub_spatial$ALX, na.rm = TRUE),
    OT = mean(sub_spatial$OT, na.rm = TRUE),
    SF = mean(sub_spatial$SF, na.rm = TRUE)
  )
  resp$fit <- predict(mod, newdata = resp, type = "response")
  resp$Fold <- fold_name
  resp
}

plot_resp <- bind_rows(
  make_pred_df(fold1, "Fold 1"),
  make_pred_df(fold2, "Fold 2"),
  make_pred_df(fold3, "Fold 3"),
  make_pred_df(fold4, "Fold 4"),
  make_pred_df(fold5, "Fold 5")
)

# 5-response curve plot
resp_gbm <- ggplot(plot_resp,
                   aes(HYP, fit, colour = Fold)) +
  geom_line(linewidth = 1.1) +
  scale_color_manual(values = cols) +
  theme_bw() + ggtitle("E")+ theme(aspect.ratio = 1)+
  labs(x = "HYP", y = "")+
  theme(legend.position = "none")

# Plot these 4 examples together
grid.arrange(resp_glm, resp_gam, resp_mars, resp_gbm)

