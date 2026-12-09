## This script creates figures for Parker et al. MS
# Those figures plotting trait distributions, including supplemental

## required libraries
library(tidyverse)
library(blockCV)
library(automap)
library(randomForest)
library(gbm)
library(mgcv)
library(scam)
library(earth)
library(plotmo)
library(sf)
library(gridExtra)
library(terra)
library(tmap)
library(plotmo)
library(matrixStats)
library(ncdf4)
library(e1071)
library(ggcorrplot)
library(RColorBrewer)
library(rnaturalearth)
library(rnaturalearthdata)
library(raster)
library(grid)
library(gridExtra)
library(patchwork)
library(scico)
library(scales)
theme_set(theme_bw())
theme(plot.title = element_text(hjust = 0.5))

# Fig 2: Map of C and PN body size distributions
# A) current, B), present natural, C) Current with 5 or more genera

setwd("C:/Users/abbap/OneDrive - University of Helsinki/Dental Ecometrics")
setwd("C:/Users/abigpark/OneDrive - University of Helsinki/Dental Ecometrics")

#Read data
spatialscope <- "Eurasia" 
commsample <- "Genus"  
rangeset <-  "PN"  

ecomGPN <- read.csv(paste0("./model_inputs/subset", commsample, "_div2_elev2500_", 
                           spatialscope, "_", rangeset, ".csv"), header=T)
ecomGPN4 <- read.csv(paste0("./model_inputs/subset", commsample, "_div4_elev2500_", 
                           spatialscope, "_", rangeset, ".csv"), header=T)
rangeset <-  "C"

ecomGC <- read.csv(paste0("./model_inputs/subset", commsample, "_div2_elev2500_", 
                          spatialscope, "_", rangeset, ".csv"), header=T)
ecomGC4 <- read.csv(paste0("./model_inputs/subset", commsample, "_div4_elev2500_", 
                          spatialscope, "_", rangeset, ".csv"), header=T)

commsample <- "Species"

ecomSC <- read.csv(paste0("./model_inputs/subset", commsample, "_div2_elev2500_", 
                          spatialscope, "_", rangeset, ".csv"), header=T)
ecomSC4 <- read.csv(paste0("./model_inputs/subset", commsample, "_div4_elev2500_", 
                          spatialscope, "_", rangeset, ".csv"), header=T)

rangeset <-  "PN" 

ecomSPN <- read.csv(paste0("./model_inputs/subset", commsample, "_div2_elev2500_", 
                           spatialscope, "_", rangeset, ".csv"), header=T)
ecomSPN4 <- read.csv(paste0("./model_inputs/subset", commsample, "_div4_elev2500_", 
                           spatialscope, "_", rangeset, ".csv"), header=T)

# For mapping
defaultCRS <- CRS("+proj=longlat +datum=WGS84 +ellps=WGS84 +units=m +no_defs")
sf_use_s2(TRUE)

# For spatial plotting 
S_PN_2_spatial <- sf::st_as_sf(ecomSPN, coords = c("X", "Y"), 
                             crs=defaultCRS)
S_C_2_spatial <- sf::st_as_sf(ecomSC, coords = c("X", "Y"), 
                            crs=defaultCRS)
S_PN_4_spatial <- sf::st_as_sf(ecomSPN4, coords = c("X", "Y"), 
                             crs=defaultCRS)
S_C_4_spatial <- sf::st_as_sf(ecomSC4, coords = c("X", "Y"), 
                            crs=defaultCRS)
G_PN_2_spatial <- sf::st_as_sf(ecomGPN, coords = c("X", "Y"), 
                             crs=defaultCRS)
G_PN_4_spatial <- sf::st_as_sf(ecomGPN4, coords = c("X", "Y"), 
                               crs=defaultCRS)
G_C_2_spatial <- sf::st_as_sf(ecomGC, coords = c("X", "Y"), 
                            crs=defaultCRS)
G_C_4_spatial <- sf::st_as_sf(ecomGC4, coords = c("X", "Y"), 
                            crs=defaultCRS)
#basemap
eurasia <- ne_countries(scale="medium", continent = c('europe', 'asia', "africa", "oceania"), returnclass = "sf")

# Check out variable correlations ####
# For climate, just largest dataset, PN and div2 filter
corclimEur <- cor(ecomGPN[, c("BIO01_Mean", "BIO04_Mean", "BIO06_Mean", 
                              "BIO12_Mean", "BIO15_Mean", "NPP", "Tree_Mean")])

#Plot correlation
col2 <- colorRampPalette(brewer.pal(9,"RdBu"))
corrplot(corclimEur, method = "square",  #correlation plot for climate variables
         col=col2(20),tl.col="black",
         addCoef.col = "black", diag=F)

dir.create("figures_traits",recursive = TRUE,showWarnings = FALSE)

# Correlation between predictors (compared for input subsets)
corvarEur_GPN <- cor(ecomGPN[, c("HYP", "LOP", "BUN", "OL", "SF", "ALX", "OO", "OT")])
corvarEur_SPN <- cor(ecomSPN[, c("HYP", "LOP", "BUN", "OL", "SF", "ALX", "OO", "OT")])
corvarEur_GC <- cor(ecomGC[, c("HYP", "LOP", "BUN", "OL", "SF", "ALX", "OO", "OT")])
corvarEur_SC <- cor(ecomSC[, c("HYP", "LOP", "BUN", "OL", "SF", "ALX", "OO", "OT")])

# 4-part correlation plot for comparison
op <- par(mfrow = c(2, 2),
  mar = c(1, 1, 1, 1))
corrplot(corvarEur_GPN, method = "square",  #correlation plot for dental variables
         col=col2(20),tl.col="black", cl.pos = "n",
         addCoef.col = "black", diag=F, title= "Genus-Level, Present Natural",
         mar = c(0, 0, 3, 0))
corrplot(corvarEur_SPN, method = "square",  #correlation plot for dental variables
         col=col2(20),tl.col="black",cl.pos = "n",
         addCoef.col = "black", diag=F, title= "Species-Level, Present Natural",
          mar = c(0, 0, 3, 0))
corrplot(corvarEur_GC, method = "square",  #correlation plot for dental variables
         col=col2(20),tl.col="black", cl.pos = "n",
         addCoef.col = "black", diag=F, title= "Genus-Level, Current",
         mar = c(0, 0, 3, 0))
corrplot(corvarEur_SC, method = "square",  #correlation plot for dental variables
         col=col2(20),tl.col="black", cl.pos = "n",
         addCoef.col = "black", diag=F, title= "Genus-Level, Current",
         mar = c(0, 0, 3, 0))

# Compare correlation with mean temp and precip
vars <- c("BIO01_Mean", "BIO12_Mean")
corEur_GPN <- cor(ecomGPN[, c("HYP", "LOP", "BUN", "OL", "SF", "ALX", "OO", "OT", vars)])
corEur_SPN <- cor(ecomSPN[, c("HYP", "LOP", "BUN", "OL", "SF", "ALX", "OO", "OT", vars)])
corEur_GC <- cor(ecomGC[, c("HYP", "LOP", "BUN", "OL", "SF", "ALX", "OO", "OT", vars)])
corEur_SC <- cor(ecomSC[, c("HYP", "LOP", "BUN", "OL", "SF", "ALX", "OO", "OT", vars)])
subEur_GPN <- corEur_GPN[,vars]
subEur_SPN <- corEur_SPN[,vars]
subEur_GC <- corEur_GC[,vars]
subEur_SC <- corEur_SC[,vars]
subEurGPN <- subEur_GPN[!rownames(subEur_GPN) %in% vars, ]
subEurSPN <- subEur_SPN[!rownames(subEur_SPN) %in% vars, ]
subEurGC <- subEur_GC[!rownames(subEur_GC) %in% vars, ]
subEurSC <- subEur_SC[!rownames(subEur_SC) %in% vars, ]


op <- par(mfrow = c(1, 4),
          mar = c(1, 1, 1, 1))
subEurGPN |>
  `colnames<-`(c("BIO01", "BIO12")) |>
  corrplot(is.corr = FALSE,  # important if matrix is not square
         method = "square",
         col = col2(20),
         tl.col = "black",
         addCoef.col = "black",
         cl.pos = "n", title= "Genus-Level,\n Present Natural",
         mar = c(0, 0, 3, 0))
subEurSPN |>
  `colnames<-`(c("BIO01", "BIO12")) |>
  corrplot(is.corr = FALSE,  # important if matrix is not square
         method = "square",
         col = col2(20),
         tl.col = "black",
         addCoef.col = "black",
         cl.pos = "n", title= "Species-Level,\n Present Natural",
         mar = c(0, 0, 3, 0))
subEurGC |>
  `colnames<-`(c("BIO01", "BIO12")) |>
  corrplot(is.corr = FALSE,  # important if matrix is not square
         method = "square",
         col = col2(20),
         tl.col = "black",
         addCoef.col = "black",
         cl.pos = "n", title= "Genus-Level,\n Current",
         mar = c(0, 0, 3, 0))
subEurSC |>
  `colnames<-`(c("BIO01", "BIO12")) |>
  corrplot(is.corr = FALSE,  # important if matrix is not square
         method = "square",
         col = col2(20),
         tl.col = "black",
         addCoef.col = "black",
         cl.pos = "n", title= "Species-Level,\n Current",
         mar = c(0, 0, 3, 0))


# Map average body mass by genus with present natural range maps ####
# Color scale for mean body mass in present natural communities
# Set which trait to map
ecomvar <- "BMASS" 

rng_PN <- range(G_PN_2_spatial[[ecomvar]])
#rng_C <- range(G_C_2_spatial[[ecomvar]])

trait_scale <- scale_color_gradient( #sqrt transform for visibility (log also possible)
  low = "#B0E2FF", high = "#6B2C91",limits = rng_PN, trans='sqrt',
  labels = function(x) scales::comma(x / 1000), name= "Mean Body\n Mass (kg)")

#Build map for sample communities
GPN <- ggplot()+ geom_sf(data=eurasia)+  
  geom_sf(data=G_PN_2_spatial, aes(color=get(ecomvar)), shape=18, size=3)+
  trait_scale+
  coord_sf(xlim=c(-12, 170), ylim= c(-10,80), expand=F)+ ggtitle("B")+
  theme(plot.margin = ggplot2::margin(2,2,2,2,"pt")) #add left to see legend 
GPN

# finding mean trait values by 5deg bin to color histogram by them
binsum_lat_PN <- ecomGPN %>%    
  mutate(bins = cut(x= ecomGPN$Y, 
                    breaks = hist(ecomGPN$Y, seq(-10,80, by=5), plot=F)$breaks,
                    labels = hist(ecomGPN$Y, seq(-10,80, by=5), plot=F)$mids)) %>%
  group_by(bins) %>%
  summarize(n = n(), mean = mean(get(ecomvar))) 

pal <- col_numeric(palette = c("#B0E2FF", "#6B2C91"), domain = rng_PN)

binsum_lat_PN$fillcol <- pal(binsum_lat_PN$mean) #assign colors to bin means

#histogram bar height by average diversity
lat_PN <- ggplot() + 
  stat_summary_bin(data= ecomGPN, mapping=aes(x=Y, y=GenCount),  
                   fun = "mean", geom="bar", breaks= seq(-10,180, by=5),
                   color= "black", fill=binsum_lat_PN$fillcol) +
  #scale_fill_gradient("#B0E2FF", high="#6B2C91")+
  ylab("PN >2") + xlab("Latitude")+
  xlim(-10, 80) + coord_flip() + ggtitle("F")
lat_PN

# Combine map with histogram
GPN_bin <- (GPN + lat_PN + plot_layout(widths = c(8,1), heights=c(1,1)))

# Map average body mass by genus with current range maps ####
#trait_scale_C <- scale_color_gradient(
#  low = "#B0E2FF", high = "#6B2C91",limits = rng_C, trans = "sqrt")

GC <- ggplot()+ geom_sf(data=eurasia)+  
  geom_sf(data=G_C_2_spatial, aes(color=get(ecomvar)), shape=18, size=3)+
  trait_scale+
  coord_sf(xlim=c(-12, 170), ylim= c(-10,80), expand=F)+ 
  theme(plot.margin = ggplot2::margin(2,2,2,2,"pt")) +  ggtitle("A")
GC # view map

# Add side histogram: 5-deg lat bin bars show species richness
# and color shows mean trait value in 5-deg bin
binsum_lat_C <- ecomGC %>%    #finding mean trait values by 5-deg bin
  mutate(bins = cut(x= ecomGC$Y, 
                    breaks = hist(ecomGC$Y, seq(-10,80, by=5), plot=F)$breaks,
                    labels = hist(ecomGC$Y, seq(-10,80, by=5), plot=F)$mids)) %>%
  group_by(bins) %>%
  summarize(n = n(), mean = mean(get(ecomvar)))  

pal <- col_numeric(palette = c("#B0E2FF", "#6B2C91"), domain = rng_PN)

binsum_lat_C$fillcol <- pal(binsum_lat_C$mean) #assign colors to bin means

# Histogram with mean species richness by bin
lat_C <- ggplot() + 
  stat_summary_bin(data= ecomGC, mapping=aes(x=Y, y=GenCount),  
                   fun = "mean", geom="bar", breaks= seq(-10,180, by=5),
                   color= "black", fill=binsum_lat_C$fillcol)+
  ylab("C >2") + xlab("")+
  xlim(-10, 80) + coord_flip()+ ggtitle("")
lat_C

# Combine map with histogram
GC_bin <- (GC + lat_C + plot_layout(widths = c(8,1), heights=c(1,1)))

# Two maps together for comparison 
(GC_bin / GPN_bin) +
  plot_layout(guides = "collect") &
  theme(legend.position = "left")


# Map average body mass by genus with current range maps, where 4 or more genera co-occur ####
GC4 <- ggplot()+ geom_sf(data=eurasia)+  #plot genus count of RS output
  geom_sf(data=G_C_4_spatial, aes(color=get(ecomvar)), shape=18, size=3)+
  trait_scale+
  coord_sf(xlim=c(-12, 170), ylim= c(-10,80), expand=F)+ 
  theme(plot.margin = ggplot2::margin(2,2,2,2,"pt")) + ggtitle("C")
GC4 # view map

# Add side histogram: 5-deg lat bin bars show species richness
# and color shows mean trait value in 5-deg bin
binsum_lat_C4 <- ecomGC4 %>%    #finding mean trait values by 5-deg bin
  mutate(bins = cut(x= ecomGC4$Y, 
                    breaks = hist(ecomGC4$Y, seq(-10,80, by=5), plot=F)$breaks,
                    labels = hist(ecomGC4$Y, seq(-10,80, by=5), plot=F)$mids)) %>%
  group_by(bins) %>%
  summarize(n = n(), mean = mean(get(ecomvar)))  

pal <- col_numeric(palette = c("#B0E2FF", "#6B2C91"), domain = rng_PN)

binsum_lat_C4$fillcol <- pal(binsum_lat_C4$mean) #assign colors to bin means

# Histogram with mean species richness by bin
lat_C4 <- ggplot() + 
  stat_summary_bin(data= ecomGC4, mapping=aes(x=Y, y=GenCount),  
                   fun = "mean", geom="bar", breaks= seq(-10,180, by=5),
                   color= "black", fill=binsum_lat_C4$fillcol)+
  ylab("C >4") + xlab("")+
  xlim(-10, 80) + coord_flip()+ ggtitle("")

# Combine map with histogram
GC4_bin <- (GC4 + lat_C4 + plot_layout(widths = c(8,1), heights=c(1,1)))

# Facet A-C maps
three_maps <- (GC / GPN / GC4) +
  plot_layout(guides = "collect") &
  theme(legend.position = "left")

# Map average body mass by genus with Present Natural range maps, where 4 or more genera co-occur ####
GPN4 <- ggplot()+ geom_sf(data=eurasia)+  #plot genus count of RS output
  geom_sf(data=G_PN_4_spatial, aes(color=get(ecomvar)), shape=18, size=3)+
  trait_scale+
  coord_sf(xlim=c(-12, 170), ylim= c(-10,80), expand=F)+ 
  theme(legend.title = element_blank(),
        legend.position = "none")
GPN4 # view map

# Add side histogram: 5-deg lat bin bars show species richness
# and color shows mean trait value in 5-deg bin
binsum_lat_PN4 <- ecomGPN4 %>%    #finding mean trait values by 5-deg bin
  mutate(bins = cut(x= ecomGPN4$Y, 
                    breaks = hist(ecomGPN4$Y, seq(-10,80, by=5), plot=F)$breaks,
                    labels = hist(ecomGPN4$Y, seq(-10,80, by=5), plot=F)$mids)) %>%
  group_by(bins) %>%
  summarize(n = n(), mean = mean(get(ecomvar)))  

binsum_lat_PN4$fillcol <- pal(binsum_lat_PN4$mean) #assign colors to bin means

# Histogram with mean species richness by bin
lat_PN4 <- ggplot() + 
  stat_summary_bin(data= ecomGPN4, mapping=aes(x=Y, y=GenCount),  
                   fun = "mean", geom="bar", breaks= seq(-10,180, by=5),
                   color= "black", fill=binsum_lat_PN4$fillcol)+
  ylab("PN >4") + xlab("")+ ggtitle("")+
  xlim(-10, 80) + coord_flip() 
lat_PN4

# Combine map with histogram
GPN4_bin <- (GPN4 + lat_PN4 + plot_layout(widths = c(8,1), heights=c(1,1)))

# Compare 4 latitude bin histograms into one panel
facetF <- grid.arrange(lat_PN, lat_PN4, lat_C, lat_C4, nrow=1)
facetF 


# Scatter plots: #D) C vs PN orange scatter, E) zoomed density plot ####
# Bring together data from C and PN, genus and species community samples
cuttrait <- c("HID", "X", "Y", "BMASS", "HYP", "BUN", "LOP", "ALX", "OL", 
              "SF", "OT", "OO")
# Select trait columns and rename to specify input subset
GC_trait <- ecomGC |> dplyr::select(cuttrait)
names(GC_trait)[-1] <- paste0(names(GC_trait)[-1], "_GC")
SC_trait <- ecomSC |> dplyr::select(cuttrait)
names(SC_trait)[-1] <- paste0(names(SC_trait)[-1], "_SC")
GPN_trait <- ecomGPN |> dplyr::select(cuttrait)
names(GPN_trait)[-1] <- paste0(names(GPN_trait)[-1], "_GPN")
SPN_trait <- ecomSPN |> dplyr::select(cuttrait)
names(SPN_trait)[-1] <- paste0(names(SPN_trait)[-1], "_SPN")

# Merge two genus subsets
trait_compG <- merge(GC_trait, GPN_trait, by="HID", all.y=T)
colnames(trait_compG) 
# Merge two species subsets
trait_compS <- merge(SC_trait, SPN_trait, by="HID", all.y=T)
# Merge all 4
trait_compAll <- merge(trait_compG, trait_compS, by="HID", all.x=T)
colnames(trait_compAll)

# Compare present and present natural for communities
traitscatterPPN <- ggplot(trait_compS)+ geom_point(aes(x=get(paste0(ecomvar,"_SC")), 
                              y=get(paste0(ecomvar,"_SPN")), color=Y_SC), size=3)+
  scale_color_scico(palette="lajolla", direction=-1, name="Latitude") + 
  labs(x="Current Mean Body Mass (kg)", y="Present Natural Mean Body Mass (kg)") + 
  scale_x_continuous(labels = function(x) scales::comma(x / 1000)) +
  scale_y_continuous(labels = function(x) scales::comma(x / 1000)) +
  theme(aspect.ratio = 1, axis.title.x = element_text(colour = "turquoise3"),
        axis.title.y = element_text(,colour = "green4"))+ geom_abline(slope=1, intercept=0) + ggtitle("D")
traitscatterPPN

# Density plot of communities' mean body mass
# add fossil site trait distributions
nowsi <- read.csv("./model_inputs/NOWsites_Genus_EcoStats_Dec24.csv", header=T)

histBM <- ggplot()+ geom_density(data=ecomGC, aes(x=BMASS), color="turquoise3", lwd=1.5)+
  geom_density(data=ecomGPN, aes(x=BMASS), color="green4", lwd=1.5)+
  geom_density(data=nowsi, aes(x=BMASS), color="black", lwd=1)+
  coord_cartesian(xlim= c(0,2200000), ylim=c(0,0.000006))+
  scale_x_continuous(labels = function(x) scales::comma(x / 1000)) +
  xlab(paste0("Mean Body Mass (kg)"))+ylab("Density")+ ggtitle("E")+
  theme(aspect.ratio = 1, axis.text.y=element_blank(),
        axis.ticks.y=element_blank())
histBM

# Patchwork
three_maps <- (GC / GPN / GC4) +
  plot_layout(guides = "collect") &
  theme(legend.position = "left")

three_plots <- (traitscatterPPN / histBM /
                  facetF) +
  plot_layout(heights = c(1,1,1))

# Combined plot for Figure 2
two_columns <- (three_maps | three_plots) +
  plot_layout(widths = c(2.2, 1), heights=c(1,1))
two_columns 



#Fig 3: Density plots for dental traits ####

#add fossil site distributions
nowsi <- read.csv("./model_inputs/NOWsites_Genus_EcoStats_Dec24.csv", header=T)

# Sub-plots of densities
histHYP <- ggplot()+ geom_density(data=ecomGC, aes(x=HYP), color="turquoise3", lwd=2)+
  geom_density(data=ecomGPN, aes(x=HYP), color="green4", lwd=2)+ ggtitle("A")+
  geom_density(data=nowsi, aes(x=HYP), color="black", lwd=1)+ylim(0,3)+
  xlab(paste0("Mean HYP"))+ylab("")

histALX <- ggplot()+ geom_density(data=ecomGC, aes(x=ALX), color="turquoise3", lwd=2)+
  geom_density(data=ecomGPN, aes(x=ALX), color="green4", lwd=2)+ ggtitle("B")+
  geom_density(data=nowsi, aes(x=ALX), color="black", lwd=1)+ylim(0,6)+
  xlab(paste0("Mean ALX"))+ylab("")

histBUN <- ggplot()+ geom_density(data=ecomGC, aes(x=BUN), color="turquoise3", lwd=2)+
  geom_density(data=ecomGPN, aes(x=BUN), color="green4", lwd=2)+ ggtitle("C")+
  geom_density(data=nowsi, aes(x=BUN), color="black", lwd=1)+ylim(0,10)+
  scale_y_continuous(labels = scales::label_number(accuracy = 2))+
  xlab(paste0("Mean BUN"))+ylab("Density")

histOL <- ggplot()+ geom_density(data=ecomGC, aes(x=OL), color="turquoise3", lwd=2)+
  geom_density(data=ecomGPN, aes(x=OL), color="green4", lwd=2)+ ggtitle("D")+
  geom_density(data=nowsi, aes(x=OL), color="black", lwd=1)+ylim(0,6)+
  xlab(paste0("Mean OL"))+ylab("")

histSF <- ggplot()+ geom_density(data=ecomGC, aes(x=SF), color="turquoise3", lwd=2)+
  geom_density(data=ecomGPN, aes(x=SF), color="green4", lwd=2)+ ggtitle("E")+
  geom_density(data=nowsi, aes(x=SF), color="black", lwd=1)+
  scale_y_continuous(labels = scales::label_number(accuracy = 2))+ylim(0,14)+
  xlab(paste0("Mean SF"))+ylab("")

histOT <- ggplot()+ geom_density(data=ecomGC, aes(x=OT), color="turquoise3", lwd=2)+
  geom_density(data=ecomGPN, aes(x=OT), color="green4", lwd=2)+ ggtitle("F")+
  geom_density(data=nowsi, aes(x=OT), color="black", lwd=1)+ylim(0,8)+
  xlab(paste0("Mean OT"))+ylab("")

grid.arrange(histHYP, histALX, histBUN, histOL, histSF, histOT, ncol=2)

# One density plot with legend (extracted for figure)
#one with a legend
ggplot() +
  geom_density(data = ecomGC, aes(x = OT, color = "Current", linetype = "Current"),linewidth = 2, key_glyph = draw_key_path) +
  geom_density(data = ecomGPN, aes(x = get(ecomvar), color = "Present Natural", linetype = "Present Natural"), linewidth = 2, key_glyph = draw_key_path) +
  geom_density(data = nowsi, aes(x = get(ecomvar), color = "Fossil", linetype = "Fossil"), linewidth = 1, key_glyph = draw_key_path)+
  theme(legend.key = element_rect(fill = NA, colour = NA))+
  scale_color_manual(
    breaks = c("Current", "Present Natural", "Fossil"),
    values = c(
      "Current" = "turquoise3",
      "Present Natural" = "green4",
      "Fossil" = "black")) +
  scale_linetype_manual(name = "", breaks = c("Current", "Present Natural", "Fossil"),
                        values = c("Current" = 1, "Present Natural" = 1, "Fossil" = 1), guide = "none")+
  guides(colour = guide_legend(
    override.aes = list(fill=NA,shape = NA, linetype = 1,
                        linewidth = c(2, 2, 1) ))) +
  ggtitle("OT")  + xlab("Mean OT") + ylab("")


# Supp Fig. 2: maps of C vs. PN for all dental traits,  ####
# plus C vs. PN and Species vs. Genus scatter plots

# Set which trait to map
ecomvar <- "OT"

rng_PN <- range(G_PN_2_spatial[[ecomvar]])
rng_C <- range(G_C_2_spatial[[ecomvar]]) #For ALX, current includes wider range of values than PN

trait_scale <- scale_color_gradient( #sqrt transform for visibility (log also possible)
  low = "#B0E2FF", high = "#6B2C91",limits = rng_PN,
  name = ecomvar)

#Build map for sample communities PN
GPN <- ggplot()+ geom_sf(data=eurasia)+  
  geom_sf(data=G_PN_2_spatial, aes(color=get(ecomvar)), shape=18, size=3)+
  trait_scale+ ggtitle("Present Natural")+
  coord_sf(xlim=c(-12, 170), ylim= c(-10,80), expand=F)+
  theme(plot.title = element_text(hjust = 0.5),
        plot.margin = ggplot2::margin(2,2,2,2,"pt")) #add left to see legend 


# finding mean trait values by 5deg bin to color histogram by them
binsum_lat_PN <- ecomGPN %>%    
  mutate(bins = cut(x= ecomGPN$Y, 
                    breaks = hist(ecomGPN$Y, seq(-10,80, by=5), plot=F)$breaks,
                    labels = hist(ecomGPN$Y, seq(-10,80, by=5), plot=F)$mids)) %>%
  group_by(bins) %>%
  summarize(n = n(), mean = mean(get(ecomvar))) 

pal <- col_numeric(palette = c("#B0E2FF", "#6B2C91"), domain = rng_PN)

binsum_lat_PN$fillcol <- pal(binsum_lat_PN$mean) #assign colors to bin means

#histogram bar height by average diversity
lat_PN <- ggplot() + 
  stat_summary_bin(data= ecomGPN, mapping=aes(x=Y, y=GenCount),  
                   fun = "mean", geom="bar", breaks= seq(-10,180, by=5),
                   color= "black", fill=binsum_lat_PN$fillcol) +
  #scale_fill_gradient("#B0E2FF", high="#6B2C91")+
   xlab("Latitude")+ ylab("")+
  xlim(-10, 80) + coord_flip()
#lat_PN

#Build map for sample communities C
GC <- ggplot()+ geom_sf(data=eurasia)+  
  geom_sf(data=G_C_2_spatial, aes(color=get(ecomvar)), shape=18, size=3)+
  trait_scale+ ggtitle("Current") +
  coord_sf(xlim=c(-12, 170), ylim= c(-10,80), expand=F)+
  theme(plot.title = element_text(hjust = 0.5),
        legend.position= "left",
        plot.margin = ggplot2::margin(2,2,2,2,"pt")) #add left to see legend 

# finding mean trait values by 5deg bin to color histogram by them
binsum_lat_C <- ecomGC %>%    
  mutate(bins = cut(x= ecomGC$Y, 
                    breaks = hist(ecomGC$Y, seq(-10,80, by=5), plot=F)$breaks,
                    labels = hist(ecomGC$Y, seq(-10,80, by=5), plot=F)$mids)) %>%
  group_by(bins) %>%
  summarize(n = n(), mean = mean(get(ecomvar))) 

pal <- col_numeric(palette = c("#B0E2FF", "#6B2C91"), domain = rng_PN)

binsum_lat_C$fillcol <- pal(binsum_lat_C$mean) #assign colors to bin means

#histogram bar height by average diversity
lat_C <- ggplot() + 
  stat_summary_bin(data= ecomGC, mapping=aes(x=Y, y=GenCount),  
                   fun = "mean", geom="bar", breaks= seq(-10,180, by=5),
                   color= "black", fill=binsum_lat_C$fillcol) +
  #scale_fill_gradient("#B0E2FF", high="#6B2C91")+
  xlab("Latitude")+ ylab("")+
  xlim(-10, 80) + coord_flip()
#lat_C

# Add latitude bar plots to maps
GC_bin  <- (GC+ plot_annotation(title = "Current")) + lat_C + plot_layout(widths = c(8,1))
GPN_bin <- (GPN + plot_annotation(title = "Present Natural"))+ lat_PN + plot_layout(widths = c(8,1))

# Scatter plot of modern samples Current vs. Present natural
lat_rng <- range(trait_compAll$Y_SPN, na.rm = TRUE)

traitscatterPPN <- ggplot(trait_compG)+ geom_point(aes(x=get(paste0(ecomvar,"_GC")), y=get(paste0(ecomvar,"_GPN")), color=Y_GC), size=3)+
  scale_color_scico(palette="lajolla", direction=-1, name="Latitude", limits=lat_rng)+
  labs(x="Current", y="Present Natural")+ 
  theme(aspect.ratio = 1, axis.title.x = element_text(colour = "turquoise3"),
        axis.title.y = element_text(,colour = "green4"))+ geom_abline(slope=1, intercept=0)
#traitscatterPPN

# Scatter plot of modern samples Genus vs. Species
traitscatterSG <- ggplot(trait_compAll) + geom_point(aes(x=get(paste0(ecomvar,"_GC")), y=get(paste0(ecomvar,"_SC")), color=Y_GC), size=3)+
  scale_color_scico(palette="lajolla", direction=-1, name="Latitude", limits= lat_rng) + 
  labs(x="Genus", y="Species")+ geom_abline(slope=1, intercept=0)+
  theme(aspect.ratio = 1, axis.title.x = element_text(colour = "turquoise3"),
        axis.title.y = element_text(,colour = "green4"))

scatter_plot <- (traitscatterPPN / traitscatterSG) +
  plot_layout(guides = "collect") &
  theme(legend.position = "right")

# Plot together, for each trait figured in supplement
maps_plot <- (GC_bin / GPN_bin) +
      plot_layout(guides = "collect") &
      theme(legend.position = "left")

# combine maps and scatters
(maps_plot | scatter_plot) + plot_layout(widths = c(2,1),
                                    heights = c(1, 1))
# save plot as width 940, height 600

