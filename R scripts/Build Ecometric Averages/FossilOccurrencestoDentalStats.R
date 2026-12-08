library(stringr)

# here, start with NOW download
setwd("C:/Users/abigpark/OneDrive - University of Helsinki/H2ECOproject/ecoMetrics")
setwd("C:/Users/abbap/OneDrive - University of Helsinki/Dental Ecometrics")

nowdata <- read.csv("./data/NOWdata_Pleistocene_Feb24_siteedits_U3O4.csv", header=T, row.names = 1)
#Filter to large herbivore taxa with dental data
nowdata_pppa <- nowdata[nowdata$ORDER %in% c("Artiodactyla", "Perissodactyla",
                                             "Primates", "Proboscidea"),]
#List sites and taxa
sitenames <- unique(nowdata_pppa$NAME)  # list of sites
#for genera
gen <- unique(nowdata_pppa$GENUS)
gen <- gen[! (gen %in% c("indet.", "gen.", "X", "Indet."))]
#or for species
nowdata_pppa$Binomial <- paste0(nowdata_pppa$GENUS, "_", nowdata_pppa$SPECIES)
sp <- unique(nowdata_pppa$Binomial)

# remove indet. species names
indet <- grep("*indet.$", sp)
nsp <- grep("*sp.$", sp)
indets <- c(indet,nsp)
sp_noindet <- sp[-indets]

# How many genera per site?
gencounts <- nowdata_pppa %>% dplyr::count(NAME, GENUS)  #number of each genus at each site
siterichg <- gencounts %>% dplyr::count(NAME) #number of genera at each site
summary(siterichg$n)
# How many species per site?
spcounts <- nowdata_pppa %>% dplyr::count(NAME, Binomial)  #number of each genus at each site
siterichsp <- spcounts %>% dplyr::count(NAME) #number of genera at each site
summary(siterichsp$n) 

#Limit to large mammal sites (from SiteOccMatrix code)
nowdata_pppa_large <- nowdata_pppa %>% filter(NAME %in% LSites$loc_name)
sitenames <- LSites$loc_name

# build site/occurrence matrix from this list of occurrences
#if for genera
mat <- matrix(nrow=length(sitenames), ncol=length(gen))
colnames(mat)<- c(gen)
# if for species
#mat <- matrix(nrow=length(sitenames), ncol=length(sp_noindet))
#colnames(mat)<- c(sp_noindet)

# If for genus
for (p in 1:length(sitenames)){
  for (l in 1:length(gen)){
    s <- sitenames[p]
    g <- gen[l]
    n <- sum(with(nowdata_pppa,NAME==s & GENUS==g))
    #mat[p,l+1] <- 
    if (n==0){
      mat[p,l] <- 0
    }
    else if (n>=1){
      mat[p,l] <- 1
    }
  }
} 
colnames(mat) <- gen
mat <- cbind(sitenames, mat)
colnames(mat)[1] <- "NAME"
write.csv(mat, "./model_inputs/PleistoceneLargeSites_GenusOccs.csv")

# If for species
for (p in 1:length(sitenames)){
  for (l in 1:length(sp_noindet)){
    s <- sitenames[p]
    g <- sp_noindet[l]
    n <- sum(with(nowdata_pppa,NAME==s & Binomial==g))
    #mat[p,l+1] <- 
    if (n==0){
      mat[p,l] <- 0
    }
    else if (n>=1){
      mat[p,l] <- 1
    }
  }
} 
colnames(mat) <- sp_noindet
mat <- cbind(sitenames, mat)
colnames(mat)[1] <- "NAME"
write.csv(mat, "./model_inputs/PleistoceneSites_SpOccs.csv")

# Check if all occurring genera are scored for traits
#setwd("C:/Users/abbapOneDrive - University of Helsinki/H2ECOproject/ecoMetrics")
Goccs <-  read.csv("./model_inputs/PleistoceneLargeSites_GenusOccs.csv", header=T, row.names=1)
EcoTraits <- read.csv("./data/DentalTraits_Genus_010824.csv", header=T)
gen <- colnames(Goccs)[2:105]
gen[!(gen %in% EcoTraits$Genus)]

# use makeEcomData to build ecometric sheet of dental values based on this occurrence matrix
setwd("C:/Users/abigpark/OneDrive - University of Helsinki/H2ECOproject/ecoMetrics")
source("./makeEcomData.R")
pathMamOccsF <- "./model_inputs/PleistoceneSites_SpOccs.csv"
pathEcoTraits <- "./data/DentalTraits_Species_130524.csv"

ecomDataS <- makeEcomData(pathMamOccs = pathMamOccsF, pathEcoTraits = pathEcoTraits)
write.csv(ecomDataS, "./model_inputs/NOWsites_Species_EcoStats.csv")

pathMamOccsF <- "./model_inputs/PleistoceneLargeSites_GenusOccs.csv"
pathEcoTraits <- "./data/DentalTraits_Genus_010824.csv"
ecomDataG <- makeEcomDataG(pathMamOccs = pathMamOccsF, pathEcoTraits = pathEcoTraits)

write.csv(ecomDataG, "./model_inputs/NOWsites_Genus_EcoStats_Sep24.csv")
