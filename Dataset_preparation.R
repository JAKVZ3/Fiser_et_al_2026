library(terra)
library(RCzechia)
library(pointRes)
library(ggplot2)
library(vegan)
library(Hmisc)
library(ggcorrplot)

setwd("C:/Users/Jiri/Desktop/COST/")

# Loading list of sites and dry years
Site_list<-read.table("Data/Study_sites/Site_list.txt", dec = ",", header = T, sep = "\t")
Site_spatial<- Site_list |> vect(geom = c("LON", "LAT"), crs="EPSG:4326")

Dry_years<- read.table("Data/Dry_years.txt", header = T, dec = ".")

#===========================================#
####         1. Resilience and AGE       ####
#===========================================#

# Loading of detrended NDVI series
NDVI_series<- read.table("Data/NDVI/NDVI_det.txt", check.names = F)

# Four years before and two years after dry event
Indices<- res.comp(NDVI_series, nb.yrs = c(4,2))
Resilience<- as.data.frame(Indices$resil)
Resistance<- as.data.frame(Indices$resist)

NDVI_indices<- Dry_years

for (i in c(1:nrow(Dry_years))) {
  
  site<-Dry_years[i, "NUM"]
  year<- Dry_years[i, "YEAR"]
  
  NDVI_indices[i, "RS"]<- Resilience[rownames(Resilience) == year , site]
  NDVI_indices[i, "RT"]<- Resistance[rownames(Resilience) == year , site]
  
  # Calculation of AGE in given dry year
  NDVI_indices[i, "AGE"] <- Dry_years[i, "YEAR"] - Site_list[Site_list$NUM == site, "AGE"]
  
}

#===============================================#
####      2. Aggregation of soil data        ####
#===============================================#
PCA_soil <- pca(Site_list[,17:22])
PCA_soil$CA$eig/ sum(PCA_soil$CA$eig) * 100
Site_list$PC_soil <- PCA_soil[["CA"]][["u"]][,1]

#===============================================#
####          3. CWB calculation             ####
#===============================================#

# Loading shapefile of Czechia
CZ<- republika(resolution = "high") |> vect()

# Loading NC files with precipitation and evapotranspiration, croping to Czechia
PET<- rast("Data/Climate/pet_wgs_month.nc") |> crop(CZ, mask = T)
PREC<- rast("Data/Climate/sra_wgs_month.nc")|> crop(CZ, mask = T)

# Calculation of Climatic water balance
CWB<- PREC-PET
names(CWB)<- paste("CWB", seq(1:720), sep = "_")

plet(CWB[[8]]) |> points(Site_spatial)

# Loading function for season climate calculation
source("Scripts/Accompanying/Seasonal_climate.R")

# Adding coordinates to dry years
Climate<- merge(Dry_years, Site_list[,c(1,7,8)], all.x =T)

# Dataframe for climate timeseries
STORAGE_CWB <- data.frame(Date = seq(from = as.Date("19610101", tryFormats = c("%Y%m%d")), to = as.Date("20201201", tryFormats = c("%Y%m%d")), by = "month"))

# Cycle for calculation of seasonal CWB variables for each dry year and site
for (i in c(1:nrow(Dry_years))) {
  
  print(i)
  
  # Selection of site
  site<- Climate[i,] |> vect(geom = c("LON", "LAT"), crs="EPSG:4326")

  # Extraction of CWB time series
  STORAGE_CWB$CWB<- terra::extract(CWB, site, ID = F) |> t() |> as.vector()

  # Calculation of seasonal totals
  Seasonal_CWB<- seasonal_totals(STORAGE_CWB, "Date", "CWB")
  
  # Selection of dry year
  Dry_year<- as.numeric(Climate[i, "YEAR"])
  
  # CWB in dry year
  Climate[i, "SPRING_cwb"]<- Seasonal_CWB[Seasonal_CWB$Year == Dry_year & Seasonal_CWB$Season == "Spring", "Total"]
  Climate[i, "SUMMER_cwb"]<- Seasonal_CWB[Seasonal_CWB$Year == Dry_year & Seasonal_CWB$Season == "Summer", "Total"]
  
  # CWB one year before
  Climate[i, "preSUMMER_cwb"]<- Seasonal_CWB[Seasonal_CWB$Year == Dry_year-1 & Seasonal_CWB$Season == "Summer", "Total"]
  Climate[i, "preAUTUMN_cwb"]<- Seasonal_CWB[Seasonal_CWB$Year == Dry_year-1 & Seasonal_CWB$Season == "Autumn", "Total"]
  Climate[i, "preWINTER_cwb"]<- Seasonal_CWB[Seasonal_CWB$Year == Dry_year & Seasonal_CWB$Season == "Winter", "Total"]
  
  # CWB four years before
  Start<- Dry_year-4
  End<- Dry_year-1
  
  Climate[i, "preWINTERcwb_mean"]<- mean(Seasonal_CWB[Seasonal_CWB$Year %in% c(Start:End) & Seasonal_CWB$Season == "Winter", "Total"][[1]])
  Climate[i, "preAUTUMNcwb_mean"]<- mean(Seasonal_CWB[Seasonal_CWB$Year %in% c(Start:End) & Seasonal_CWB$Season == "Autumn", "Total"][[1]])
  Climate[i, "preSPRINGcwb_mean"]<- mean(Seasonal_CWB[Seasonal_CWB$Year %in% c(Start:End) & Seasonal_CWB$Season == "Spring", "Total"][[1]])
  Climate[i, "preSUMMERcwb_mean"]<- mean(Seasonal_CWB[Seasonal_CWB$Year %in% c(Start:End) & Seasonal_CWB$Season == "Summer", "Total"][[1]])
  
  Start_f<- Dry_year+1
  End_f<- Dry_year+2
  
  # CWB two years after
  Climate[i, "posWINTERcwb_mean"]<- mean(Seasonal_CWB[Seasonal_CWB$Year %in% c(Start_f:End_f) & Seasonal_CWB$Season == "Winter", "Total"][[1]])
  Climate[i, "posAUTUMNcwb_mean"]<- mean(Seasonal_CWB[Seasonal_CWB$Year %in% c(Start_f:End_f) & Seasonal_CWB$Season == "Autumn", "Total"][[1]])
  Climate[i, "posSPRINGcwb_mean"]<- mean(Seasonal_CWB[Seasonal_CWB$Year %in% c(Start_f:End_f) & Seasonal_CWB$Season == "Spring", "Total"][[1]])
  Climate[i, "posSUMMERcwb_mean"]<- mean(Seasonal_CWB[Seasonal_CWB$Year %in% c(Start_f:End_f) & Seasonal_CWB$Season == "Summer", "Total"][[1]])
  
}

#===========================================#
####     4. Calculating the pollution    ####
#===========================================#

# Loading of pollution rasters 1900–2017
NO<- rast("Data/Pollution/deposits_NO.tif")
NH<- rast("Data/Pollution/deposits_NH.tif")
NSUM<- rast("Data/Pollution/deposits_NSUM.tif")
SO<- rast("Data/Pollution/deposits_SO.tif")

plet(SO[[1]]) |> 
  points(Site_spatial)

Sites_NO<- as.data.frame(terra::extract(x=NO, y=Site_spatial, ID = F)); colnames(Sites_NO)<- c(1900:2017)
Sites_NH<- as.data.frame(terra::extract(x=NH, y=Site_spatial, ID = F)); colnames(Sites_NH)<- c(1900:2017)
Sites_NSUM<- as.data.frame(terra::extract(x=NSUM, y=Site_spatial, ID = F)); colnames(Sites_NSUM)<- c(1900:2017)
Sites_SO<- as.data.frame(terra::extract(x=SO, y=Site_spatial, ID = F)); colnames(Sites_SO)<- c(1900:2017)

# Resulting dataset of pollution
Pollution<- Dry_years

for (i in c(1:nrow(Dry_years))) {
  
  site<-Dry_years[i, "NUM"]
  
  Site_NO<-as.data.frame(t(Sites_NO[rownames(Sites_NO) == site,])); colnames(Site_NO)<- paste("NO", site, sep = "_")
  Site_NH<-as.data.frame(t(Sites_NH[rownames(Sites_NH) == site,])); colnames(Site_NH)<- paste("NH", site, sep = "_")
  Site_NSUM<-as.data.frame(t(Sites_NSUM[rownames(Sites_NSUM) == site,])); colnames(Site_NSUM)<- paste("NSUM", site, sep = "_")
  Site_SO<-as.data.frame(t(Sites_SO[rownames(Sites_SO) == site,])); colnames(Site_SO)<- paste("SO", site, sep = "_")
  #Site_SOTHF<-as.data.frame(t(Sites_SOTHF[rownames(Sites_SOTHF) == site,])); colnames(Site_SOTHF)<- paste("SOTHF", site, sep = "_")
  
  Dry_year<- as.numeric(Dry_years[i, "YEAR"])
  Start<- Dry_year-10
  End<- Dry_year-1
  
  # Pollution ten years before the dry year
  Pollution[i, "NOsum10"]<- sum(Site_NO[rownames(Site_NO) %in% c(Start:End), ])
  Pollution[i, "NHsum10"]<- sum(Site_NH[rownames(Site_NH) %in% c(Start:End), ])
  Pollution[i, "Nsum10"]<-  sum(Site_NSUM[rownames(Site_NSUM) %in% c(Start:End), ])
  Pollution[i, "SOsum10"]<- sum(Site_SO[rownames(Site_SO) %in% c(Start:End), ])

  # Pollution from 1970–1980
  Pollution[i, "NOsum80s"]<- sum(Site_NO[rownames(Site_NO) %in% c(1970:1990), ])
  Pollution[i, "NHsum80s"]<- sum(Site_NH[rownames(Site_NH) %in% c(1970:1990), ])
  Pollution[i, "Nsum80s"]<-  sum(Site_NSUM[rownames(Site_NSUM) %in% c(1970:1990), ])
  Pollution[i, "SOsum80s"]<- sum(Site_SO[rownames(Site_SO) %in% c(1970:1990), ])

}

Pollution<- na.omit(Pollution)
saveRDS(Pollution, "Pollution.rds")
# Recalculation to molar sums of N and S
# molar weights
NO_molar<- 62.0049 # NO3, valence 1
NH_molar<- 18.04 # NH4, valence 1
SO_molar<- 96.06 # SO4, valence 2, therefore we need to divide by 2

Pollution$NSsum10<- ((Pollution$NOsum10 *1000)/NO_molar) + ((Pollution$NHsum10 *1000)/NH_molar) + (((Pollution$SOsum10 *1000)/SO_molar)/2)
Pollution$NSsum80<- ((Pollution$NOsum80 *1000)/NO_molar) + ((Pollution$NHsum80 *1000)/NH_molar) + (((Pollution$SOsum80 *1000)/SO_molar)/2)

# Aggregation of deposition in 10 years before dry year by PCA
PCA_dep10 <- pca(Pollution[,5:8])
(PCA_dep10$CA$eig/sum(PCA_dep10$CA$eig) * 100)
Pollution$PCA_dep10 <- PCA_dep10[["CA"]][["u"]][,1] * (-1)

# Aggregation of deposition during 80s by PCA
PCA_dep80 <- pca(Pollution[,9:12])
(PCA_dep80$CA$eig/sum(PCA_dep80$CA$eig) * 100)
Pollution$PCA_dep80 <- PCA_dep80[["CA"]][["u"]][,1] * (-1)

#===========================================#
####         5. Merging together         ####
#===========================================#

Dry_dataset<- merge(NDVI_indices, Site_list[,c(1,5:9, 12, 23)], by.x = "NUM", by.y = "NUM", all.y = T)
Dry_dataset<- cbind(Dry_dataset, Climate[,c(7:19)])
Dry_dataset<- cbind(Dry_dataset, Pollution[,c(15:16)])

Dry_dataset<- Dry_dataset[,c(1, 2, 8:12, 4, 3, 5:7, 13, 14, 28, 29, 15:27)]

colSums(is.na(Dry_dataset)) # NAs check

# Some stands are to young to experience some old dry years, 
# therefore they have negative Dry_age, so I am erasing them (63 dry years)
Dry_dataset<- Dry_dataset[Dry_dataset$AGE > 1,]

# Selecting only dry years with real decrease in growth
Dry_dataset<- Dry_dataset[Dry_dataset$RT<1,]

# Focusing on dendro sites now, maybe in future also on other, who knows...
Dry_dataset<- Dry_dataset[Dry_dataset$TYPE == "dendro",]

# Saving the dataset
saveRDS(Dry_dataset, "Data/Dry_dataset.rds")

#===========================================#
####               6. Charts             ####
#===========================================#

# Multicolinearity
Intercor<- rcorr(as.matrix(Dry_dataset[,c(12:29)]))
corr<- round(Intercor$r, 2)
p.mat<- round(Intercor$P, 2)

ggcorrplot(corr, type = "lower", p.mat = p.mat, ggtheme = ggplot2::theme_gray, lab = T, 
           sig.level = 0.01, pch.cex = 10, 
           colors = c("#6D9EC1", "white", "#E46726"))

ggsave("Graphs/Multicolinearity.tiff", height = 250, width = 250, units = "mm", dpi = 300)

# Dry years distribution in time
Dry_hist<- aggregate(Dry_dataset, list(Dry_dataset$SPECIES, Dry_dataset$YEAR, Dry_dataset$SEASON), "length"); colnames(Dry_hist)[1:4]<- c("SPECIES","YEAR", "SEASON","COUNT"); Dry_hist[,c(5:29)]<- NULL

Dry_hist$TREE_TYPE<- ifelse(Dry_hist$SPECIES %in% c("PISY", "PCAB", "ABAL", "LADE"), "Conifer", "Broadleaf")

ggplot(Dry_hist)+geom_bar(aes(x=YEAR, y = COUNT, fill = SEASON), color = "black", stat = "identity", position = position_dodge(preserve = 'single'))+
  scale_fill_manual(values = c("#b2db5a", "#f76254"))+
  labs(x= "", y="Number of sites", fill = "Season")+
  facet_nested(TREE_TYPE+SPECIES~"Drought events", axes = "all")+
  
  theme(axis.ticks = element_line(color = "black"))+
  theme(strip.text  = element_text(size = 12))+
  theme(axis.text.x = element_text(size = 12, color="black"))+
  theme(axis.text.y = element_text(size = 12, color="black"))+
  theme(axis.title.x = element_text(size = 12))+
  theme(axis.title.y = element_text(size = 12))+
  theme(legend.text = element_text(size = 12))+
  theme(legend.title = element_text(size = 12))+
  theme(panel.background = element_blank())+
  theme(panel.grid = element_blank())+
  theme(axis.line = element_line(colour = "black"))+
  theme(legend.position = "bottom", legend.margin=margin(t=-20))+
  theme(legend.key = element_rect(colour = "transparent", fill = "white"))

ggsave("Graphs/Dry_years.tiff", height = 250, width = 180, units = "mm", dpi = 300)
