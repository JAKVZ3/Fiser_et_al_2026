library(relaimpo)
library(mgcv)
library(ggpubr)
library(ggh4x)
library(ggtext)
library(dplyr)
library(patchwork)
library(tidyverse)
library(vegan)

setwd("C:/Users/Jiri/Desktop/COST/Petr_clanek/")

# Loading the dataset
Dry_dataset<- readRDS("Data/Dry_dataset.rds")

# List of species
Species<- as.data.frame(unique(Dry_dataset$SPECIES)); colnames(Species)<- "Species"

# Dataframes for results
Models_results<- data.frame(VAR = NA, RelImp = NA, P_vals = NA, Effect = NA, Species = NA, Index = NA)
GAMs<- data.frame(RESIDUAL = NA, Dep_data = NA, GAM_fit = NA, GAM_SE = NA, GAM_upper = NA, GAM_lower = NA, Species = NA, Index = NA, Deposition = NA)

# Cycle for each species (models for resistance and resilience)
for (i in c(1:nrow(Species))) {
  
  #=============================================================#
  ####               Models for resistance                   ####
  #=============================================================#
  
  print(paste("RT", i))
  
  # Filtering species
  Set<- filter(Dry_dataset, SPECIES == Species[i, "Species"])
  
  #=================================#
  ####      Basic model         ####
  #=================================#
  
  # Building the basic model and saving its matrix
  Model_RT<- lm (RT ~ TWI + preSUMMERcwb_mean + preWINTERcwb_mean + preAUTUMNcwb_mean + 
                   preSPRINGcwb_mean +preAUTUMN_cwb + preWINTER_cwb + SPRING_cwb + SUMMER_cwb + 
                   AGE + PC_soil , data = Set)
  
  Species[i, "RT_R2"]<- summary(Model_RT)$r.squared
  Species[i, "RT_P_val"]<-  pf(summary(Model_RT)$fstatistic[1],summary(Model_RT)$fstatistic[2],summary(Model_RT)$fstatistic[3],lower.tail = FALSE)
  
  # Getting relative importance of variables, their significance and effect direction
  #RelImp<-calc.relimp(Model_RT, type = "lmg", rela = T)$lmg
  RelImp<-calc.relimp(Model_RT, type = "lmg", rela = F)$lmg
  
  P_vals<- summary(Model_RT)$coefficients[c(2:9),4]
  Effect<- Model_RT[["coefficients"]][2:9]
  
  # Final table
  RT_results<- as.data.frame(cbind(RelImp, P_vals, Effect))
  RT_results$Species<- Species[i, "Species"]
  RT_results$Index<- "RT"
  RT_results$VAR<- rownames(RT_results)
  
  Models_results<- rbind(Models_results, RT_results)
  
  #===================================#
  ####        GAM for Dep 10       ####
  #===================================#
  
  Set$RESIDUAL<- residuals(Model_RT)
  
  GAM_10<- gam(RESIDUAL ~ s(PCA_dep10, k=4, fx = TRUE) , data = Set, method = "REML")
  
  Species[i, "RT_GAM10"]<- GAM_10[["deviance"]]/100
  
  # Saving GAM fit
  Set$GAM_fit<- predict.gam(GAM_10, type = "response", se.fit = TRUE)$fit
  Set$GAM_SE<- predict.gam(GAM_10, type = "response", se.fit = TRUE)$se.fit
  Set$GAM_upper<- Set$GAM_fit + 1.96*Set$GAM_SE
  Set$GAM_lower<- Set$GAM_fit - 1.96*Set$GAM_SE
  
  Set$Species<- Species[i, "Species"]
  Set$Index<- "RT"
  Set$Deposition<- "10"
  
  Connect<- Set[,c(15, 30:37)]
  colnames(Connect)[1]<- "Dep_data"
  
  GAMs<- rbind(GAMs, Connect)
  
  Set<- Set[, -c(31:37)]
  
  #===================================#
  ####        GAM for Dep 80       ####
  #===================================#
  
  GAM_80<- gam(RESIDUAL ~ s(PCA_dep80, k=4, fx = TRUE) , data = Set, method = "REML")
  
  Species[i, "RT_GAM80"]<- GAM_80[["deviance"]]/100
  
  # Saving GAM fit
  Set$GAM_fit<- predict.gam(GAM_80, type = "response", se.fit = TRUE)$fit
  Set$GAM_SE<- predict.gam(GAM_80, type = "response", se.fit = TRUE)$se.fit
  Set$GAM_upper<- Set$GAM_fit + 1.96*Set$GAM_SE
  Set$GAM_lower<- Set$GAM_fit - 1.96*Set$GAM_SE
  
  Set$Species<- Species[i, "Species"]
  Set$Index<- "RT"
  Set$Deposition<- "80"
  
  Connect<- Set[,c(16, 30:37)]
  colnames(Connect)[1]<- "Dep_data"
  
  GAMs<- rbind(GAMs, Connect)
  
  rm(Set)
  
  #=============================================================#
  ####              Models for resilience                   ####
  #=============================================================#
  
  print(paste("RS", i))
  
  # Filtering species
  Set<- filter(Dry_dataset, SPECIES == Species[i, "Species"])
  
  #=================================#
  ####      Basic model         ####
  #=================================#
  
  # Building the bacĹ›ic model and saving its metrix
  Model_RS<- lm (RS ~ TWI + preWINTERcwb_mean + preAUTUMNcwb_mean + preSPRINGcwb_mean + 
                   preSUMMERcwb_mean + posWINTERcwb_mean + posSPRINGcwb_mean + posSUMMERcwb_mean + 
                   posAUTUMNcwb_mean + preAUTUMN_cwb + preWINTER_cwb + SPRING_cwb + SUMMER_cwb + 
                   AGE + PC_soil, data = Set)
  
  Species[i, "RS_R2"]<- summary(Model_RS)$r.squared
  Species[i, "RS_P_val"]<-  pf(summary(Model_RS)$fstatistic[1],summary(Model_RS)$fstatistic[2],summary(Model_RS)$fstatistic[3],lower.tail = FALSE)
  
  # Getting relative impoRSance of variables, their significance and effect direction
  #RelImp<-calc.relimp(Model_RS, type = "lmg", rela = T)$lmg
  RelImp<-calc.relimp(Model_RS, type = "lmg", rela = F)$lmg
  
  P_vals<- summary(Model_RS)$coefficients[c(2:12),4]
  Effect<- Model_RS[["coefficients"]][2:12]
  
  # Final table
  RS_results<- as.data.frame(cbind(RelImp, P_vals, Effect))
  RS_results$Species<- Species[i, "Species"]
  RS_results$Index<- "RS"
  RS_results$VAR<- rownames(RS_results)
  
  Models_results<- rbind(Models_results, RS_results)
  
  #===================================#
  ####        GAM for Dep 10       ####
  #===================================#
  
  Set$RESIDUAL<- residuals(Model_RS)
  
  GAM_10<- gam(RESIDUAL ~ s(PCA_dep10, k=4, fx = TRUE) , data = Set, method = "REML")
  
  Species[i, "RS_GAM10"]<- GAM_10[["deviance"]]/100
  
  # Saving GAM fit
  Set$GAM_fit<- predict.gam(GAM_10, type = "response", se.fit = TRUE)$fit
  Set$GAM_SE<- predict.gam(GAM_10, type = "response", se.fit = TRUE)$se.fit
  Set$GAM_upper<- Set$GAM_fit + 1.96*Set$GAM_SE
  Set$GAM_lower<- Set$GAM_fit - 1.96*Set$GAM_SE
  
  Set$Species<- Species[i, "Species"]
  Set$Index<- "RS"
  Set$Deposition<- "10"
  
  Connect<- Set[,c(15, 30:37)]
  colnames(Connect)[1]<- "Dep_data"
  
  GAMs<- rbind(GAMs, Connect)  
  Set<- Set[, -c(31:37)]
  
  #===================================#
  ####        GAM for Dep 80       ####
  #===================================#
  
  GAM_80<- gam(RESIDUAL ~ s(PCA_dep80, k=4, fx = TRUE) , data = Set, method = "REML")
  
  Species[i, "RS_GAM80"]<- GAM_80[["deviance"]]/100
  
  # Saving GAM fit
  Set$GAM_fit<- predict.gam(GAM_80, type = "response", se.fit = TRUE)$fit
  Set$GAM_SE<- predict.gam(GAM_80, type = "response", se.fit = TRUE)$se.fit
  Set$GAM_upper<- Set$GAM_fit + 1.96*Set$GAM_SE
  Set$GAM_lower<- Set$GAM_fit - 1.96*Set$GAM_SE
  
  Set$Species<- Species[i, "Species"]
  Set$Index<- "RS"
  Set$Deposition<- "80"
  
  Connect<- Set[,c(16, 30:37)]
  colnames(Connect)[1]<- "Dep_data"
  
  GAMs<- rbind(GAMs, Connect)
  
  rm(Set)
  
}

# Adding some variables for ggploting (ordering, nesting...)
Models_results<- Models_results[-1,]
Models_results$TREE_TYPE<- ifelse(Models_results$Species %in% c("PISY", "PCAB", "ABAL", "LADE"), "Conifer", "Broadleaf")
Models_results$Species_n = factor(Models_results$Species, levels=c("FASY","QUsp","ABAL", "LADE", "PCAB", "PISY")) 

Species$TREE_TYPE<- ifelse(Species$Species %in% c("PISY", "PCAB", "ABAL", "LADE"), "Conifer", "Broadleaf")
Species$Species_n = factor(Species$Species, levels=c("FASY","QUsp","ABAL", "LADE", "PCAB", "PISY")) 

GAMs<- GAMs[-1,]
GAMs$TREE_TYPE<- ifelse(GAMs$Species %in% c("PISY", "PCAB", "ABAL", "LADE"), "Conifer", "Broadleaf")
GAMs$Deposition2<- ifelse(GAMs$Deposition == "10", "Recent deposition (10 years)", "Past deposition (1980s)")

# Just to rename the variables so they are not so long in graph
Models_results<- Models_results %>% 
  mutate(VAR2 = case_when(Models_results[,"VAR"] == "TWI" ~  "TWI",
                          Models_results[,"VAR"] == "AGE" ~  "AGE",
                          Models_results[,"VAR"] == "PC_soil" ~  "SOIL",
                          Models_results[,"VAR"] == "preSUMMER_cwb" ~  "preSUM",
                          Models_results[,"VAR"] == "preWINTER_cwb" ~  "preWIN",
                          Models_results[,"VAR"] == "preAUTUMN_cwb" ~  "preAUT",
                          Models_results[,"VAR"] == "SPRING_cwb" ~  "SPR",
                          Models_results[,"VAR"] == "SUMMER_cwb" ~  "SUM",
                          Models_results[,"VAR"] == "posAUTUMNcwb_mean" ~  "posAUTm",
                          Models_results[,"VAR"] == "posSPRINGcwb_mean" ~  "posSPRm",
                          Models_results[,"VAR"] == "posSUMMERcwb_mean" ~  "posSUMm",
                          Models_results[,"VAR"] == "posWINTERcwb_mean" ~  "posWINm",
                          Models_results[,"VAR"] == "preAUTUMNcwb_mean" ~  "preAUTm",
                          Models_results[,"VAR"] == "preSUMMERcwb_mean" ~  "preSUMm",
                          Models_results[,"VAR"] == "preSPRINGcwb_mean" ~  "preSPRm",
                          Models_results[,"VAR"] == "preWINTERcwb_mean" ~  "preWINm"))

# Sequence for RS
Models_results$VAR_RS <- factor(Models_results$VAR2, 
                              levels = c("TWI","AGE", "SOIL","preSPRm","preSUMm", "preAUTm", "preWINm", "preAUT", "preWIN", "SPR", "SUM", "posSPRm", "posSUMm", "posAUTm", "posWINm"))

# Sequence for RT
Models_results$VAR_RT <- factor(Models_results$VAR2, 
                              levels = c("TWI", "AGE", "SOIL","preSPRm","preSUMm", "preAUTm", "preWINm","preSUM" ,"preAUT" ,"preWIN","SPR","SUM"))

#=================================================#
####         Fig. 4 (NDVI resilience)          ####
#=================================================#

# Basic models factors importance
RS_basic<- ggplot() + 
  geom_bar(data = Models_results[Models_results$Index == "RS",], 
           aes(x=VAR_RS, y = RelImp, fill = Effect>0, alpha = P_vals<0.05), stat = "identity", color = "black") + 
  
  geom_richtext(data = Species, mapping = aes(x = 4, y = 0.05, 
                                              label = paste0("p = ", sprintf("%0.3f",round(RS_P_val, 3)), " ; ", 
                                                             "R<sup>2</sup> = " , sprintf("%0.3f",round(RS_R2, 3)))), alpha = 0.7)+
  scale_alpha_manual(values = c(`FALSE` = 0.2, `TRUE` = 1))+
  facet_wrap(~Species_n, ncol = 1) + 
  labs(x= "", y= "Relative importance")+
  scale_fill_manual(values = c("#f76254", "#b2db5a"))+
  theme(axis.text.x = element_text())+
  theme(axis.ticks = element_line(color = "black"))+
  theme(strip.text  = element_text(size = 12))+
  theme(axis.text.x = element_text(size = 12, color="black", angle=45, hjust = 1))+
  theme(axis.text.y = element_text(size = 12, color="black"))+
  theme(axis.title.x = element_text(size = 12))+
  theme(axis.title.y = element_text(size = 12))+
  theme(legend.text = element_text(size = 12))+
  theme(legend.title = element_text(size = 12))+
  theme(panel.background = element_blank())+
  theme(panel.grid = element_blank())+
  theme(axis.line = element_line(colour = "black"))+
  theme(legend.position = "none")+
  theme(legend.key.width= unit(15, 'mm'))

# GAMs
#RS_GAM_text<- Species[,c(1,4,5)] |> pivot_longer(cols = c(2,3), names_to = c("Deposition"))
#RS_GAM_text$Deposition<- substring(RS_GAM_text$Deposition, 7, 8)

RS_GAMs<- ggplot(data = GAMs[GAMs$Index == "RS",]) + 
  geom_point (mapping = aes(x = Dep_data, y = RESIDUAL)) +  
  geom_ribbon(aes(x=Dep_data, y = GAM_fit, ymin=GAM_lower, ymax = GAM_upper), fill = "grey", alpha = 0.5) + 
  geom_line(aes(x=Dep_data, y = GAM_fit), color = "purple", linewidth = 1)+
  geom_hline(yintercept = 0, linetype = "dotted")+
  
  #geom_richtext(data = RT_GAM_text, mapping = aes(x = -0.04, y = 0.1, 
  #                                                label = paste0("dev = ", sprintf("%0.3f",round(value, 3)))), alpha = 0.7)+
  facet_nested(TREE_TYPE+Species~Deposition2, axes = "all")+
  labs(x = "PC1 of deposition", y = "Residual")+
  
  theme(axis.text.x = element_text())+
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
  theme(legend.position = "none")+
  theme(legend.key.width= unit(15, 'mm'))

RS_basic + RS_GAMs +
  plot_layout(ncol = 2, widths = c(0.8, 1), guides = "collect")+
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 18, face = "bold"))& 
  theme(plot.tag.position = c(0.02, 0.98))

ggsave("Graphs/RS_models.jpg", height = 250, width = 300, units = "mm", dpi = 300)


#=================================================#
####         Fig. 5 (NDVI resistance)          ####
#=================================================#

# Basic models factors importance
RT_basic<- ggplot() + 
  geom_bar(data = Models_results[Models_results$Index == "RT",], 
           aes(x=VAR_RT, y = RelImp, fill = Effect>0, alpha = P_vals<0.05), stat = "identity", color = "black") + 
  geom_richtext(data = Species, mapping = aes(x = 3, y = 0.05, 
                                              label = paste0("p = ", sprintf("%0.3f",round(RT_P_val, 3)), " ; ", 
                                                             "R<sup>2</sup> = " , sprintf("%0.3f",round(RT_R2, 3)))), alpha = 0.7)+
  
  facet_wrap(~Species_n, ncol = 1) + 
  labs(x= "", y= "Relative importance")+
  scale_fill_manual(values = c("#f76254", "#b2db5a"))+
  
  scale_alpha_manual(values = c(`FALSE` = 0.2, `TRUE` = 1))+
  theme(axis.text.x = element_text())+
  theme(axis.ticks = element_line(color = "black"))+
  theme(strip.text  = element_text(size = 12))+
  theme(axis.text.x = element_text(size = 12, color="black", angle=45, hjust = 1))+
  theme(axis.text.y = element_text(size = 12, color="black"))+
  theme(axis.title.x = element_text(size = 12))+
  theme(axis.title.y = element_text(size = 12))+
  theme(legend.text = element_text(size = 12))+
  theme(legend.title = element_text(size = 12))+
  theme(panel.background = element_blank())+
  theme(panel.grid = element_blank())+
  theme(axis.line = element_line(colour = "black"))+
  theme(legend.position = "none")+
  theme(legend.key.width= unit(15, 'mm'))

# GAMs
#RT_GAM_text<- Species[,c(1,4,5)] |> pivot_longer(cols = c(2,3), names_to = c("Deposition"))
#RT_GAM_text$Deposition<- substring(RT_GAM_text$Deposition, 7, 8)

RT_GAMs<- ggplot(data = GAMs[GAMs$Index == "RT",]) + 
  geom_point (mapping = aes(x = Dep_data, y = RESIDUAL)) +  
  geom_ribbon(aes(x=Dep_data, y = GAM_fit, ymin=GAM_lower, ymax = GAM_upper), fill = "grey", alpha = 0.5) + 
  geom_line(aes(x=Dep_data, y = GAM_fit), color = "purple", linewidth = 1)+
  geom_hline(yintercept = 0, linetype = "dotted")+
  
  #geom_richtext(data = RT_GAM_text, mapping = aes(x = -0.04, y = 0.1, 
  #                                                label = paste0("dev = ", sprintf("%0.3f",round(value, 3)))), alpha = 0.7)+
  facet_nested(TREE_TYPE+Species~Deposition2, axes = "all")+
  labs(x = "PC1 of deposition", y = "Residual")+
  
  theme(axis.text.x = element_text())+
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
  theme(legend.position = "none")+
  theme(legend.key.width= unit(15, 'mm'))

RT_basic + RT_GAMs +
  plot_layout(ncol = 2, widths = c(0.8, 1), guides = "collect")+
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 18, face = "bold"))& 
  theme(plot.tag.position = c(0.02, 0.98))

ggsave("Graphs/RT_models.jpg", height = 250, width = 300, units = "mm", dpi = 300)


#===============================================#
####          Fig. SX (Dry years)            ####
#===============================================#

# Dry years distribution in time
Dry_hist<- aggregate(Dry_dataset, list(Dry_dataset$SPECIES, Dry_dataset$YEAR, Dry_dataset$SEASON), "length"); colnames(Dry_hist)[1:4]<- c("SPECIES","YEAR", "SEASON","COUNT"); Dry_hist[,c(5:29)]<- NULL

Dry_hist$TREE_TYPE<- ifelse(Dry_hist$SPECIES %in% c("PISY", "PCAB", "ABAL", "LADE"), "Conifer", "Broadleaf")

ggplot(Dry_hist)+geom_bar(aes(x=YEAR, y = COUNT, fill = SEASON), color = "black", stat = "identity", position = position_dodge(preserve = 'single'))+
  scale_fill_manual(values = c("#7FBF7B", "#FDB863"))+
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

#===============================================#
####           Fig. SX (Soil PCA)            ####
#===============================================#

Site_list<-read.table("Data/Study_sites/Site_list.txt", dec = ",", header = T, sep = "\t")
Site_list<- Site_list[Site_list$TYPE == "dendro",]

PCA_soil <- pca(Site_list[,17:22])
PC_var<- PCA_soil$CA$eig/ sum(PCA_soil$CA$eig) * 100
PCA_load<- as.data.frame(PCA_soil$CA$v[,c(1,2)])
PCA_load$VAR<- rownames(PCA_load)

ggplot()+
  geom_segment(data = PCA_load, aes(x = 0, xend = PC1, y = 0, yend = PC2, color = VAR), 
               arrow = arrow(length = unit(0.025, "npc"), type = "open"), lwd = 1)+
  
  labs(x= paste("PC1 =", round(PC_var[1],2), "%"), 
       y= paste("PC2 =", round(PC_var[2],2), "%"),
       color = "")+
  theme(strip.text.y = element_blank())+
  theme(panel.background = element_blank())+
  theme(axis.line = element_line(colour = "black"))+
  theme(strip.text  = element_text(size = 12))+
  theme(axis.text.x = element_text(size = 12))+
  theme(axis.text.y = element_text(size = 12))+
  theme(panel.spacing = unit(1.5, "lines"))+
  theme(axis.title.x = element_text(size = 12))+
  theme(axis.title.y = element_text(size = 12))+
  theme(legend.position = "bottom")+
  theme(legend.title = element_text(size = 12))+
  theme(legend.text = element_text(size = 15))+
  theme(legend.key.width= unit(10, 'mm'))

ggsave("Graphs/PCA_soil.tiff", height = 150, width = 150, units = "mm", dpi = 300)

#===============================================#
####        Fig. SX (Pollution PCA)         ####
#===============================================#

Pollution<- readRDS("Data/Pollution/Pollution.rds")

# Aggregation of deposition in 10 years before dry year by PCA
PCA_dep10 <- pca(Pollution[,5:8])

# Aggregation of deposition during 80s by PCA
PCA_dep80 <- pca(Pollution[,9:12])

PCA_poll<-as.data.frame(rbind(PCA_dep10$CA$v[,c(1,2)]*(-1), PCA_dep80$CA$v[,c(1,2)]*(-1)))
PCA_poll[PCA_poll$TIME == "Dep80", "PC2"]<- PCA_poll[PCA_poll$TIME == "Dep80", "PC2"]*-(1)
PCA_poll$TIME<- rep(c("Dep10", "Dep80"), each = 4)
PCA_poll$VAR<- rep(c("NOsum", "NHsum", "Nsum", "SOsum"),2)

PCA_poll_var<-as.data.frame(rbind((PCA_dep10$CA$eig/sum(PCA_dep10$CA$eig) * 100)[1:2],
                              (PCA_dep80$CA$eig/sum(PCA_dep80$CA$eig) * 100)[1:2]))
PCA_poll_var$TIME<- c("Dep10", "Dep80")

ggplot()+
  geom_segment(data = PCA_poll, aes(x = 0, xend = PC1, y = 0, yend = PC2, color = VAR), 
               arrow = arrow(length = unit(0.025, "npc"), type = "open"), lwd = 1)+
  
  facet_wrap(~TIME)+
  
  geom_richtext(
    data = PCA_poll_var,
    aes(x = -Inf, y = 0.3, label = paste0("PC1 = ", round(PC1,2), " %", 
                                          "\n\n", 
                                          "PC2 = ", round(PC2,2), " %")),
    hjust = -0.1, vjust = -0.5,
    inherit.aes = FALSE, alpha = 0.7)+
  
  labs(x = "Principal component 1", x = "Principal component 2", color = "")+
  theme(strip.text.y = element_blank())+
  theme(panel.background = element_blank())+
  theme(axis.line = element_line(colour = "black"))+
  theme(strip.text  = element_text(size = 12))+
  theme(axis.text.x = element_text(size = 12))+
  theme(axis.text.y = element_text(size = 12))+
  theme(panel.spacing = unit(1.5, "lines"))+
  theme(axis.title.x = element_text(size = 12))+
  theme(axis.title.y = element_text(size = 12))+
  theme(legend.position = "bottom")+
  theme(legend.title = element_text(size = 12))+
  theme(legend.text = element_text(size = 15))+
  theme(legend.key.width= unit(10, 'mm'))

ggsave("Graphs/PCA_pollution.tiff", height = 150, width = 250, units = "mm", dpi = 300)
