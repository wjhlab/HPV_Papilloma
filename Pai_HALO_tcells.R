rm(list = ls())

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
work<-getwd()


require(scales);require(readxl);require(plyr);require(dplyr);require(DataEditR); 
require(Rphenograph);require(Hmisc); require(ComplexHeatmap); require(pals); require(matrixStats);
require(reshape2); require(ggplot2); require(tidyverse); require(ggpubr)


#Set up levels ======
samplevels=c("RRP03 C0_ROI_001_Proliferative", "RRP03 C0_ROI_001_Edge", "RRP03 C20_ROI_001_Proliferative", 
             "RRP03 C20_ROI_001_Edge", "RRP03 C20_ROI_001_Vascular", "RRP03 C20_ROI_002_Proliferative", 
             "RRP03 C20_ROI_002_Edge", "RRP03 C20_ROI_002_Vascular", "RRP03 C20_ROI_003_Proliferative", 
             "RRP03 C20_ROI_003_Edge", "RRP03 C20_ROI_003_Vascular", "RRP08 C0_ROI_001_Proliferative", 
             "RRP08 C0_ROI_001_Edge", "RRP08 C0_ROI_001_Vascular", "RRP08 C0_ROI_002_Proliferative", 
             "RRP08 C0_ROI_002_Edge", "RRP08 C0_ROI_002_Vascular", "RRP08 C0_ROI_003_Vascular", 
             "RRP08 C0_ROI_003_Proliferative", "RRP08 C0_ROI_003_Edge", "RRP08 C0_ROI_004_Proliferative", 
             "RRP08 C0_ROI_004_Edge", "RRP08 C0_ROI_004_Vascular", "RRP08 C4_ROI_001_Vascular", 
             "RRP08 C4_ROI_001_Proliferative", "RRP08 C4_ROI_001_Edge", "RRP08 C4_ROI_003_Vascular", 
             "RRP08 C4_ROI_003_Proliferative", "RRP08 C4_ROI_003_Edge", "RRP14 C0_ROI_001_Proliferative", 
             "RRP14 C0_ROI_001_Edge", "RRP14 C0_ROI_001_Vascular", "RRP14 C0_ROI_002_Proliferative", 
             "RRP14 C0_ROI_002_Edge", "RRP14 C0_ROI_002_Vascular", "RRP14 C20_ROI_001_Proliferative", 
             "RRP14 C20_ROI_001_Edge", "RRP14 C20_ROI_001_Vascular", "RRP14 C20_ROI_002_Proliferative", 
             "RRP14 C20_ROI_002_Edge", "RRP14 C20_ROI_002_Vascular", "RRP14 C20_ROI_003_Vascular", 
             "RRP14 C20_ROI_003_Proliferative", "RRP14 C20_ROI_003_Edge", "RRP14 C20_ROI_004_Vascular", 
             "RRP14 C20_ROI_004_Proliferative", "RRP14 C20_ROI_004_Edge", "RRP16 C0_ROI_001_Vascular", 
             "RRP16 C0_ROI_001_Proliferative", "RRP16 C0_ROI_001_Edge", "RRP16 C0_ROI_002_Vascular", 
             "RRP16 C0_ROI_002_Proliferative", "RRP16 C0_ROI_002_Edge", "RRP16 C24_ROI_001_Vascular", 
             "RRP16 C24_ROI_001_Proliferative", "RRP16 C24_ROI_001_Edge", "RRP16 C24_ROI_002_Vascular", 
             "RRP16 C24_ROI_002_Proliferative", "RRP16 C24_ROI_002_Edge", "RRP16 C24_ROI_003_Vascular", 
             "RRP16 C24_ROI_003_Proliferative", "RRP16 C24_ROI_003_Edge", "RRP16 C24_ROI_004_Vascular", 
             "RRP16 C24_ROI_004_Proliferative", "RRP16 C24_ROI_004_Edge", "RRP17 C0_ROI_001_Proliferative", 
             "RRP17 C0_ROI_001_Edge", "RRP17 C0_ROI_001_Vascular", "RRP17 C0_ROI_002_Proliferative", 
             "RRP17 C0_ROI_002_Edge", "RRP17 C0_ROI_002_Vascular", "RRP17 C0_ROI_003_Vascular", 
             "RRP17 C0_ROI_003_Proliferative", "RRP17 C0_ROI_003_Edge", "RRP17 C0_ROI_004_Vascular", 
             "RRP17 C0_ROI_004_Proliferative", "RRP17 C0_ROI_004_Edge", "RRP17 C12_ROI_001_Edge", 
             "RRP17 C12_ROI_001_Proliferative", "RRP17 C12_ROI_001_Vascular", "RRP17 C12_ROI_002_Vascular", 
             "RRP17 C12_ROI_002_Proliferative", "RRP17 C12_ROI_002_Edge", "RRP17 C12_ROI_003_Vascular", 
             "RRP17 C12_ROI_003_Proliferative", "RRP17 C12_ROI_003_Edge", "RRP17 C12_ROI_004_Vascular", 
             "RRP17 C12_ROI_004_Proliferative", "RRP17 C12_ROI_004_Edge")


regionlevels=c("Vascular Core", "Lesional")

caselevels=c("RRP03", "RRP08", "RRP14", "RRP16", "RRP17")

timegrouplevels=c("Pre-Tx", "Post-Tx")

responder = c("RRP03","RRP14","RRP17")

## Read csv into csv_raw =========
tcells <- read_xlsx('HALO_areaquant_tcellpheno_R_round2.xlsx')

tcellsdf <- as.data.frame(tcells)

ruthareas <- tcellsdf$`Ru Area`
tareas <- tcellsdf$`CD3+CD8_CD3+CD4+`
phenoareas <- tcellsdf[8:ncol(tcellsdf)]

densities <- phenoareas/ruthareas
densities$sample_id <- tcellsdf$sample_id
write.csv(densities, 'tcell_densities_round2.csv')

tcellproportion <- (phenoareas/tareas)*100
tcellproportion[is.na(tcellproportion)] <- 0
tcellproportion$sample_id <- tcellsdf$sample_id
write.csv(tcellproportion, 'tcell_proportion_round2.csv')

abscount <- phenoareas
abscount$sample_id <- tcellsdf$sample_id

####Abundance plots======

ggdf <- melt(data.frame(densities, check.names = FALSE), id.var = 'sample_id', value.name = "densities")

ggdf$sample_id <- factor(ggdf$sample_id, levels=samplevels)
ggdf$region <- factor(tcells$Region[match(ggdf$sample_id,tcells$sample_id)], levels=regionlevels)
ggdf$case <- factor(tcells$case[match(ggdf$sample_id,tcells$sample_id)], levels=caselevels)
ggdf$timegroup <- factor(tcells$timegroup[match(ggdf$sample_id,tcells$sample_id)], levels=timegrouplevels)
ggdf$response <- "NR"; ggdf$response[ggdf$case %in% responder] <- "R"

ggdfsubset <- ggdf[ggdf$timegroup=="Post-Tx",]
ggdfsubset2 <- ggdfsubset[ggdfsubset$region=="Vascular Core",]

ggplot(ggdfsubset2, aes(x=response, y=densities, color=timegroup))+geom_boxplot(outliers = F)+geom_jitter(width=0, height = 0)+facet_wrap(~variable, scales = "free")


ggdfp <- melt(data.frame(tcellproportion, check.names = FALSE), id.var = 'sample_id', value.name = "proportion")

ggdfp$sample_id <- factor(ggdfp$sample_id, levels=samplevels)
ggdfp$region <- factor(tcells$Region[match(ggdfp$sample_id,tcells$sample_id)], levels=regionlevels)
ggdfp$case <- factor(tcells$case[match(ggdfp$sample_id,tcells$sample_id)], levels=caselevels)
ggdfp$timegroup <- factor(tcells$timegroup[match(ggdfp$sample_id,tcells$sample_id)], levels=timegrouplevels)
ggdfp$response <- "NR"; ggdfp$response[ggdfp$case %in% responder] <- "R"

ggdfsubset <- ggdfp
ggdfsubset <- ggdfp[ggdfp$timegroup=="Post-Tx",]
ggdfsubset2 <- ggdfsubset[ggdfsubset$region=="Vascular Core",]

ggplot(ggdfsubset2, aes(x=response, y=proportion, color=timegroup))+
  geom_boxplot(outliers = F)+
  geom_jitter(width=0.2, height = 0)+
  facet_wrap(~variable, scales = "free")
dev.off()

ggdfa <- melt(data.frame(abscount, check.names = FALSE), id.var = 'sample_id', value.name = "counts")

ggdfa$sample_id <- factor(ggdfa$sample_id, levels=samplevels)
ggdfa$region <- factor(tcells$Region[match(ggdfa$sample_id,tcells$sample_id)], levels=regionlevels)
ggdfa$case <- factor(tcells$case[match(ggdfa$sample_id,tcells$sample_id)], levels=caselevels)
ggdfa$timegroup <- factor(tcells$timegroup[match(ggdfa$sample_id,tcells$sample_id)], levels=timegrouplevels)


#plot density box plots
#% CELLS
ggp2<-ggplot(ggdf[ggdf$case=="RRP17",],aes(x=timegroup,y=densities,fill=region))+
  geom_boxplot(outlier.shape=NA, lwd=0.75)+
  #geom_jitter(height=0)+
  scale_shape_manual(values=c(1:10,1:18,1:8))+
  facet_wrap(~variable,ncol=4,scales="free")+
  ylab("Density (Phenotype Area / Tissue Area)")+
  ggtitle("RRP17 T Phenotype Densities over Tissue Area")
  theme(axis.text.x = element_text(),
        axis.text.y = element_text(size=10, color="black"),
        axis.title.x = element_blank(),
        axis.line.x = element_line(size=0.25, color="black"),
        axis.line.y = element_line(size=0.25, color="black"),
        axis.ticks.x = element_blank(),
        axis.title.y = element_text(size=12, color="black"),
        strip.background = element_rect(fill=NA),
        strip.text = element_text(size=0.5, color="black"),
        panel.background = element_rect(fill="white"),
        legend.title = element_text("Region"),
        legend.key.size = unit(8,'lines'),
        legend.text = element_text(size=12),
        legend.key = element_rect(fill="white"),
        strip.text.x = element_text(size = 9)
  )
pdf('Density_tcellpheno_RRP17_revised.pdf',width=14,height=12)
ggp2

dev.off()

#plot proportion box plots
#% CELLS
ggp2<-ggplot(ggdfp[ggdfp$case=="RRP17",],aes(x=timegroup,y=proportion,fill=region))+
  geom_boxplot(outlier.shape=NA, lwd=0.75)+
  #geom_jitter(height=0)+
  scale_shape_manual(values=c(1:10,1:18,1:8))+
  facet_wrap(~variable,ncol=4,scales="free")+
  ylab("Proportion % (T cell Phenotype Area / Total T cells Area)")+
  ggtitle("RRP17 T Phenotype Proportion Over Total T Cells (CD3+CD4+ & CD3+CD8+)")
theme(axis.text.x = element_text(),
      axis.text.y = element_text(size=10, color="black"),
      axis.title.x = element_blank(),
      axis.line.x = element_line(size=0.25, color="black"),
      axis.line.y = element_line(size=0.25, color="black"),
      axis.ticks.x = element_blank(),
      axis.title.y = element_text(size=12, color="black"),
      strip.background = element_rect(fill=NA),
      strip.text = element_text(size=0.5, color="black"),
      panel.background = element_rect(fill="white"),
      legend.title = element_blank(),
      legend.key.size = unit(8,'lines'),
      legend.text = element_text(size=12),
      legend.key = element_rect(fill="white"),
      strip.text.x = element_text(size = 11)
)
pdf('Prop_tcellpheno_total_RRP17_round2.pdf',width=14,height=12)
ggp2

dev.off()


#plot area box plots
#% CELLS
ggp2<-ggplot(ggdfa[ggdfa$case=="RRP03",],aes(x=timegroup,y=counts,fill=region))+
  geom_boxplot(outlier.shape=NA, lwd=0.75)+
  #geom_jitter(height=0)+
  scale_shape_manual(values=c(1:10,1:18,1:8))+
  facet_wrap(~variable,ncol=4,scales="free")+
  ylab("Absolute Area")+
  ggtitle("RRP03 T Phenotype Area")
theme(axis.text.x = element_text(),
      axis.text.y = element_text(size=10, color="black"),
      axis.title.x = element_blank(),
      axis.line.x = element_line(size=0.25, color="black"),
      axis.line.y = element_line(size=0.25, color="black"),
      axis.ticks.x = element_blank(),
      axis.title.y = element_text(size=12, color="black"),
      strip.background = element_rect(fill=NA),
      strip.text = element_text(size=0.5, color="black"),
      panel.background = element_rect(fill="white"),
      legend.title = element_blank(),
      legend.key.size = unit(8,'lines'),
      legend.text = element_text(size=12),
      legend.key = element_rect(fill="white"),
      strip.text.x = element_text(size = 11)
)
pdf('Counts_tcellpheno_RRP03.pdf',width=14,height=12)
ggp2

dev.off()

#proportion of phenotypes to tregs
tregareas <- tcellsdf$`CD3+CD4+FOXP3+`
tregproportion <- (phenoareas/tregareas)
tregproportion <- tregproportion[,-13]
is.na(tregproportion)<-sapply(tregproportion, is.infinite)
tregproportion[is.na(tregproportion)] <- 0
tregproportion$sample_id <- tcellsdf$sample_id
write.csv(tregproportion, 'treg_proportion.csv')

#for NaN entries
tregareas <- tcellsdf$`CD3+CD4+FOXP3+`
tregproportion <- (phenoareas/tregareas)
tregprop <- tibble(tregproportion)
tregprop <- tregprop %>% mutate_all(~replace(., is.nan(.), 0))
tregprop <- tregprop %>% mutate_all(~replace(., is.infinite(.), 0))
tregprop$sample_id <- tcellsdf$sample_id
write.csv(tregproportion, 'treg_proportionround2.csv')

ggdftreg <- melt(data.frame(tregprop, check.names = FALSE), id.var = 'sample_id', value.name = "proportion")

ggdftreg$sample_id <- factor(ggdftreg$sample_id, levels=samplevels)
ggdftreg$region <- factor(tcells$Region[match(ggdftreg$sample_id,tcells$sample_id)], levels=regionlevels)
ggdftreg$case <- factor(tcells$case[match(ggdftreg$sample_id,tcells$sample_id)], levels=caselevels)
ggdftreg$timegroup <- factor(tcells$timegroup[match(ggdftreg$sample_id,tcells$sample_id)], levels=timegrouplevels)

lpdata <- ggdftreg %>% group_by(case, timegroup, region, variable) %>% summarize_at(vars(proportion), funs(mean))

var <- c(unique(lpdata$variable))

pdf('lineplot_treg_revised.pdf',width=10,height=6)
for (i in 1:length(var)){
  
lpdatavar <- lpdata[lpdata$variable==var[i],]

lp <- ggplot(data=lpdatavar, aes(x=region, y = proportion, group = timegroup, colour = timegroup)) +
  geom_line(size = 0.75)+
  geom_point(size = 2) +
  facet_wrap(~ case, scales = "free") +
  labs(
    x = "Region",
    y = "Ratio (T Phenotype Area / Treg Area)",
    title = paste(var[i], "Area over Treg Area", sep=' '),
    group = "Case")+
  scale_y_sqrt()+
  #theme_bw() +
  theme(
    plot.title = element_text(face = "bold", size = 18, colour = "black"),
    axis.ticks = element_line(colour = "grey70", size = 0.2),
    panel.grid.major = element_line(colour = "grey70", size = 0.2),
    panel.grid.minor = element_blank(),
    strip.background = element_blank(), #element_rect(fill = "black", color = "black", size = 1),
    strip.text = element_text(face = "bold", size = 12,color = "black"),
    strip.text.x.bottom = element_text(angle=45),
    legend.background = element_rect(fill = "white", colour = "white")
  )
 print(lp)
 }
dev.off()


#vascular/proliferative t cell ratio
vasc_prolif_pheno <- phenoareas
vasc_prolif_pheno$sample_id <- tcellsdf$sample_id


ggdfvp <- melt(data.frame(vasc_prolif_pheno, check.names = FALSE), id.var = 'sample_id', value.name = "phenos")

ggdfvp$sample_id <- factor(ggdfvp$sample_id, levels=samplevels)
ggdfvp$region <- factor(tcells$Region[match(ggdfvp$sample_id,tcells$sample_id)], levels=regionlevels)
ggdfvp$case <- factor(tcells$case[match(ggdfvp$sample_id,tcells$sample_id)], levels=caselevels)
ggdfvp$timegroup <- factor(tcells$timegroup[match(ggdfvp$sample_id,tcells$sample_id)], levels=timegrouplevels)

tcells_vasc <- ggdfvp %>% filter(region=="Vascular Core") %>% group_by(case, timegroup, region, variable) %>% summarize_at(vars(phenos), funs(mean)) %>% mutate(case_tp = paste(case, timegroup, variable, sep='_'))
tcells_prolif <- ggdfvp %>% filter(region=="Lesional") %>% group_by(case, timegroup, region, variable) %>% summarize_at(vars(phenos), funs(mean)) %>%  mutate(case_tp = paste(case, timegroup, variable, sep='_'))

tcells_vasc_prolif <- merge(tcells_prolif, tcells_vasc, by = c("case", "timegroup", "variable"), all = F)
colnames(tcells_vasc_prolif) <- c("case", "timegroup", "variable", "region1", "phenos.les", "case_tp_les","region2","phenos.vasc","case_tp_vasc")
tcells_vasc_prolif <- tcells_vasc_prolif %>% mutate(prolif_vasc = phenos.les/phenos.vasc)
is.na(tcells_vasc_prolif)<-sapply(tcells_vasc_prolif, is.infinite)
tcells_vasc_prolif[is.na(tcells_vasc_prolif)] <- 0

write.csv(tcells_vasc, "tcells_vasc.csv")

matched_pv <- tcells_vasc_prolif %>% filter(!case == "RRP03")
lp_pv <- ggplot (data=matched_pv, aes(x=timegroup, y = prolif_vasc, group = case, colour = case)) +
  geom_line(size = 0.75)+
  geom_point(size = 2) +
  facet_wrap(~ variable, ncol=4, scales = "free") +
  labs(
      x = "Timegroup",
      y = "Ratio (Phenotype in Lesional / Phenotype in Vascular Core)",
      title = "T Cell Phenotypes in Lesional / Vascular Core",
      group = "Case")+
  #scale_color_manual(name = "Case", values = colorassigned2)+
  scale_y_sqrt()+ 
  theme_bw() +
  theme(
    plot.title = element_text(face = "bold", size = 18, colour = "black"),
    axis.ticks = element_line(colour = "grey70", size = 0.2),
    panel.grid.major = element_line(colour = "grey70", size = 0.2),
    panel.grid.minor = element_blank(),
    strip.background = element_blank(), #element_rect(fill = "black", color = "black", size = 1),
    strip.text = element_text(face = "bold", size = 8,color = "black"),
    legend.background = element_rect(fill = "white", colour = "white")
  )

pdf('lineplot_prolif_vasc_round2_revised.pdf',width=11,height=8.5);lp_pv;
dev.off()

