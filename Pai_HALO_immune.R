rm(list = ls())

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
work<-getwd()


require(scales);require(readxl);require(plyr);require(dplyr);require(DataEditR); 
require(Rphenograph);require(Hmisc); require(ComplexHeatmap); require(pals); require(matrixStats);
require(reshape2); require(ggplot2); require(ggpubr)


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

## Read csv into csv_raw =========
immune <- read_xlsx('HALO_areaquant_immunepheno_R_round2.xlsx')
immunedf <- as.data.frame(immune)

ruthareas <- immunedf$`Ru Area`
phenoareas <- immunedf[7:ncol(immunedf)]

densities <- phenoareas/ruthareas
densities$sample_id <- immunedf$sample_id
write.csv(densities, 'immune_densities.csv')
####Abundance plots======

ggdf <- melt(data.frame(densities, check.names = FALSE), id.var = 'sample_id', value.name = "densities")

ggdf$sample_id <- factor(ggdf$sample_id, levels=samplevels)
ggdf$region <- factor(immunedf$Region[match(ggdf$sample_id,immunedf$sample_id)], levels=regionlevels)
ggdf$case <- factor(immunedf$case[match(ggdf$sample_id,immunedf$sample_id)], levels=caselevels)
ggdf$timegroup <- factor(immunedf$timegroup[match(ggdf$sample_id,immunedf$sample_id)], levels=timegrouplevels)


#plot box plots
#% CELLS
ggp2<-ggplot(ggdf[ggdf$case=="RRP17",],aes(x=timegroup,y=densities,fill=region))+
  geom_boxplot(outlier.shape=NA, lwd=0.75)+
  #geom_jitter(height=0)+
  scale_shape_manual(values=c(1:10,1:18,1:8))+
  facet_wrap(~variable,ncol=4,scales="free")+
  ylab("Density (Phenotype Area / Tissue Area)")+
  ggtitle("RRP17 Immune Phenotype Densities over Tissue Area")
  theme(axis.text.x = element_text(),
        axis.text.y = element_text(size=10, color="black"),
        axis.title.x = element_blank(),
        axis.line.x = element_line(size=0.25, color="black"),
        axis.line.y = element_line(size=0.25, color="black"),
        axis.ticks.x = element_blank(),
        axis.title.y = element_text(size=12, color="black"),
        strip.background = element_rect(fill=NA),
        strip.text = element_text(size=1.5, color="black"),
        panel.background = element_rect(fill="white"),
        legend.title = element_blank(),
        legend.key.size = unit(8,'lines'),
        legend.text = element_text(size=12),
        legend.key = element_rect(fill="white"),
        strip.text.x = element_text(size = 13)
  )
pdf('Density_immunepheno_RRP17_revised.pdf',width=11,height=5.5)
ggp2

dev.off()


#line plot
immune_pheno <- phenoareas
immune_pheno$sample_id <- immunedf$sample_id


ggdfip <- melt(data.frame(immune_pheno, check.names = FALSE), id.var = 'sample_id', value.name = "phenos")

ggdfip$sample_id <- factor(ggdfip$sample_id, levels=samplevels)
ggdfip$region <- factor(immune$Region[match(ggdfip$sample_id,immune$sample_id)], levels=regionlevels)
ggdfip$case <- factor(immune$case[match(ggdfip$sample_id,immune$sample_id)], levels=caselevels)
ggdfip$timegroup <- factor(immune$timegroup[match(ggdfip$sample_id,immune$sample_id)], levels=timegrouplevels)

immune_vasc <- ggdfip %>% filter(region=="Vascular Core") %>% group_by(case, timegroup, region, variable) %>% summarize_at(vars(phenos), funs(mean)) %>% mutate(case_tp = paste(case, timegroup, variable, sep='_'))
immune_les <- ggdfip %>% filter(region=="Lesional") %>% group_by(case, timegroup, region, variable) %>% summarize_at(vars(phenos), funs(mean)) %>%  mutate(case_tp = paste(case, timegroup, variable, sep='_'))

immune_vasc_les <- merge(immune_vasc, immune_les, by = c("case", "timegroup", "variable"), all = F)
colnames(immune_vasc_les) <- c("case", "timegroup", "variable", "region1", "phenos.vasc", "case_tp_vasc","region2","phenos.les","case_tp_les")
immune_vasc_les <- immune_vasc_les %>% mutate(prolif_vasc = phenos.les/phenos.vasc)
is.na(immune_vasc_les)<-sapply(immune_vasc_les, is.infinite)
immune_vasc_les[is.na(immune_vasc_les)] <- 0

matched_pv <- immune_vasc_les %>% filter(!case == "RRP03")
lp_pv <- ggplot (data=matched_pv, aes(x=timegroup, y = prolif_vasc, group = case, colour = case)) +
  geom_line(size = 0.75)+
  geom_point(size = 2) +
  facet_wrap(~ variable, ncol=4, scales = "free") +
  labs(
    x = "Timegroup",
    y = "Ratio (Phenotype in Lesional / Phenotype in Vascular Core)",
    title = "Immune Phenotypes in Lesional / Vascular Core",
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
    legend.background = element_rect(fill = "white", colour = "white"),
    axis.title.y = element_text(size = 7)
  )

pdf('lineplot_immune_vascles_round2.pdf',width=10,height=3.5);lp_pv;
dev.off()

