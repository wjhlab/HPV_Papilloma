rm(list = ls())

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
work<-getwd()

require(scales);require(readxl);require(plyr);require(dplyr);require(DataEditR); 
require(Rphenograph);require(Hmisc); require(ComplexHeatmap); require(pals); require(matrixStats);
require(reshape2); require(ggplot2); require(tidyverse); require(corrplot)
require(ggpubr); require(stringr)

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


##### T cells ====

tcells <- read_xlsx('HALO_areaquant_tcellpheno_R_round2.xlsx') #revised output from HALO
tcells1 <- read_xlsx('HALO_areaquant_tcellpheno_R.xlsx') #original output from HALO (contains additional major cell types)
tcellsdf <- as.data.frame(tcells)
tcells1df <- as.data.frame(tcells1)

ruthareas_T <- tcellsdf$`Ru Area`
tareas <- tcellsdf$`CD3+CD8_CD3+CD4+`
phenoareas_T <- tcellsdf[7:ncol(tcellsdf)]
colnames(tcells1df)
phenoareas_T1 <- tcells1df[c(8,9,10,11,18,19)]
phenoareas_T <- cbind(phenoareas_T,phenoareas_T1)

densities_T <- phenoareas_T/ruthareas_T
densities_T$sample_id <- tcellsdf$sample_id
write.csv(densities_T, 'tcell_densities_round2.csv')

### T cell density plots======

ggdf_T <- melt(data.frame(densities_T, check.names = FALSE), id.var = 'sample_id', value.name = "densities")

ggdf_T$sample_id <- factor(ggdf_T$sample_id, levels=samplevels)
ggdf_T$region <- factor(tcells$Region[match(ggdf_T$sample_id,tcells$sample_id)], levels=regionlevels)
ggdf_T$case <- factor(tcells$case[match(ggdf_T$sample_id,tcells$sample_id)], levels=caselevels)
ggdf_T$timegroup <- factor(tcells$timegroup[match(ggdf_T$sample_id,tcells$sample_id)], levels=timegrouplevels)
ggdf_T$response <- "NR"; ggdf_T$response[ggdf_T$case %in% responder] <- "R"

ggdfsubset <- ggdf_T[ggdf_T$timegroup=="Pre-Tx",]
ggdfsubset2 <- ggdfsubset[ggdfsubset$region=="Vascular Core",]
ggp_T_pre_vasc <- ggplot(ggdfsubset2, aes(x=response, y=densities, fill=response))+
  ggtitle('Pre-Tx Densities in the Vascular Core')+
  geom_boxplot(outliers = F, linewidth=0.25)+
  geom_jitter(width=0, height = 0, size=1)+
  facet_wrap(~variable, scales = "free", ncol=4, labeller = labeller(variable=label_wrap_gen(width=7)))+
  theme(axis.text.x = element_blank(),
        axis.text.y = element_text(size=10, color="black"),
        axis.title.x = element_blank(),
        axis.line.x = element_line(linewidth=0.25, color="black"),
        axis.line.y = element_line(linewidth=0.25, color="black"),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line(linewidth=0.25, color="black"),
        axis.title.y = element_text(size=12, color="black"),
        strip.background = element_rect(fill=NA),
        panel.background = element_rect(fill="white"),
        legend.title = element_blank(),
        legend.key.size = unit(2,'lines'),
        legend.text = element_text(size=8),
        legend.key = element_rect(fill="white"),
        strip.text.x = element_text(size = 5))+
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)))+
  stat_compare_means(aes(label = ifelse(..p.signif.. == "", "", paste0(..p.format.., " ", ..p.signif..))),
                     label.x = 1.4,
                     size = 2,         # Increase size of the p-value labels
                     color = "black",  # Change color of the p-value labels
                     hide.ns = TRUE)    # Hide non-significant results ("ns")

ggdfsubset <- ggdf_T[ggdf_T$timegroup=="Post-Tx",]
ggdfsubset2 <- ggdfsubset[ggdfsubset$region=="Vascular Core",]
ggp_T_post_vasc <- ggplot(ggdfsubset2, aes(x=response, y=densities, fill=response))+
  ggtitle('Post-Tx Densities in the Vascular Core')+
  geom_boxplot(outliers = F, linewidth=0.25)+
  geom_jitter(width=0, height = 0, size=1)+
  facet_wrap(~variable, scales = "free", ncol=4, labeller = labeller(variable=label_wrap_gen(width=7)))+
  theme(axis.text.x = element_blank(),
        axis.text.y = element_text(size=10, color="black"),
        axis.title.x = element_blank(),
        axis.line.x = element_line(linewidth=0.25, color="black"),
        axis.line.y = element_line(linewidth=0.25, color="black"),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line(linewidth=0.25, color="black"),
        axis.title.y = element_text(size=12, color="black"),
        strip.background = element_rect(fill=NA),
        panel.background = element_rect(fill="white"),
        legend.title = element_blank(),
        legend.key.size = unit(2,'lines'),
        legend.text = element_text(size=8),
        legend.key = element_rect(fill="white"),
        strip.text.x = element_text(size = 5))+
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)))+
  stat_compare_means(aes(label = ifelse(..p.signif.. == "", "", paste0(..p.format.., " ", ..p.signif..))),
                     label.x = 1.4,
                     size = 2,         # Increase size of the p-value labels
                     color = "black",  # Change color of the p-value labels
                     hide.ns = TRUE)    # Hide non-significant results ("ns")

ggdfsubset <- ggdf_T[ggdf_T$timegroup=="Pre-Tx",]
ggdfsubset2 <- ggdfsubset[ggdfsubset$region=="Lesional",]
ggp_T_pre_les <- ggplot(ggdfsubset2, aes(x=response, y=densities, fill=response))+
  ggtitle('Pre-Tx Densities in the Lesional Area')+
  geom_boxplot(outliers = F, linewidth=0.25)+
  geom_jitter(width=0, height = 0, size=1)+
  facet_wrap(~variable, scales = "free", ncol=4, labeller = labeller(variable=label_wrap_gen(width=7)))+
  theme(axis.text.x = element_blank(),
        axis.text.y = element_text(size=10, color="black"),
        axis.title.x = element_blank(),
        axis.line.x = element_line(linewidth=0.25, color="black"),
        axis.line.y = element_line(linewidth=0.25, color="black"),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line(linewidth=0.25, color="black"),
        axis.title.y = element_text(size=12, color="black"),
        strip.background = element_rect(fill=NA),
        panel.background = element_rect(fill="white"),
        legend.title = element_blank(),
        legend.key.size = unit(2,'lines'),
        legend.text = element_text(size=8),
        legend.key = element_rect(fill="white"),
        strip.text.x = element_text(size = 5))+
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)))+
  stat_compare_means(aes(label = ifelse(..p.signif.. == "", "", paste0(..p.format.., " ", ..p.signif..))),
                     label.x = 1.4,
                     size = 2,         # Increase size of the p-value labels
                     color = "black",  # Change color of the p-value labels
                     hide.ns = TRUE)    # Hide non-significant results ("ns")

ggdfsubset <- ggdf_T[ggdf_T$timegroup=="Post-Tx",]
ggdfsubset2 <- ggdfsubset[ggdfsubset$region=="Lesional",]
ggp_T_post_les <- ggplot(ggdfsubset2, aes(x=response, y=densities, fill=response))+
  ggtitle('Post-Tx Densities in the Lesional Area')+
  geom_boxplot(outliers = F, linewidth=0.25)+
  geom_jitter(width=0, height = 0, size=1)+
  facet_wrap(~variable, scales = "free", ncol=4, labeller = labeller(variable=label_wrap_gen(width=7)))+
  theme(axis.text.x = element_blank(),
        axis.text.y = element_text(size=10, color="black"),
        axis.title.x = element_blank(),
        axis.line.x = element_line(linewidth=0.25, color="black"),
        axis.line.y = element_line(linewidth=0.25, color="black"),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line(linewidth=0.25, color="black"),
        axis.title.y = element_text(size=12, color="black"),
        strip.background = element_rect(fill=NA),
        panel.background = element_rect(fill="white"),
        legend.title = element_blank(),
        legend.key.size = unit(2,'lines'),
        legend.text = element_text(size=8),
        legend.key = element_rect(fill="white"),
        strip.text.x = element_text(size = 5))+
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)))+
  stat_compare_means(aes(label = ifelse(..p.signif.. == "", "", paste0(..p.format.., " ", ..p.signif..))),
                     label.x = 1.4,
                     size = 2,         # Increase size of the p-value labels
                     color = "black",  # Change color of the p-value labels
                     hide.ns = TRUE)    # Hide non-significant results ("ns")

ggdfsubset <- ggdf_T
ggdfsubset2 <- ggdfsubset[ggdfsubset$region=="Vascular Core",]
ggp_T_time_vasc <- ggplot(ggdfsubset2, aes(x=timegroup, y=densities, fill=timegroup))+
  ggtitle('Densities in the Vascular Core')+
  geom_boxplot(outliers = F, linewidth=0.25)+
  geom_jitter(width=0, height = 0, size=1)+
  facet_wrap(~variable, scales = "free", ncol=4, labeller = labeller(variable=label_wrap_gen(width=7)))+
  theme(axis.text.x = element_blank(),
        axis.text.y = element_text(size=10, color="black"),
        axis.title.x = element_blank(),
        axis.line.x = element_line(linewidth=0.25, color="black"),
        axis.line.y = element_line(linewidth=0.25, color="black"),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line(linewidth=0.25, color="black"),
        axis.title.y = element_text(size=12, color="black"),
        strip.background = element_rect(fill=NA),
        panel.background = element_rect(fill="white"),
        legend.title = element_blank(),
        legend.key.size = unit(2,'lines'),
        legend.text = element_text(size=8),
        legend.key = element_rect(fill="white"),
        strip.text.x = element_text(size = 5))+
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)),
                     transform = "sqrt")+
  stat_compare_means(aes(label = ifelse(..p.signif.. == "", "", paste0(..p.format.., " ", ..p.signif..))),
                     label.x = 1.4,
                     size = 2,         # Increase size of the p-value labels
                     color = "black",  # Change color of the p-value labels
                     hide.ns = TRUE)

ggdfsubset <- ggdf_T
ggdfsubset2 <- ggdfsubset[ggdfsubset$region=="Lesional",]
ggp_T_time_les <- ggplot(ggdfsubset2, aes(x=timegroup, y=densities, fill=timegroup))+
  ggtitle('Densities in the Lesional Area')+
  geom_boxplot(outliers = F, linewidth=0.25)+
  geom_jitter(width=0, height = 0, size=1)+
  facet_wrap(~variable, scales = "free", ncol=4, labeller = labeller(variable=label_wrap_gen(width=7)))+
  theme(axis.text.x = element_blank(),
        axis.text.y = element_text(size=10, color="black"),
        axis.title.x = element_blank(),
        axis.line.x = element_line(linewidth=0.25, color="black"),
        axis.line.y = element_line(linewidth=0.25, color="black"),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line(linewidth=0.25, color="black"),
        axis.title.y = element_text(size=12, color="black"),
        strip.background = element_rect(fill=NA),
        panel.background = element_rect(fill="white"),
        legend.title = element_blank(),
        legend.key.size = unit(2,'lines'),
        legend.text = element_text(size=8),
        legend.key = element_rect(fill="white"),
        strip.text.x = element_text(size = 5))+
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)),
                     transform = "sqrt")+
  stat_compare_means(aes(label = ifelse(..p.signif.. == "", "", paste0(..p.format.., " ", ..p.signif..))),
                     label.x = 1.4,
                     size = 2,         # Increase size of the p-value labels
                     color = "black",  # Change color of the p-value labels
                     hide.ns = TRUE)

pdf('Densities_Tcells.pdf',width=6.75,height=8.5)
ggp_T_pre_vasc
ggp_T_post_vasc
ggp_T_pre_les
ggp_T_post_les
ggp_T_time_vasc
ggp_T_time_les
dev.off()

#Densities 
tcell_time_densities <- ggdfsubset %>%
                          group_by(timegroup) %>%
                          summarise(total_tcell_density = sum(densities, na.rm = TRUE))

print(tcell_time_densities)

tsubcell_time_densities <- ggdfsubset %>%
                              group_by(variable, timegroup) %>%
                              summarise(total_density = sum(densities, na.rm = TRUE)) %>%
                              arrange(variable, timegroup)

print(tsubcell_time_densities)

tsubcell_reg_densities <- ggdfsubset %>%
                                  group_by(variable, region) %>%
                                  summarise(total_density = sum(densities, na.rm = TRUE)) %>%
                                  arrange(variable, region)

print(tsubcell_reg_densities)

tcell_res_densities <- ggdfsubset %>%
  group_by(response) %>%
  summarise(total_density = sum(densities, na.rm = TRUE))

print(tcell_res_densities)
  
### T cell composition stacked bar plots ====

tcellproportion <- (phenoareas_T/tareas)*100
tcellproportion[is.na(tcellproportion)] <- 0
tcellproportion$sample_id <- tcellsdf$sample_id
write.csv(tcellproportion, 'tcell_proportion_round2.csv')

ggdf_Tp <- melt(data.frame(tcellproportion, check.names = FALSE), id.var = 'sample_id', value.name = "proportion")

ggdf_Tp$sample_id <- factor(ggdf_Tp$sample_id, levels=samplevels)
ggdf_Tp$region <- factor(tcells$Region[match(ggdf_Tp$sample_id,tcells$sample_id)], levels=regionlevels)
ggdf_Tp$case <- factor(tcells$case[match(ggdf_Tp$sample_id,tcells$sample_id)], levels=caselevels)
ggdf_Tp$timegroup <- factor(tcells$timegroup[match(ggdf_Tp$sample_id,tcells$sample_id)], levels=timegrouplevels)
ggdf_Tp$response <- "NR"; ggdf_Tp$response[ggdf_Tp$case %in% responder] <- "R"

listofclusterstostack <- c("CD3+CD8+PD1+",
                           "CD3+CD8+TOX+",
                           "CD3+CD8+Ki67+",
                           "Stem-like CD8+ Tc (TIM3-CD45RA-)",
                           "Terminally differentiated CD8+ Tc",
                           "Tissue Resident MemTc (Ki-67+)",
                           "Tissue Resident MemTc (Ki-67-)",
                           "CD4+Foxp3-Ki67+GZMB-",
                           "CD4+Foxp3+Ki67+GZMB-",
                           "CD4+Foxp3+Ki67+GZMB+")
lengthcluster <- length(listofclusterstostack)

ggdfsubset2 <- ggdf_Tp
ggdfsubset2 <- ggdfsubset2[ggdfsubset2$variable %in% listofclusterstostack,]
ggdfsubset2$variable <- factor(ggdfsubset2$variable, levels = listofclusterstostack)
ggdfsubset2$proportion[!is.finite(ggdfsubset2$proportion)]<-NA
tcellcomposition <- ggdfsubset2 %>% 
  group_by(timegroup, region, response, variable) %>% 
  summarise_at(vars(proportion),funs(sum), na.rm=T)
write.csv(tcellcomposition,'tcellcomposition_summary.csv')
tcellcomposition2 <- ggdfsubset2 %>% 
  group_by(timegroup, region, variable) %>% 
  summarise_at(vars(proportion),funs(sum), na.rm=T)
write.csv(tcellcomposition2,'tcellcomposition_summary2.csv')

ggpbars<-ggplot(ggdfsubset2, aes(x=response, y=proportion, fill=variable))+
  facet_grid(cols=vars(timegroup),rows=vars(region))+
  geom_bar(stat="identity", position="fill")+
  scale_fill_manual(values=brewer.spectral(lengthcluster))+
  theme(axis.text = element_text(size=10, color="black"),
        axis.ticks = element_line(linewidth = 0.25, color="black"),
        axis.line = element_line(linewidth = 0.25, color="black"),
        panel.background = element_rect(fill="white"),
        panel.border = element_rect(color="black", fill=NA),
        strip.background = element_rect(fill="gray"),
        legend.title = element_blank(),
        legend.key.size = unit(1,'lines'))
ggpbars2<-ggplot(ggdfsubset2, aes(x=timegroup, y=proportion, fill=variable))+
  facet_grid(~region)+
  geom_bar(stat="identity", position="fill")+
  scale_fill_manual(values=brewer.spectral(lengthcluster))+
  theme(axis.text.y = element_text(size=8, color="black"),
        axis.text.x = element_text(size=8, color="black",angle=45, vjust=0.5, hjust=0.5),
        axis.ticks = element_line(linewidth = 0.25, color="black"),
        axis.line = element_line(linewidth = 0.25, color=NA),
        panel.background = element_rect(fill="white"),
        panel.border = element_rect(color="black", fill=NA),
        strip.background = element_rect(fill="white"),
        strip.text = element_text(size=7, color="black"),
        legend.title = element_blank(),
        legend.key.size = unit(1,'lines'))

pdf("Density_Tcellprops.pdf",width=4.75, height=4)
ggpbars
ggpbars2
dev.off()

#chi-squared test to compare distribution

tcc_vc<-tcellcomposition2[tcellcomposition2$region=="Vascular Core",]
tcc_vc1<-tcc_vc[tcc_vc$timegroup=="Pre-Tx",]$proportion
tcc_vc2<-tcc_vc[tcc_vc$timegroup=="Post-Tx",]$proportion
res1<-chisq.test(data.frame(tcc_vc1,tcc_vc2))

tcc_les<-tcellcomposition2[tcellcomposition2$region=="Lesional",]
tcc_les1<-tcc_les[tcc_les$timegroup=="Pre-Tx",]$proportion
tcc_les2<-tcc_les[tcc_les$timegroup=="Post-Tx",]$proportion
res2<-chisq.test(data.frame(tcc_les1,tcc_les2))

res<-data.frame(
  region=c("Vascular Core", "Lesional"),
  pvalues=c(res1$p.value, res2$p.value)
)

write.csv(res,"Density_Tcellprops_chisqtest.csv")

### T cell proportion plots ====

ggdfsubset <- ggdf_Tp[ggdf_Tp$timegroup=="Pre-Tx",]
ggdfsubset2 <- ggdfsubset[ggdfsubset$region=="Vascular Core",]
ggp_T_pre_vasc <- ggplot(ggdfsubset2, aes(x=response, y=proportion, fill=response))+
  ggtitle('Pre-Tx Proportions (within T cell compartment) in the Vascular Core')+
  geom_boxplot(outliers = F, linewidth=0.25)+
  geom_jitter(width=0, height = 0, size=1)+
  facet_wrap(~variable, scales = "free", labeller = labeller(variable=label_wrap_gen(width=7)))+
  theme(axis.text.x = element_blank(),
        axis.text.y = element_text(size=10, color="black"),
        axis.title.x = element_blank(),
        axis.line.x = element_line(linewidth=0.25, color="black"),
        axis.line.y = element_line(linewidth=0.25, color="black"),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line(linewidth=0.25, color="black"),
        axis.title.y = element_text(size=12, color="black"),
        strip.background = element_rect(fill=NA),
        panel.background = element_rect(fill="white"),
        legend.title = element_blank(),
        legend.key.size = unit(2,'lines'),
        legend.text = element_text(size=8),
        legend.key = element_rect(fill="white"),
        strip.text.x = element_text(size = 5))+
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)))+
  stat_compare_means(aes(label = ifelse(..p.signif.. == "", "", paste0(..p.format.., " ", ..p.signif..))),
                     label.x = 1.4,
                     size = 2,         # Increase size of the p-value labels
                     color = "black",  # Change color of the p-value labels
                     hide.ns = TRUE)    # Hide non-significant results ("ns")

ggdfsubset <- ggdf_Tp[ggdf_Tp$timegroup=="Post-Tx",]
ggdfsubset2 <- ggdfsubset[ggdfsubset$region=="Vascular Core",]
ggp_T_post_vasc <- ggplot(ggdfsubset2, aes(x=response, y=proportion, fill=response))+
  ggtitle('Post-Tx Proportions (within T cell compartment) in the Vascular Core')+
  geom_boxplot(outliers = F, linewidth=0.25)+
  geom_jitter(width=0, height = 0, size=1)+
  facet_wrap(~variable, scales = "free", labeller = labeller(variable=label_wrap_gen(width=7)))+
  theme(axis.text.x = element_blank(),
        axis.text.y = element_text(size=10, color="black"),
        axis.title.x = element_blank(),
        axis.line.x = element_line(linewidth=0.25, color="black"),
        axis.line.y = element_line(linewidth=0.25, color="black"),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line(linewidth=0.25, color="black"),
        axis.title.y = element_text(size=12, color="black"),
        strip.background = element_rect(fill=NA),
        panel.background = element_rect(fill="white"),
        legend.title = element_blank(),
        legend.key.size = unit(2,'lines'),
        legend.text = element_text(size=8),
        legend.key = element_rect(fill="white"),
        strip.text.x = element_text(size = 5))+
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)))+
  stat_compare_means(aes(label = ifelse(..p.signif.. == "", "", paste0(..p.format.., " ", ..p.signif..))),
                     label.x = 1.4,
                     size = 2,         # Increase size of the p-value labels
                     color = "black",  # Change color of the p-value labels
                     hide.ns = TRUE)    # Hide non-significant results ("ns")

ggdfsubset <- ggdf_Tp[ggdf_Tp$timegroup=="Pre-Tx",]
ggdfsubset2 <- ggdfsubset[ggdfsubset$region=="Lesional",]
ggp_T_pre_les <- ggplot(ggdfsubset2, aes(x=response, y=proportion, fill=response))+
  ggtitle('Pre-Tx Proportions (within T cell compartment) in the Lesional Area')+
  geom_boxplot(outliers = F, linewidth=0.25)+
  geom_jitter(width=0, height = 0, size=1)+
  facet_wrap(~variable, scales = "free", labeller = labeller(variable=label_wrap_gen(width=7)))+
  theme(axis.text.x = element_blank(),
        axis.text.y = element_text(size=10, color="black"),
        axis.title.x = element_blank(),
        axis.line.x = element_line(linewidth=0.25, color="black"),
        axis.line.y = element_line(linewidth=0.25, color="black"),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line(linewidth=0.25, color="black"),
        axis.title.y = element_text(size=12, color="black"),
        strip.background = element_rect(fill=NA),
        panel.background = element_rect(fill="white"),
        legend.title = element_blank(),
        legend.key.size = unit(2,'lines'),
        legend.text = element_text(size=8),
        legend.key = element_rect(fill="white"),
        strip.text.x = element_text(size = 5))+
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)))+
  stat_compare_means(aes(label = ifelse(..p.signif.. == "", "", paste0(..p.format.., " ", ..p.signif..))),
                     label.x = 1.4,
                     size = 2,         # Increase size of the p-value labels
                     color = "black",  # Change color of the p-value labels
                     hide.ns = TRUE)    # Hide non-significant results ("ns")

ggdfsubset <- ggdf_Tp[ggdf_Tp$timegroup=="Post-Tx",]
ggdfsubset2 <- ggdfsubset[ggdfsubset$region=="Lesional",]
ggp_T_post_les <- ggplot(ggdfsubset2, aes(x=response, y=proportion, fill=response))+
  ggtitle('Post-Tx Proportions (within T cell compartment) in the Lesional Area')+
  geom_boxplot(outliers = F, linewidth=0.25)+
  geom_jitter(width=0, height = 0, size=1)+
  facet_wrap(~variable, scales = "free", labeller = labeller(variable=label_wrap_gen(width=7)))+
  theme(axis.text.x = element_blank(),
        axis.text.y = element_text(size=10, color="black"),
        axis.title.x = element_blank(),
        axis.line.x = element_line(linewidth=0.25, color="black"),
        axis.line.y = element_line(linewidth=0.25, color="black"),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line(linewidth=0.25, color="black"),
        axis.title.y = element_text(size=12, color="black"),
        strip.background = element_rect(fill=NA),
        panel.background = element_rect(fill="white"),
        legend.title = element_blank(),
        legend.key.size = unit(2,'lines'),
        legend.text = element_text(size=8),
        legend.key = element_rect(fill="white"),
        strip.text.x = element_text(size = 5))+
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)))+
  stat_compare_means(aes(label = ifelse(..p.signif.. == "", "", paste0(..p.format.., " ", ..p.signif..))),
                     label.x = 1.4,
                     size = 2,         # Increase size of the p-value labels
                     color = "black",  # Change color of the p-value labels
                     hide.ns = TRUE)    # Hide non-significant results ("ns")

ggdfsubset <- ggdf_Tp
ggdfsubset2 <- ggdfsubset[ggdfsubset$region=="Lesional",]
ggp_T_time_les <- ggplot(ggdfsubset2, aes(x=timegroup, y=proportion, fill=timegroup))+
  ggtitle('Pre vs Post Proportions (within T cell compartment) in the Lesional Area')+
  geom_boxplot(outliers = F, linewidth=0.25)+
  geom_jitter(width=0, height = 0, size=1)+
  facet_wrap(~variable, scales = "free", labeller = labeller(variable=label_wrap_gen(width=7)))+
  theme(axis.text.x = element_blank(),
        axis.text.y = element_text(size=10, color="black"),
        axis.title.x = element_blank(),
        axis.line.x = element_line(linewidth=0.25, color="black"),
        axis.line.y = element_line(linewidth=0.25, color="black"),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line(linewidth=0.25, color="black"),
        axis.title.y = element_text(size=12, color="black"),
        strip.background = element_rect(fill=NA),
        panel.background = element_rect(fill="white"),
        legend.title = element_blank(),
        legend.key.size = unit(2,'lines'),
        legend.text = element_text(size=8),
        legend.key = element_rect(fill="white"),
        strip.text.x = element_text(size = 5))+
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)),
                     transform = "sqrt")+
  stat_compare_means(aes(label = ifelse(..p.signif.. == "", "", paste0(..p.format.., " ", ..p.signif..))),
                     label.x = 1.4,
                     size = 2,         # Increase size of the p-value labels
                     color = "black",  # Change color of the p-value labels
                     hide.ns = TRUE)    # Hide non-significant results ("ns")

ggdfsubset <- ggdf_Tp
ggdfsubset2 <- ggdfsubset[ggdfsubset$region=="Vascular Core",]
ggp_T_time_vasc <- ggplot(ggdfsubset2, aes(x=timegroup, y=proportion, fill=timegroup))+
  ggtitle('Pre vs Post Proportions (within T cell compartment) in the Vascular Core')+
  geom_boxplot(outliers = F, linewidth=0.25)+
  geom_jitter(width=0, height = 0, size=1)+
  facet_wrap(~variable, scales = "free", labeller = labeller(variable=label_wrap_gen(width=7)))+
  theme(axis.text.x = element_blank(),
        axis.text.y = element_text(size=10, color="black"),
        axis.title.x = element_blank(),
        axis.line.x = element_line(linewidth=0.25, color="black"),
        axis.line.y = element_line(linewidth=0.25, color="black"),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line(linewidth=0.25, color="black"),
        axis.title.y = element_text(size=12, color="black"),
        strip.background = element_rect(fill=NA),
        panel.background = element_rect(fill="white"),
        legend.title = element_blank(),
        legend.key.size = unit(2,'lines'),
        legend.text = element_text(size=8),
        legend.key = element_rect(fill="white"),
        strip.text.x = element_text(size = 5))+
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)),
                     transform="sqrt")+
  stat_compare_means(aes(label = ifelse(..p.signif.. == "", "", paste0(..p.format.., " ", ..p.signif..))),
                     label.x = 1.4,
                     size = 2,         # Increase size of the p-value labels
                     color = "black",  # Change color of the p-value labels
                     hide.ns = TRUE)    # Hide non-significant results ("ns")


pdf('Proportions_Tcells.pdf',width=6.75,height=6.5)
ggp_T_pre_vasc
ggp_T_post_vasc
ggp_T_pre_les
ggp_T_post_les
ggp_T_time_vasc
ggp_T_time_les
dev.off()

##### Other immune cells ====

immune <- read_xlsx('HALO_areaquant_immunepheno_R_round2.xlsx')
immunedf <- as.data.frame(immune)

ruthareas <- immunedf$`Ru Area`
phenoareas <- immunedf[7:ncol(immunedf)]

densities <- phenoareas/ruthareas
densities$sample_id <- immunedf$sample_id
write.csv(densities, 'immune_densities.csv')

### Other immune abundance plots======

ggdf_i <- melt(data.frame(densities, check.names = FALSE), id.var = 'sample_id', value.name = "densities")

ggdf_i$sample_id <- factor(ggdf_i$sample_id, levels=samplevels)
ggdf_i$region <- factor(tcells$Region[match(ggdf_i$sample_id,tcells$sample_id)], levels=regionlevels)
ggdf_i$case <- factor(tcells$case[match(ggdf_i$sample_id,tcells$sample_id)], levels=caselevels)
ggdf_i$timegroup <- factor(tcells$timegroup[match(ggdf_i$sample_id,tcells$sample_id)], levels=timegrouplevels)
ggdf_i$response <- "NR"; ggdf_i$response[ggdf_i$case %in% responder] <- "R"

ggdfsubset <- ggdf_i[ggdf_i$timegroup=="Pre-Tx",]
ggdfsubset2 <- ggdfsubset[ggdfsubset$region=="Vascular Core",]
ggp_i_pre_vasc <- ggplot(ggdfsubset2, aes(x=response, y=densities, fill=response))+
  ggtitle('Pre-Tx Densities in the Vascular Core')+
  geom_boxplot(outliers = F, linewidth=0.25)+
  geom_jitter(width=0, height = 0, size=1)+
  facet_wrap(~variable, scales = "free", labeller = labeller(variable=label_wrap_gen(width=7)))+
  theme(axis.text.x = element_blank(),
        axis.text.y = element_text(size=10, color="black"),
        axis.title.x = element_blank(),
        axis.line.x = element_line(linewidth=0.25, color="black"),
        axis.line.y = element_line(linewidth=0.25, color="black"),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line(linewidth=0.25, color="black"),
        axis.title.y = element_text(size=12, color="black"),
        strip.background = element_rect(fill=NA),
        panel.background = element_rect(fill="white"),
        legend.title = element_blank(),
        legend.key.size = unit(2,'lines'),
        legend.text = element_text(size=8),
        legend.key = element_rect(fill="white"),
        strip.text.x = element_text(size = 5))+
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)))+
  stat_compare_means(aes(label = ifelse(..p.signif.. == "", "", paste0(..p.format.., " ", ..p.signif..))),
                     label.x = 1.4,
                     size = 2,         # Increase size of the p-value labels
                     color = "black",  # Change color of the p-value labels
                     hide.ns = TRUE)    # Hide non-significant results ("ns")

ggdfsubset <- ggdf_i[ggdf_i$timegroup=="Post-Tx",]
ggdfsubset2 <- ggdfsubset[ggdfsubset$region=="Vascular Core",]
ggp_i_post_vasc <- ggplot(ggdfsubset2, aes(x=response, y=densities, fill=response))+
  ggtitle('Post-Tx Densities in the Vascular Core')+
  geom_boxplot(outliers = F, linewidth=0.25)+
  geom_jitter(width=0, height = 0, size=1)+
  facet_wrap(~variable, scales = "free", labeller = labeller(variable=label_wrap_gen(width=7)))+
  theme(axis.text.x = element_blank(),
        axis.text.y = element_text(size=10, color="black"),
        axis.title.x = element_blank(),
        axis.line.x = element_line(linewidth=0.25, color="black"),
        axis.line.y = element_line(linewidth=0.25, color="black"),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line(linewidth=0.25, color="black"),
        axis.title.y = element_text(size=12, color="black"),
        strip.background = element_rect(fill=NA),
        panel.background = element_rect(fill="white"),
        legend.title = element_blank(),
        legend.key.size = unit(2,'lines'),
        legend.text = element_text(size=8),
        legend.key = element_rect(fill="white"),
        strip.text.x = element_text(size = 5))+
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)))+
  stat_compare_means(aes(label = ifelse(..p.signif.. == "", "", paste0(..p.format.., " ", ..p.signif..))),
                     label.x = 1.4,
                     size = 2,         # Increase size of the p-value labels
                     color = "black",  # Change color of the p-value labels
                     hide.ns = TRUE)    # Hide non-significant results ("ns")

ggdfsubset <- ggdf_i[ggdf_i$timegroup=="Pre-Tx",]
ggdfsubset2 <- ggdfsubset[ggdfsubset$region=="Lesional",]
ggp_i_pre_les <- ggplot(ggdfsubset2, aes(x=response, y=densities, fill=response))+
  ggtitle('Pre-Tx Densities in the Lesional Area')+
  geom_boxplot(outliers = F, linewidth=0.25)+
  geom_jitter(width=0, height = 0, size=1)+
  facet_wrap(~variable, scales = "free", labeller = labeller(variable=label_wrap_gen(width=7)))+
  theme(axis.text.x = element_blank(),
        axis.text.y = element_text(size=10, color="black"),
        axis.title.x = element_blank(),
        axis.line.x = element_line(linewidth=0.25, color="black"),
        axis.line.y = element_line(linewidth=0.25, color="black"),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line(linewidth=0.25, color="black"),
        axis.title.y = element_text(size=12, color="black"),
        strip.background = element_rect(fill=NA),
        panel.background = element_rect(fill="white"),
        legend.title = element_blank(),
        legend.key.size = unit(2,'lines'),
        legend.text = element_text(size=8),
        legend.key = element_rect(fill="white"),
        strip.text.x = element_text(size = 5))+
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)))+
  stat_compare_means(aes(label = ifelse(..p.signif.. == "", "", paste0(..p.format.., " ", ..p.signif..))),
                     label.x = 1.4,
                     size = 2,         # Increase size of the p-value labels
                     color = "black",  # Change color of the p-value labels
                     hide.ns = TRUE)    # Hide non-significant results ("ns")

ggdfsubset <- ggdf_i[ggdf_i$timegroup=="Post-Tx",]
ggdfsubset2 <- ggdfsubset[ggdfsubset$region=="Lesional",]
ggp_i_post_les <- ggplot(ggdfsubset2, aes(x=response, y=densities, fill=response))+
  ggtitle('Post-Tx Densities in the Lesional Area')+
  geom_boxplot(outliers = F, linewidth=0.25)+
  geom_jitter(width=0, height = 0, size=1)+
  facet_wrap(~variable, scales = "free", labeller = labeller(variable=label_wrap_gen(width=7)))+
  theme(axis.text.x = element_blank(),
        axis.text.y = element_text(size=10, color="black"),
        axis.title.x = element_blank(),
        axis.line.x = element_line(linewidth=0.25, color="black"),
        axis.line.y = element_line(linewidth=0.25, color="black"),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line(linewidth=0.25, color="black"),
        axis.title.y = element_text(size=12, color="black"),
        strip.background = element_rect(fill=NA),
        panel.background = element_rect(fill="white"),
        legend.title = element_blank(),
        legend.key.size = unit(2,'lines'),
        legend.text = element_text(size=8),
        legend.key = element_rect(fill="white"),
        strip.text.x = element_text(size = 5))+
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)))+
  stat_compare_means(aes(label = ifelse(..p.signif.. == "", "", paste0(..p.format.., " ", ..p.signif..))),
                     label.x = 1.4,
                     size = 2,         # Increase size of the p-value labels
                     color = "black",  # Change color of the p-value labels
                     hide.ns = TRUE)    # Hide non-significant results ("ns")

ggdfsubset <- ggdf_i
ggdfsubset2 <- ggdfsubset[ggdfsubset$region=="Vascular Core",]
ggp_i_time_vasc <- ggplot(ggdfsubset2, aes(x=timegroup, y=densities, fill=timegroup))+
  ggtitle('Densities in the Vascular Core')+
  geom_boxplot(outliers = F, linewidth=0.25)+
  geom_jitter(width=0, height = 0, size=1)+
  facet_wrap(~variable, scales = "free", labeller = labeller(variable=label_wrap_gen(width=7)))+
  theme(axis.text.x = element_blank(),
        axis.text.y = element_text(size=10, color="black"),
        axis.title.x = element_blank(),
        axis.line.x = element_line(linewidth=0.25, color="black"),
        axis.line.y = element_line(linewidth=0.25, color="black"),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line(linewidth=0.25, color="black"),
        axis.title.y = element_text(size=12, color="black"),
        strip.background = element_rect(fill=NA),
        panel.background = element_rect(fill="white"),
        legend.title = element_blank(),
        legend.key.size = unit(2,'lines'),
        legend.text = element_text(size=8),
        legend.key = element_rect(fill="white"),
        strip.text.x = element_text(size = 5))+
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)),
                     transform = "sqrt")+
  stat_compare_means(aes(label = ifelse(..p.signif.. == "", "", paste0(..p.format.., " ", ..p.signif..))),
                     label.x = 1.4,
                     size = 2,         # Increase size of the p-value labels
                     color = "black",  # Change color of the p-value labels
                     hide.ns = TRUE)

ggdfsubset <- ggdf_i
ggdfsubset2 <- ggdfsubset[ggdfsubset$region=="Lesional",]
ggp_i_time_les <- ggplot(ggdfsubset2, aes(x=timegroup, y=densities, fill=timegroup))+
  ggtitle('Densities in the Lesional Area')+
  geom_boxplot(outliers = F, linewidth=0.25)+
  geom_jitter(width=0, height = 0, size=1)+
  facet_wrap(~variable, scales = "free", labeller = labeller(variable=label_wrap_gen(width=7)))+
  theme(axis.text.x = element_blank(),
        axis.text.y = element_text(size=10, color="black"),
        axis.title.x = element_blank(),
        axis.line.x = element_line(linewidth=0.25, color="black"),
        axis.line.y = element_line(linewidth=0.25, color="black"),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line(linewidth=0.25, color="black"),
        axis.title.y = element_text(size=12, color="black"),
        strip.background = element_rect(fill=NA),
        panel.background = element_rect(fill="white"),
        legend.title = element_blank(),
        legend.key.size = unit(2,'lines'),
        legend.text = element_text(size=8),
        legend.key = element_rect(fill="white"),
        strip.text.x = element_text(size = 5))+
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)),
                     transform = "sqrt")+
  stat_compare_means(aes(label = ifelse(..p.signif.. == "", "", paste0(..p.format.., " ", ..p.signif..))),
                     label.x = 1.4,
                     size = 2,         # Increase size of the p-value labels
                     color = "black",  # Change color of the p-value labels
                     hide.ns = TRUE)

pdf('Densities_otherImmunecells.pdf',width=4,height=4.5)
ggp_i_pre_vasc
ggp_i_post_vasc
ggp_i_pre_les
ggp_i_post_les
ggp_i_time_vasc
ggp_i_time_les
dev.off()

##### COMBINED for overall correlations=====

densities_T$sample_id == densities$sample_id
densities_all <- cbind(densities_T[,1:(ncol(densities_T)-1)],densities)
corr<-densities_all[,1:(ncol(densities_all)-1)]
corr<-cor(corr)
corrplot.mixed(corr,
               lower="circle",
               upper="pie",
               diag='n',
               tl.pos='lt',
               tl.col='black',
               lower.col=rev(brewer.rdbu(100)),
               upper.col=rev(brewer.rdbu(100)),
               order="hclust",
               hclust.method="ward.D",
               addrect = 2)

dev.off()
pdf("Density_correlations.pdf",height=5,width=5)
corrplot(corr,
         type = "full",
         method = "shade",
         diag=F,
         tl.pos='lt',
         tl.cex=0.65,
         tl.col='black',
         #col=brewer.reds(100),
         col=rev(brewer.rdylbu(100)),
         order="hclust",
         hclust.method="ward.D",
         mar=c(2,0,2,0),
         addrect = 3,
         col.lim = c(0,1),
         is.corr = F,
         rect.lwd = 1)
dev.off()

#didn't really need this part
ggdf<-rbind(ggdf_T,ggdf_i)
ggdf$sample_id <- factor(ggdf$sample_id, levels=samplevels)
ggdf$region <- factor(tcells$Region[match(ggdf$sample_id,tcells$sample_id)], levels=regionlevels)
ggdf$case <- factor(tcells$case[match(ggdf$sample_id,tcells$sample_id)], levels=caselevels)
ggdf$timegroup <- factor(tcells$timegroup[match(ggdf$sample_id,tcells$sample_id)], levels=timegrouplevels)
ggdf$response <- "NR"; ggdf$response[ggdf$case %in% responder] <- "R"

ggdfsubset <- ggdf[ggdf$timegroup=="Post-Tx",]
ggdfsubset2 <- ggdfsubset[ggdfsubset$region=="Vascular Core",]

ggplot(ggdfsubset2, aes(x=response, y=densities, color=timegroup))+geom_boxplot(outliers = F)+geom_jitter(width=0, height = 0)+facet_wrap(~variable, scales = "free")

#### Ratios ====


#vascular/proliferative t cell ratio
vasc_prolif_pheno <- densities_T
vasc_prolif_pheno$sample_id <- tcellsdf$sample_id

ggdfvp <- melt(data.frame(vasc_prolif_pheno, check.names = FALSE), id.var = 'sample_id', value.name = "phenos")
ggdfvp <- ggdfvp[ggdfvp$variable!="CD3+CD8_CD3+CD4+",]
ggdfvp$broad <- "Tc"
ggdfvp[ggdfvp$variable %in% c("CD3+CD4+FOXP3+",
                              "CD4+Foxp3+Ki67+GZMB+",
                              "CD4+Foxp3+Ki67+GZMB-"),]$broad <- "Treg"
ggdfvp[ggdfvp$variable %in% c("CD4+Foxp3-Ki67+GZMB-",
                              "CD4+Foxp3-Ki67+GZMB+",
                              "CD3+CD4+",
                              "CD3+CD4+FOXP3-"),]$broad <- "Th"
ggdfvp$sample_id <- factor(ggdfvp$sample_id, levels=samplevels)
ggdfvp$region <- factor(tcells$Region[match(ggdfvp$sample_id,tcells$sample_id)], levels=regionlevels)
ggdfvp$case <- factor(tcells$case[match(ggdfvp$sample_id,tcells$sample_id)], levels=caselevels)
ggdfvp$timegroup <- factor(tcells$timegroup[match(ggdfvp$sample_id,tcells$sample_id)], levels=timegrouplevels)
ggdfvp$response <- "NR"; ggdfvp$response[ggdfvp$case %in% responder] <- "R"

tcells_vasc <- ggdfvp %>% filter(region=="Vascular Core") %>% group_by(case, timegroup, region, broad) %>% summarize_at(vars(phenos), funs(mean)) %>% mutate(case_tp = paste(case, timegroup, broad, sep='_'))
tcells_prolif <- ggdfvp %>% filter(region=="Lesional") %>% group_by(case, timegroup, region, broad) %>% summarize_at(vars(phenos), funs(mean)) %>%  mutate(case_tp = paste(case, timegroup, broad, sep='_'))

tcells_vasc_prolif <- merge(tcells_prolif, tcells_vasc, by = c("case", "timegroup", "broad"), all = F)
colnames(tcells_vasc_prolif) <- c("case", "timegroup", "variable", "region1", "phenos.les", "case_tp_les","region2","phenos.vasc","case_tp_vasc")
tcells_vasc_prolif <- tcells_vasc_prolif %>% mutate(prolif_vasc = phenos.les/phenos.vasc)
is.na(tcells_vasc_prolif)<-sapply(tcells_vasc_prolif, is.infinite)
tcells_vasc_prolif[is.na(tcells_vasc_prolif)] <- 0
tcells_vasc_prolif$response <- "NR"; tcells_vasc_prolif$response[tcells_vasc_prolif$case %in% responder] <- "R"

write.csv(tcells_vasc, "tcells_vasc_broad.csv")

matched_pv <- tcells_vasc_prolif # %>% filter(!case == "RRP03")
lp_pv <- ggplot (data=matched_pv, aes(x=timegroup, y = prolif_vasc, group = case, colour = response)) +
  geom_line(linewidth = 0.5, aes(linetype=response))+
  geom_point(size = 2, aes(shape=case)) +
  facet_wrap(~ variable, ncol=4) +
  labs(
    x = "Timegroup",
    y = "Ratio (Phenotype in Lesional / Phenotype in Vascular Core)",
    title = "T Cell Phenotypes in Lesional / Vascular Core",
    group = "Case")+
  #scale_color_manual(name = "Case", values = colorassigned2)+
  scale_shape_manual(values=c(1:5))+
  #scale_y_sqrt()+ 
  theme(
    plot.title = element_text(face = "bold", size = 8, colour = "black"),
    axis.ticks = element_line(colour = "black", linewidth = 0.25),
    axis.text.x = element_text(color = "black", size = 8, angle=45, vjust=1, hjust=1),
    axis.title = element_text(size=8),
    #axis.line = element_line(color = "black", linewidth = 0.25),
    panel.grid.major = element_blank(),#element_line(colour = "black", size = 0.25),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    panel.border = element_rect(fill=NA, color="black",linewidth=0.25),
    #strip.background = element_rect(fill = "black", color = "black", size = 1),
    strip.text = element_text(size = 8,color = "black"),
    legend.background = element_rect(fill = "white", colour = "white")
  )

pdf('lineplot_prolif_vasc_round2_broad.pdf',width=4.5,height=3.5);lp_pv;
dev.off()

