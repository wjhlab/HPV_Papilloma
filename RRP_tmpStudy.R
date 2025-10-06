rm(list = ls())

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
work<-getwd()

require(cluster);require(tidyr);require(dplyr); require(ComplexHeatmap)
require(readr);require(purrr);require(tibble);require(stringr);require(forcats);require(lubridate)
require(factoextra);require(Rphenograph); require(ggpubr)
require(ComplexHeatmap)

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
work<-getwd()

data_RRP02 <- readRDS("data_w_annos_RRP02.rds")
data_RRP16 <- readRDS("data_w_annos_RRP16.rds")

#### Plotting functional markers based on NN (not really used) ####

#unify colnames
colnames(data_RRP02)[colnames(data_RRP02)=="Collagen"]<-"COL"
data_RRP16 <- data_RRP16[,colnames(data_RRP02)]

#combine datasets
data_full <- rbind(data_RRP02,data_RRP16)

#create columns with specific id
data_full$full_id <- paste(data_full$sample_id,data_full$CellId,sep="_")
data_full$NN1_id <- paste(data_full$sample_id,data_full$NN1,sep="_")
data_full$NN2_id <- paste(data_full$sample_id,data_full$NN2,sep="_")
data_full$NN3_id <- paste(data_full$sample_id,data_full$NN3,sep="_")
data_full$NN4_id <- paste(data_full$sample_id,data_full$NN4,sep="_")
data_full$NN5_id <- paste(data_full$sample_id,data_full$NN5,sep="_")

#carry over the cell types for each NN
data_full$NN1_ctype <- data_full$cluster1mB[match(data_full$NN1_id,data_full$full_id)]
data_full$NN2_ctype <- data_full$cluster1mB[match(data_full$NN2_id,data_full$full_id)]
data_full$NN3_ctype <- data_full$cluster1mB[match(data_full$NN3_id,data_full$full_id)]
data_full$NN4_ctype <- data_full$cluster1mB[match(data_full$NN4_id,data_full$full_id)]
data_full$NN5_ctype <- data_full$cluster1mB[match(data_full$NN5_id,data_full$full_id)]

#only select top 5 NN
test<-data_full[,c("NN1_ctype","NN2_ctype","NN3_ctype","NN4_ctype","NN5_ctype")]

#check and subset for only those with Pap or DC NN
data_full$NN_pap <- rowSums(test == "Pap" | test == "Pap_Prolif", na.rm = TRUE) > 0
data_full$NN_DC <- rowSums(test == "DC", na.rm = TRUE) > 0

Tcells<-c("ThAcv_I","ThAcv_II","Th_TCF1","ThM_TCF1","Th_TCF1_CD39","Th_CD39","ThProlif",
          "Tc","Tc_CD39","Tc_TCF1","TcProlif","TcAcv_I","TcAcv_II","TcAcv_III","TcM")

#subset index cells to T cells
data_full_T <- data_full[data_full$cluster1m %in% Tcells,]

#test violin plots
ggplot(data_full_T, aes(x=NN_pap, y=PD1))+
  geom_violin()+
  scale_y_continuous(transform="sqrt")+
  facet_wrap(~cluster1m, scales = "free")+
  stat_compare_means()

#### Plotting based on distances ####

#markers to plot
t_funcmarkers <- c("KI67","ICOS","GZMB","CD45RO","TCF","PD1","LAG3","TIGIT","TOX","CD39")

#load RRP02 distance data and rename "ctype" colnames with the actual cell type names
combined_expr_dist_RRP02<-readRDS("data_combined_expr_dist_RRP02.rds")
combined_expr_dist_RRP16<-readRDS("data_combined_expr_dist_RRP16.rds")
colnames(combined_expr_dist_RRP02)[which(colnames(combined_expr_dist_RRP02)=="Collagen")]<-"COL"
colnames(combined_expr_dist_RRP02)[colnames(combined_expr_dist_RRP02) %nin% colnames(combined_expr_dist_RRP16)]
clusterlevels_RRP02=c("DC","Gran","Mac","Stroma",
                      "ThAcv_I","ThAcv_II","ThM_TCF1","ThProlif",
                      "Treg",
                      "Tc","Tc_CD39","Tc_TCF1","TcProlif","TcAcv_I","TcAcv_II","TcAcv_III","TcM",
                      "Pap","Pap_Prolif","UA")
colnames(combined_expr_dist_RRP02)[colnames(combined_expr_dist_RRP02) %in% paste0("ctype",1:length(clusterlevels_RRP02))]<-clusterlevels_RRP02

#combine distances to Th subtypes by taking the min of all Th cell types
combined_expr_dist_RRP02$Th <- rowMins(as.matrix(combined_expr_dist_RRP02[,c("ThAcv_I",
                                                                             "ThAcv_II",
                                                                             "ThM_TCF1",
                                                                             "ThProlif")]),na.rm=T)
combined_expr_dist_RRP02$Th[!is.finite(combined_expr_dist_RRP02$Th)]<-NA #replace nonexisting (Inf) minima with NA

#combine distances to Pap subtypes by taking the min of all Pap cell types
combined_expr_dist_RRP02$Pa <- rowMins(as.matrix(combined_expr_dist_RRP02[,c("Pap","Pap_Prolif")]),na.rm=T)
combined_expr_dist_RRP02$Pa[!is.finite(combined_expr_dist_RRP02$Pa)]<-NA #replace nonexisting (Inf) minima with NA

#subset for only columns of interest
select_RRP02 <- combined_expr_dist_RRP02[,c("CellId","cluster","timepoint","sample_id","combinedId","DC","Th","Pa",t_funcmarkers)]


#load RRP16 distance data and rename "ctype" colnames with the actual cell type names
combined_expr_dist_RRP16<-readRDS("data_combined_expr_dist_RRP16.rds")
clusterlevels_RRP16=c("DC","Gran","Mac",
                      "ThProlif","Th_TCF1","Th_TCF1_CD39","Th_CD39","ThAcv_I","ThAcv_II",
                      "Treg",
                      "TcProlif","Tc_TCF1","Tc_CD39","TcAcv_I","TcAcv_II",
                      "Pap","Pap_Prolif","Vasc","UA")
colnames(combined_expr_dist_RRP16)[colnames(combined_expr_dist_RRP16) %in% paste0("ctype",1:length(combined_expr_dist_RRP16))]<-clusterlevels_RRP16

#combine distances to Th subtypes by taking the min of all Th cell types
combined_expr_dist_RRP16$Th <- rowMins(as.matrix(combined_expr_dist_RRP16[,c("ThProlif",
                                                                             "Th_TCF1",
                                                                             "Th_TCF1_CD39",
                                                                             "Th_CD39",
                                                                             "ThAcv_I",
                                                                             "ThAcv_II")]),na.rm=T)
combined_expr_dist_RRP16$Th[!is.finite(combined_expr_dist_RRP16$Th)]<-NA
#combine distances to Pap subtypes by taking the min of all Pap cell types
combined_expr_dist_RRP16$Pa <- rowMins(as.matrix(combined_expr_dist_RRP16[,c("Pap","Pap_Prolif")]),na.rm=T)
combined_expr_dist_RRP16$Pa[!is.finite(combined_expr_dist_RRP16$Pa)]<-NA
#subset for only columns of interest
select_RRP16 <- combined_expr_dist_RRP16[,c("CellId","cluster","timepoint","sample_id","combinedId","DC","Th","Pa",t_funcmarkers)]


#combine the two datasets
select_combined <- rbind(select_RRP02,select_RRP16)
#arc sin transform the expression data
select_combined[,t_funcmarkers]<-asinh(select_combined[,t_funcmarkers]/0.8)
#create a new cluster annotation that broadly takes Th, Tc, Tr, Pa, etc by taking the first two letters
select_combined$cluster_main <- substr(select_combined$cluster,1,2)
#only subset for index Th or Tc cells
select_combined <- select_combined[select_combined$cluster_main %in% c("Th","Tc"),]
#create new columns to binarize 1-3 cell lengths (~20um)
select_combined$DC_close <- select_combined$DC < 20
select_combined$Th_close <- select_combined$Th < 20
select_combined$Pa_close <- select_combined$Pa < 20

#melt into ggdf
ggdf_prox<-melt(select_combined[,c("cluster_main", "sample_id", "timepoint",
                                   "DC_close","Th_close","Pa_close",
                                   t_funcmarkers)], 
                id.vars = c("cluster_main", "sample_id", "timepoint","DC_close","Th_close","Pa_close"), 
                variable.name = "funcmarker",
                value.name = "expression")
#add case column by substring
ggdf_prox$case <- substr(ggdf_prox$sample_id,1,5)

#subset for only distances to DC without  NAs
ggdf_prox_dc<-ggdf_prox[!is.na(ggdf_prox$DC_close),]
pdf("Distance_function_DC_T.pdf",width=4,height=4)
for(i in 1:length(t_funcmarkers)){
  ggp <- ggplot(ggdf_prox_dc[ggdf_prox_dc$funcmarker==t_funcmarkers[i],], 
                aes(x=DC_close, y=expression, fill=DC_close))+
    geom_violin()+
    facet_grid(rows=vars(case),cols=vars(cluster_main))+
    ggtitle(t_funcmarkers[i])+
    xlab(expression(paste('Proximity to DC (<20',mu,'m)',sep="")))+
    ylab('expression (MMI)')+
    theme(
      axis.ticks = element_line(linewidth=0.25, color="black"),
      axis.line = element_line(linewidth=0.25, color="black"),
      axis.text.y = element_text(size=8, color='black'),
      axis.text.x = element_blank(),
      axis.title = element_text(size=8, color='black'),
      legend.key.size = unit(0.75,'lines'),
      panel.background = element_blank(),
      panel.border = element_rect(fill=NA, color="black",linewidth=0.25)
      )+
    scale_y_continuous(transform="sqrt",
                       expand = expansion(mult = c(0.05, 0.15)))+
    stat_summary(fun = "mean",
                 geom = "crossbar", 
                 width = 0.4,
                 linewidth = 0.1,
                 position = position_dodge(0.9),
                 colour = "black")+
    stat_compare_means(
      aes(label = ifelse(..p.signif.. == "", "", paste0(..p.format.., " ", ..p.signif..))),
      label.x = 1.4,
      size = 2,         # Increase size of the p-value labels
      color = "black",  # Change color of the p-value labels
      hide.ns = TRUE) 
  print(ggp)
}
dev.off()

pdf("Distance_function_DC_T_all.pdf",width=3.5,height=2.75)
for(i in 1:length(t_funcmarkers)){
  ggp <- ggplot(ggdf_prox_dc[ggdf_prox_dc$funcmarker==t_funcmarkers[i],], 
                aes(x=DC_close, y=expression, fill=DC_close))+
    geom_violin()+
    facet_wrap(~cluster_main)+
    ggtitle(t_funcmarkers[i])+
    xlab(expression(paste('Proximity to DC (<20',mu,'m)',sep="")))+
    ylab('expression (MMI)')+
    theme(
      axis.ticks = element_line(linewidth=0.25, color="black"),
      axis.line = element_line(linewidth=0.25, color="black"),
      axis.text.y = element_text(size=8, color='black'),
      axis.text.x = element_blank(),
      axis.title = element_text(size=8, color='black'),
      legend.key.size = unit(0.75,'lines'),
      panel.background = element_blank(),
      panel.border = element_rect(fill=NA, color="black",linewidth=0.25)
    )+
    scale_y_continuous(transform="sqrt",
                       expand = expansion(mult = c(0.05, 0.15)))+
    stat_summary(fun = "mean",
                 geom = "crossbar", 
                 width = 0.4,
                 linewidth = 0.1,
                 position = position_dodge(0.9),
                 colour = "black")+
    stat_compare_means(
      aes(label = ifelse(..p.signif.. == "", "", paste0(..p.format.., " ", ..p.signif..))),
      label.x = 1.4,
      size = 2,         # Increase size of the p-value labels
      color = "black",  # Change color of the p-value labels
      hide.ns = TRUE) 
  print(ggp)
}
dev.off()

#subset for only distances to Th without  NAs
ggdf_prox_Th<-ggdf_prox[!is.na(ggdf_prox$Th_close),]
ggdf_prox_Th<-ggdf_prox_Th[ggdf_prox_Th$cluster_main=="Tc",] #only from Tcs
pdf("Distance_function_Th_Tc.pdf",width=4,height=2.5)
for(i in 1:length(t_funcmarkers)){
  ggp <- ggplot(ggdf_prox_Th[ggdf_prox_Th$funcmarker==t_funcmarkers[i],], 
                aes(x=Th_close, y=expression, fill=Th_close))+
    geom_violin()+
    facet_wrap(~case)+
    ggtitle(paste0(t_funcmarkers[i]," in Tc"))+
    xlab(expression(paste('Proximity to Th (<20',mu,'m)',sep="")))+
    ylab('expression (MMI)')+
    theme(
      axis.ticks = element_line(linewidth=0.25, color="black"),
      axis.line = element_line(linewidth=0.25, color="black"),
      axis.text.y = element_text(size=8, color='black'),
      axis.text.x = element_blank(),
      axis.title = element_text(size=8, color='black'),
      legend.key.size = unit(0.75,'lines'),
      panel.background = element_blank(),
      panel.border = element_rect(fill=NA, color="black",linewidth=0.25)
    )+
    scale_y_continuous(transform="sqrt",
                       expand = expansion(mult = c(0.05, 0.15)))+
    stat_summary(fun = "mean",
                 geom = "crossbar", 
                 width = 0.4,
                 linewidth = 0.1,
                 position = position_dodge(0.9),
                 colour = "black")+
    stat_compare_means(
      aes(label = ifelse(..p.signif.. == "", "", paste0(..p.format.., " ", ..p.signif..))),
      label.x = 1.4,
      size = 2,         # Increase size of the p-value labels
      color = "black",  # Change color of the p-value labels
      hide.ns = TRUE) 
  print(ggp)
}
dev.off()

pdf("Distance_function_Th_Tc_all.pdf",width=2.5,height=2.5)
for(i in 1:length(t_funcmarkers)){
  ggp <- ggplot(ggdf_prox_Th[ggdf_prox_Th$funcmarker==t_funcmarkers[i],], 
                aes(x=Th_close, y=expression, fill=Th_close))+
    geom_violin()+
    ggtitle(paste0(t_funcmarkers[i]," in Tc"))+
    xlab(expression(paste('Proximity to Th (<20',mu,'m)',sep="")))+
    ylab('expression (MMI)')+
    theme(
      axis.ticks = element_line(linewidth=0.25, color="black"),
      axis.line = element_line(linewidth=0.25, color="black"),
      axis.text.y = element_text(size=8, color='black'),
      axis.text.x = element_blank(),
      axis.title = element_text(size=8, color='black'),
      legend.key.size = unit(0.75,'lines'),
      panel.background = element_blank(),
      panel.border = element_rect(fill=NA, color="black",linewidth=0.25)
    )+
    scale_y_continuous(transform="sqrt",
                       expand = expansion(mult = c(0.05, 0.15)))+
    stat_summary(fun = "mean",
                 geom = "crossbar", 
                 width = 0.4,
                 linewidth = 0.1,
                 position = position_dodge(0.9),
                 colour = "black")+
    stat_compare_means(
      aes(label = ifelse(..p.signif.. == "", "", paste0(..p.format.., " ", ..p.signif..))),
      label.x = 1.4,
      size = 2,         # Increase size of the p-value labels
      color = "black",  # Change color of the p-value labels
      hide.ns = TRUE) 
  print(ggp)
}
dev.off()

#Densities 
tcell_CD45RO_exp <- ggdf_prox %>%
  group_by(DC_close, funcmarker) %>%
  summarise(total_tcell_exp = sum(expression, na.rm = TRUE)) %>%
  arrange(DC_close, funcmarker)

tcell_CD45RO_exp <- drop_na(tcell_CD45RO_exp)
print(tcell_CD45RO_exp)

tcell_th_dist <- ggdf_prox %>%
  group_by(Th_close) %>%
  summarise(total_tcell_exp = sum(expression, na.rm = TRUE))

tcell_th_dist <- drop_na(tcell_th_dist)
print(tcell_th_dist)



