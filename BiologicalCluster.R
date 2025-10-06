#DC cell sub clusters=======
data_immune <- data_full[data_full$cluster %in% c(2,3,4,7,12,13,14,16,19,21,22,24,26,28,32,33,36,38,39,40,42,43,44,45),]
data_immune_expr <- data.matrix(asinh(data_immune[,subtype_markers]/0.8))

rng <- colQuantiles(data_immune_expr, probs = c(0.01, 0.99))
data_immune_expr01 <- t((t(data_immune_expr) - rng[, 1]) / (rng[, 2] - rng[, 1]))
data_immune_expr01[data_immune_expr01 < 0] <- 0; data_immune_expr01[data_immune_expr01 > 1] <- 1;data_immune_expr01 <-data_immune_expr01[,subtype_markers]


set.seed(1234)
phenographout_immune<-Rphenograph(data_immune_expr01)
data_immune$cluster<-factor(membership(phenographout_immune[[2]]))
cluster_mean <- data.frame(data_immune_expr01, cluster = data_immune$cluster, check.names = FALSE) %>%
  group_by(cluster) %>% summarize_all(list(mean))
cluster_mean_mat<-as.matrix(cluster_mean[,subtype_markers])
cluster_scaled<-t(scale(t(cluster_mean_mat)))
rownames(cluster_scaled)<-1:nrow(cluster_scaled)

#save as RDS file
biological_data <- list(data_immune, data_immune_expr, data_immune_expr01)
saveRDS(biological_data, "biological_data.RDS")
biological_data<-readRDS("biological_data.RDS")
data_immune <- data.frame(biological_data[1])
data_immune_expr <- data.frame(biological_data[2])
data_immune_expr01 <- data.frame(biological_data[3])

## Annotation for the original clusters
annotation_row <- data.frame(Cluster = factor(cluster_mean$cluster))
rownames(annotation_row) <- rownames(cluster_mean)
color_clusters1 <- kovesi.rainbow_bgyrm_35_85_c69(nlevels(annotation_row$Cluster))
names(color_clusters1) <- levels(annotation_row$Cluster)
annotation_colors <- list(Cluster = color_clusters1)

## Colors for the heatmap
legend_breaks = seq(from = 0, to = 1, by = 0.2)
colorassigned<-kovesi.rainbow_bgyrm_35_85_c69(length(unique(cluster_mean$cluster)))
names(colorassigned)<- sort(unique(cluster_mean$cluster))
color_list = list(clusters=colorassigned)
color_list_byoriginal = colorassigned[match((cluster_mean$cluster),names(colorassigned))]

rAbar<-rowAnnotation(clusters=cluster_mean$cluster,
                     col=color_list,
                     gp = gpar(col = "white", lwd = .5),
                     counts= anno_barplot(
                       as.vector(table(data_immune$cluster)),
                       gp = gpar(fill=colorassigned),
                       border = F,
                       bar_width = 0.75, 
                       width = unit(2,"cm")))


pdf("clusterheatmap_biological.pdf",width=10,height=8)
Heatmap(cluster_scaled,
        column_title="Phenograph Clusters",
        name = "scaled",
        col=rev(brewer.rdbu(100)),
        cluster_columns = T,
        cluster_rows = T,
        border = NA,
        rect_gp = gpar(col = "white", lwd = .5),
        right_annotation = rAbar,
        show_row_names = T,
        row_names_gp = gpar(fontsize=7),
        column_names_gp = gpar(fontsize=10),
        heatmap_legend_param = list(at=seq(from = round(min(cluster_scaled)), to = round(max(cluster_scaled)))),
        width = ncol(cluster_scaled)*unit(4, "mm"), 
        height = nrow(cluster_scaled)*unit(4, "mm"))
dev.off() 



clusterMergeFile = paste0(work,"/Config/merge_bio.xlsx") #create dummy merger numbers prior to annotation
cluster_merging <- read_excel(clusterMergeFile)

clusterlevels=c("DC",
                "Gran",
                "Mac",
                "Pap",
                "Pap_Prolif",
                "T_Pan",
                "Tc",
                "Th",
                "Vasc",
                "UA")



colorassigned<-kovesi.rainbow_bgyrm_35_85_c69(length(unique(cluster_merging$new_cluster)))
clusternames<-clusterlevels
names(colorassigned)<-clusternames
mm1 <- match(data_immune$cluster, cluster_merging$original_cluster)
data_immune$cluster1m <- cluster_merging$new_cluster[mm1]

cluster_mean_merged <- data.frame(data_immune_expr01, cluster = data_immune$cluster1m, check.names = FALSE) %>%
  group_by(cluster) %>% summarize_all(list(mean))

cluster_mean_merged_mat<-as.matrix(cluster_mean_merged[,subtype_markers])

cluster_scaled_merged<-t(scale(t(cluster_mean_merged_mat)))

rownames(cluster_scaled_merged)<-1:nrow(cluster_scaled_merged)

## Annotation for the merged clusters

if(!is.null(clusterMergeFile)){
  ifelse(grepl(clusterMergeFile,pattern='.xls'),cluster_merging <- read_excel(clusterMergeFile),cluster_merging <- read.csv(clusterMergeFile,header = TRUE))
  cluster_merging$new_cluster <- factor(cluster_merging$new_cluster)
  annotation_row$Merged <- cluster_merging$new_cluster
  color_clusters2 <- kovesi.rainbow_bgyrm_35_85_c69(nlevels(annotation_row$Merged))
  names(color_clusters2) <- levels(cluster_merging$new_cluster)
  annotation_colors$Merged <- color_clusters2
}

## Colors for the heatmap

legend_breaks = seq(from = 0, to = 1, by = 0.2)
####
clusternames<-clusterlevels
####
colorassigned<-kovesi.rainbow_bgyrm_35_85_c69(length(clusternames))

names(colorassigned)<-clusternames
####
rownames(cluster_scaled_merged)<-cluster_mean_merged$cluster

color_list = list(clusters=colorassigned)

color_list_byoriginal = colorassigned[match(unique(cluster_merging$new_cluster),names(colorassigned))]

cp<-rowAnnotation(#clusters=clusternames,
  col=color_list,
  gp = gpar(col = "white", lwd = .5),
  counts= anno_barplot(
    as.vector(table(data_immune$cluster1m)),
    gp = gpar(fill=colorassigned),
    border = F,
    bar_width = 0.75, 
    width = unit(2,"cm")))

pdf("clusterheatmap_BiologicalMerged.pdf",width=10,height=4)
Heatmap(cluster_scaled_merged[clusterlevels,],
        column_title="Phenograph Merged Biological Clusters",
        name = "scaled",
        col=rev(brewer.rdbu(100)),
        cluster_columns = T,
        cluster_rows = F,
        border = NA,
        rect_gp = gpar(col = "white", lwd = .5),
        right_annotation = cp,
        show_row_names = T,
        row_names_gp = gpar(fontsize=7),
        column_names_gp = gpar(fontsize=10),
        heatmap_legend_param = list(at=seq(from = round(min(cluster_scaled)), to = round(max(cluster_scaled)))),
        width = ncol(cluster_scaled_merged)*unit(4, "mm"), 
        height = nrow(cluster_scaled_merged)*unit(4, "mm"))
dev.off()
####Abundance plots======
counts_table<-table(data_immune$cluster, data_immune$sample_id)
props_table <- t(t(counts_table) / colSums(counts_table)) * 100
counts <- as.data.frame.matrix(counts_table)
props <-as.data.frame.matrix(props_table)

#created dummy column
areas <- tibble(sample_id=colnames(counts))

#Densities
raw_areas <- read_xlsx(paste0(work,'/Config/area.xlsx'))
areas$TotalArea <- raw_areas$TotalArea[match(areas$sample_id, raw_areas$sample_id)]
densities <- t(t(counts)/areas$TotalArea)

write.csv(counts,'counts.csv')
write.csv(props,'props.csv')
write.csv(densities, 'densities.csv')

ggdf <- melt(data.frame(cluster = rownames(props), props, check.names = FALSE),
             id.vars = "cluster", value.name = "proportion", 
             variable.name = "sample_id")
ggdf$sample_id <- factor(ggdf$sample_id, levels=samplevels)
ggdf$case <- factor(md$Case[match(ggdf$sample_id,md$sample_id)], levels=caselevels)
ggdf$timepoint <- factor(md$Timepoint[match(ggdf$sample_id,md$sample_id)], levels=timepointlevels)

#Density dataframe
ggdfd <- melt(data.frame(cluster = rownames(densities), densities, check.names = FALSE),
              id.vars = "cluster", value.name = "densities", 
              variable.name = "sample_id")
ggdfd$sample_id <- factor(ggdf$sample_id, levels=samplevels)
ggdfd$case <- factor(md$Case[match(ggdfd$sample_id,md$sample_id)], levels=caselevels)
ggdfd$timepoint <- factor(md$Timepoint[match(ggdfd$sample_id,md$sample_id)], levels=timepointlevels)

#plot box plots
#% CELLS
ggp2<-ggplot(ggdfd,aes(x=timepoint,y=densities,fill=timepoint))+
  geom_boxplot(outlier.shape=NA, lwd=0.5)+
  geom_jitter(width=0.2)+
  scale_shape_manual(values=c(1:10,1:18,1:8))+
  facet_wrap(~cluster,ncol=8,scales="free")+
  ylab("Density (# of cells per mm^2)")+
  theme(axis.text.x = element_blank(),
        axis.text.y = element_text(size=10, color="black"),
        axis.title.x = element_blank(),
        axis.line.x = element_line(size=0.25, color="black"),
        axis.line.y = element_line(size=0.25, color="black"),
        axis.ticks.x = element_blank(),
        axis.title.y = element_text(size=12, color="black"),
        strip.background = element_rect(fill=NA),
        strip.text = element_text(size=7, color="black"),
        panel.background = element_rect(fill="white"),
        legend.title = element_blank(),
        legend.key.size = unit(2,'lines'),
        legend.text = element_text(size=8),
        legend.key = element_rect(fill="white"),
        strip.text.x = element_text(size = 11)
  )
pdf('Density_box_unannotated.pdf',width=14,height=10)
ggp2
dev.off()


####Abundance plots======
counts_table_m<-table(data_immune$cluster1m, data_immune$sample_id)
props_table_m <- t(t(counts_table_m) / colSums(counts_table_m)) * 100
counts_m <- as.data.frame.matrix(counts_table_m)
props_m <-as.data.frame.matrix(props_table_m)

#created dummy column
areas <- tibble(sample_id=colnames(counts_m))

#Densities
raw_areas <- read_xlsx(paste0(work,'/Config/area.xlsx'))
areas$TotalArea <- raw_areas$TotalArea[match(areas$sample_id, raw_areas$sample_id)]
densities_m <- t(t(counts_m)/areas$TotalArea)


ggdf <- melt(data.frame(cluster = rownames(props_m), props_m, check.names = FALSE),
             id.vars = "cluster", value.name = "proportion", 
             variable.name = "sample_id")
ggdf$sample_id <- factor(ggdf$sample_id, levels=samplevels)
ggdf$timepoint <- factor(md$Timepoint[match(ggdf$sample_id,md$sample_id)], levels=timepointlevels)

#Density dataframe
ggdfd <- melt(data.frame(cluster = rownames(densities_m), densities_m, check.names = FALSE),
              id.vars = "cluster", value.name = "densities_m", 
              variable.name = "sample_id")
ggdfd$sample_id <- factor(ggdf$sample_id, levels=samplevels)
ggdfd$timepoint <- factor(md$Timepoint[match(ggdfd$sample_id,md$sample_id)], levels=timepointlevels)


#plot box plots
#% CELLS
ggp2<-ggplot(ggdf,aes(x=timepoint,y=proportion,fill=timepoint))+
  geom_boxplot(outlier.shape=NA, lwd=0.25)+
  geom_jitter(width=0.2)+
  scale_shape_manual(values=c(1:10,1:18,1:8))+
  facet_wrap(~cluster,ncol=4,scales="free")+
  ylab("Abundance (% of total cells)")+
  theme(axis.text.x = element_blank(),
        axis.text.y = element_text(size=10, color="black"),
        axis.title.x = element_blank(),
        axis.line.x = element_line(size=0.25, color="black"),
        axis.line.y = element_line(size=0.25, color="black"),
        axis.ticks.x = element_blank(),
        axis.title.y = element_text(size=12, color="black"),
        strip.background = element_rect(fill=NA),
        strip.text = element_text(size=7, color="black"),
        panel.background = element_rect(fill="white"),
        legend.title = element_blank(),
        legend.key.size = unit(2,'lines'),
        legend.text = element_text(size=8),
        legend.key = element_rect(fill="white"),
        strip.text.x = element_text(size = 11)
  )
pdf('Abundance_box_comb_merged_stats+.pdf',width=7,height=7)
ggp2
dev.off()

ggp2<-ggplot(ggdfd,aes(x=timepoint,y=densities_m,fill=timepoint))+
  geom_boxplot(outlier.shape=NA, lwd=0.25)+
  geom_jitter(width=0.2)+
  scale_shape_manual(values=c(1:10,1:18,1:8))+
  facet_wrap(~cluster,ncol=4,scales="free")+
  ylab("Density (# of cells per mm^2)")+
  theme(axis.text.x = element_blank(),
        axis.text.y = element_text(size=10, color="black"),
        axis.title.x = element_blank(),
        axis.line.x = element_line(size=0.25, color="black"),
        axis.line.y = element_line(size=0.25, color="black"),
        axis.ticks.x = element_blank(),
        axis.title.y = element_text(size=12, color="black"),
        strip.background = element_rect(fill=NA),
        strip.text = element_text(size=7, color="black"),
        panel.background = element_rect(fill="white"),
        legend.title = element_blank(),
        legend.key.size = unit(2,'lines'),
        legend.text = element_text(size=8),
        legend.key = element_rect(fill="white"),
        strip.text.x = element_text(size = 11)
  )
pdf('Density_box_merged.pdf',width=7,height=7)
ggp2
dev.off()


####Line Plot#####
##LOAD CLEANED DC AND T PAN clustered BROAD BIOLOGICAL CLUSTER ANNOTATION RDS
data_immune <- readRDS("global_data_DC_TPancleaned.RDS")

lpclusterlevels=c("DC",
                  "Gran",
                  "Mac",
                  "Tc",
                  "Th",
                  "Pap_Prolif",
                  "Pap",
                  "Vasc",
                  "UA")
lpclusterlevels2=c("DC",
                  "Gran",
                  "Mac",
                  "Tc",
                  "Th",
                  "Pap_Prolif",
                  "Pap",
                  "Vasc")

#here pan_T cluster was excluded as it wouldn't show as CD4/CD8 in broad biological clusters

lpdf <- ggdfd %>% group_by(cluster, timepoint) %>% summarize_at(vars(densities_m), funs(mean))
lpdf$cluster <- factor(lpdf$cluster, levels=lpclusterlevels)
lpdf <- lpdf[lpdf$cluster!="UA",]
colorassigned2<-kovesi.rainbow_bgyrm_35_85_c69(8)
names(colorassigned2) <-lpclusterlevels2

T_DC_df <- ggdfd %>% group_by(cluster, timepoint) %>% summarize_at(vars(densities_m), funs(mean))
T_DC_df <- T_DC_df[T_DC_df$cluster %in% c("Tc", "Th", "DC"),]


lp <- ggplot (data=lpdf, aes(x=timepoint, y = densities_m, group = cluster, colour = cluster)) +
  geom_line(size = 0.75)+
  #geom_point(size = 2)+
  #facet_wrap(~cluster, scales = "free")+
  labs(
    x = "Timepoint",
    y = "# over Tissue Area (mm²)",
    title = "Cell Cluster Densities over Time",
    group = "Cluster"
  )+
  #scale_color_manual(name = "Cluster", values = colorassigned2)+
  scale_y_sqrt(expand = expansion(mult = c(0.05, 0.15)))
#stat_compare_means(comparisons = list(c("PreTx", "OnTx")),
#paired=T,
#method = "t.test",
#label = "p.format",
#label.x = 1.4,
#label.y.npc="top",
#hide.ns = T,
#size=5)

## Line Plot Aesthetics

lp_styled <- lp + theme_bw() +
  theme(
    plot.title = element_text(face = "bold", size = 18, colour = "black"),
    axis.ticks = element_line(colour = "grey70", size = 0.2),
    panel.grid.major = element_line(colour = "grey70", size = 0.2),
    panel.grid.minor = element_blank(),
    strip.background = element_blank(), #element_rect(fill = "black", color = "black", size = 1),
    strip.text = element_text(face = "bold", size = 12,color = "black"),
    legend.background = element_rect(fill = "white", colour = "white"),
  )
pdf('Line_Plot_merged2.pdf',width=6,height=4);lp_styled;
dev.off()


