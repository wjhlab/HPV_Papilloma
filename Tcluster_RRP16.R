#T cell sub clusters=======
data_T <- data_immune[data_immune$cluster %in% c(26),]
data_T_expr <- data.matrix(asinh(data_T[,Tmarkers]/0.8))

rng <- colQuantiles(data_T_expr, probs = c(0.05, 0.95))
data_T_expr01 <- t((t(data_T_expr) - rng[, 1]) / (rng[, 2] - rng[, 1]))
data_T_expr01[data_T_expr01 < 0] <- 0; data_T_expr01[data_T_expr01 > 1] <- 1;data_T_expr01 <-data_T_expr01[,Tmarkers]


set.seed(1234)
phenographout_immune<-Rphenograph(data_T_expr01)
data_T$cluster<-factor(membership(phenographout_immune[[2]]))
cluster_mean <- data.frame(data_T_expr01, cluster = data_T$cluster, check.names = FALSE) %>%
  group_by(cluster) %>% summarize_all(list(mean))
cluster_mean_mat<-as.matrix(cluster_mean[,Tmarkers])
cluster_scaled<-t(scale(t(cluster_mean_mat)))
rownames(cluster_scaled)<-1:nrow(cluster_scaled)

#save as RDS file
t_data <- list(data_T, data_T_expr, data_T_expr01)
saveRDS(t_data2, "t_data.RDS")
t_data<-readRDS("t_data.RDS")
data_T <- data.frame(t_data[1])

#save as RDS file - these are broad annotations for visualizing in biological clusters ONLY
t_data2 <- list(data_T, data_T_expr, data_T_expr01)
saveRDS(t_data2, "t_data2.RDS")
t_data2<-readRDS("t_data2.RDS")
data_T <- data.frame(t_data[1])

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
                       as.vector(table(data_T$cluster)),
                       gp = gpar(fill=colorassigned),
                       border = F,
                       bar_width = 0.75, 
                       width = unit(2,"cm")))


pdf("clusterheatmap_T.pdf",width=10,height=8)
Heatmap(cluster_scaled,
        column_title="Phenograph T Clusters",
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



clusterMergeFile = paste0(work,"/Config/merge_t.xlsx") #create dummy merger numbers prior to annotation
cluster_merging <- read_excel(clusterMergeFile)

clusterlevels=c("Th_TCF1_CD39",
                "Treg",
                "TcProlif",
                "Tc_TCF1",
                "TcAcv_I",
                "TcAcv_II")

clusterlevels2=c("Th","Tc")



colorassigned<-kovesi.rainbow_bgyrm_35_85_c69(length(unique(cluster_merging$new_cluster)))
clusternames<-clusterlevels
names(colorassigned)<-clusternames
mm1 <- match(data_T$cluster, cluster_merging$original_cluster)
data_T$cluster1m <- cluster_merging$new_cluster[mm1]

cluster_mean_merged <- data.frame(data_T_expr01, cluster = data_T$cluster1m, check.names = FALSE) %>%
  group_by(cluster) %>% summarize_all(list(mean))

cluster_mean_merged_mat<-as.matrix(cluster_mean_merged[,Tmarkers])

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
    as.vector(table(data_T$cluster1m)),
    gp = gpar(fill=colorassigned),
    border = F,
    bar_width = 0.75, 
    width = unit(2,"cm")))

pdf("clusterheatmap_TMerged.pdf",width=10,height=4)
Heatmap(cluster_scaled_merged[clusterlevels,],
        column_title="Phenograph Merged T Clusters",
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
