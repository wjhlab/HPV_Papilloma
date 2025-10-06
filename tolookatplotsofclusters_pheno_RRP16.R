#unannotated - subclusters
expr0<-data.frame(data_full[, c(union(subtype_markers,functional_markers),"CellId","X_coord","Y_coord")],
                  cluster=data_full$cluster,
                  sample_id=data_full$sample_id)

#unannotated - subclusters
expr0<-data.frame(data_DC[, c(union(subtype_markers,functional_markers),"CellId","X_coord","Y_coord")],
                  cluster=data_DC$cluster,
                  sample_id=data_DC$sample_id)

expr0<-data.frame(data_DC[, c(union(subtype_markers,functional_markers),"CellId","X_coord","Y_coord")],
                  cluster=data_DC$cluster1m,
                  sample_id=data_DC$sample_id)

#annotated cluster1m
expr0<-data.frame(data_full[, c(union(subtype_markers,functional_markers),"CellId","X_coord","Y_coord")],
                  cluster=data_full$cluster1m,
                  sample_id=data_full$sample_id)

#annotated cluster1m
expr0<-data.frame(data_immune[, c(union(subtype_markers,functional_markers),"CellId","X_coord","Y_coord")],
                  cluster=data_immune$cluster1m,
                  sample_id=data_immune$sample_id)

#put data into a new dataframe
clusterdf <- as.data.frame(expr0)
clusterdf_plot <- clusterdf[,c("X_coord","Y_coord","cluster","sample_id")]

## Selecting clusters (choose output cell cluster type for 1:50 vs merged)
#annotated
clus <- c("DC",
          "Gran",
          "Mac",
          "Stroma",
          "ThAcv_I",
          "ThAcv_II",
          "ThM_TCF1+",
          "ThProlif",
          "Treg",
          "Tc",
          "Tc_CD39+",
          "Tc_TCF1+",
          "TcProlif",
          "TcAcv_I",
          "TcAcv_II",
          "TcAcv_III",
          "TcM",
          "Tumor",
          "Tumor_Prolif",
          "UA")

#unannotated
clus <- c(1:length(unique(data_DC$cluster1m)))
clus <-c("DC", "UA")

#clusterdf_plot <- clusterdf_plot[clusterdf_plot$cluster %nin% c("Stroma", "Tumor", "UA"),]

pdf(file="clusterviz_annotated_DC.pdf", width=16, height=18)
for (i in 1:length(clus)){
  # Visualize merged clusters
  clusterdf_merged_plot <- clusterdf_plot[clusterdf_plot$cluster==clus[i],]
  # Visualize 1:50 clusters
  ## clusterdf_plot_subset <- clusterdf_plot[clusterdf_plot$cluster==24,]
  cluster_plot <- ggplot(data=clusterdf_merged_plot, aes(x=X_coord, y = Y_coord)) +
    geom_point(size = 0.001) +
    facet_wrap(~ sample_id, ncol=4) +
    xlim(0, NA)+
    ylim(0, NA)+
    labs(
      x = "X",
      y = "Y",
      title = clus[i])
  cluster_plot_styled <- cluster_plot + theme_bw() +
    theme(
      plot.title = element_text(face = "bold", size = 24, colour = "black"),
      axis.ticks = element_line(colour = "grey70", size = 0.2),
      panel.grid.major = element_line(colour = "grey70", size = 0.2),
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "black", color = "black", linewidth = 1),
      strip.text = element_text(face = "bold", size = 10,color = "white")
    )
  print(cluster_plot_styled)
}
dev.off()

