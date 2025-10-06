#right now biological cluster is "data_immune". copy as "data_full" so the script itself does not have to be changed
rm(data_full) 
data_full <- data_immune

####T cell subcluster to global cluster################
th_data<-readRDS("th_data.RDS")
data_immune <- data.frame(th_data[1])
#Create cluster column + consistent IDs to merge subcluster into global cluster
data_immune$cluster2m <- data_immune$cluster1m
data_immune <- data_immune %>% mutate(samp_cellid = paste(sample_id, CellId, sep='_'))

#Create cluster column + consistent IDs to merge subcluster into global cluster
data_full$cluster2m <- data_full$cluster1m
data_full <- data_full %>% mutate(samp_cellid = paste(sample_id, CellId, sep='_'))

#check t cell subcluster cellIDs are mutually exclusive, sum should be zero
data_full_clean <- data_full[data_full$cluster2m != "Th",]
test_immune <- data_immune$samp_cellid %in% data_full_clean$samp_cellid
sum(test_immune)

#merge t cell subcluster annotations into global clusters
data_full[data_full$samp_cellid %in% data_immune$samp_cellid, c("samp_cellid", "cluster2m")] <- data_immune[data_immune$samp_cellid %in% data_full$samp_cellid, c("samp_cellid","cluster2m")]

#QC !!!!!!!!!!!
sum(data_full$samp_cellid %in% data_immune$samp_cellid)
sum(data_immune$samp_cellid %in% data_full$samp_cellid)
cuties <- unique(data_immune$samp_cellid)
noncuties <- data_full[data_full$samp_cellid %in% cuties,]
unique(noncuties$cluster2m)
unique(noncuties$cluster)
nrow(noncuties)
nrow(data_immune)
data_full_th <- data_full
unique(data_full_th$cluster2m)

####Tc cell subcluster to global cluster##################
tc_data<-readRDS("tc_data.RDS")
data_immune <- data.frame(tc_data[1])
#Create cluster column + consistent IDs to merge subcluster into global cluster
data_immune$cluster2m <- data_immune$cluster1m
data_immune <- data_immune %>% mutate(samp_cellid = paste(sample_id, CellId, sep='_'))

#Create cluster column + consistent IDs to merge subcluster into global cluster
data_full$cluster3m <- data_full$cluster2m

#check t cell subcluster cellIDs are mutually exclusive, sum should be zero
data_full_clean <- data_full[data_full$cluster3m %nin% c("Tc"),]
test_immune <- data_immune$samp_cellid %in% data_full_clean$samp_cellid
sum(test_immune)

#merge t cell subcluster annotations into global clusters - now it is putting in cluster2m of tc clusters into cluster 3m of global clusters
data_full[data_full$samp_cellid %in% data_immune$samp_cellid, c("samp_cellid", "cluster3m")] <- data_immune[data_immune$samp_cellid %in% data_full$samp_cellid, c("samp_cellid","cluster2m")]

#QC !!!!!!!!!!!
sum(data_full$samp_cellid %in% data_immune$samp_cellid)
sum(data_immune$samp_cellid %in% data_full$samp_cellid)
cuties <- unique(data_immune$samp_cellid)
noncuties <- data_full[data_full$samp_cellid %in% cuties,]
unique(noncuties$cluster3m)
unique(noncuties$cluster)
nrow(noncuties)
nrow(data_immune)

data_full_th_tc <- data_full
unique(data_full_th_tc$cluster3m)

####T Pan cell subcluster to global cluster###############
T_data<-readRDS("t_data.RDS")
data_immune <- data.frame(T_data[1])
#Create cluster column + consistent IDs to merge subcluster into global cluster
data_immune$cluster2m <- data_immune$cluster1m
data_immune <- data_immune %>% mutate(samp_cellid = paste(sample_id, CellId, sep='_'))

#Create cluster column + consistent IDs to merge subcluster into global cluster
data_full$cluster4m <- data_full$cluster3m

#check T_pan subcluster cellIDs are mutually exclusive, sum should be zero
data_full_clean <- data_full[data_full$cluster4m %nin% c("T_Pan"),]
test_immune <- data_immune$samp_cellid %in% data_full_clean$samp_cellid
sum(test_immune)

#merge T_pan subcluster annotations into global clusters - now it is putting in cluster2m of T_pan clusters into cluster 4m of global clusters
data_full[data_full$samp_cellid %in% data_immune$samp_cellid, c("samp_cellid", "cluster4m")] <- data_immune[data_immune$samp_cellid %in% data_full$samp_cellid, c("samp_cellid","cluster2m")]

#QC !!!!!!!!!!!
sum(data_full$samp_cellid %in% data_immune$samp_cellid)
sum(data_immune$samp_cellid %in% data_full$samp_cellid)
cuties <- unique(data_immune$samp_cellid)
noncuties <- data_full[data_full$samp_cellid %in% cuties,]
unique(noncuties$cluster4m)
unique(noncuties$cluster)
nrow(noncuties)
nrow(data_immune)

data_full_th_tc_t <- data_full
unique(data_full_th_tc_t$cluster4m)



####DC cell subcluster to global cluster###############
DC_data<-readRDS("DC_data.RDS")
data_immune <- data.frame(DC_data[1])
#Create cluster column + consistent IDs to merge subcluster into global cluster
data_immune$cluster2m <- data_immune$cluster1m
data_immune <- data_immune %>% mutate(samp_cellid = paste(sample_id, CellId, sep='_'))

#Create cluster column + consistent IDs to merge subcluster into global cluster
data_full$cluster5m <- data_full$cluster4m

#check DC subcluster cellIDs are mutually exclusive, sum should be zero
data_full_clean <- data_full[data_full$cluster5m %nin% c("DC"),]
test_immune <- data_immune$samp_cellid %in% data_full_clean$samp_cellid
sum(test_immune)

#merge DC subcluster annotations into global clusters - now it is putting in cluster2m of DC clusters into cluster 5m of global clusters
data_full[data_full$samp_cellid %in% data_immune$samp_cellid, c("samp_cellid", "cluster5m")] <- data_immune[data_immune$samp_cellid %in% data_full$samp_cellid, c("samp_cellid","cluster2m")]

#QC !!!!!!!!!!!
sum(data_full$samp_cellid %in% data_immune$samp_cellid)
sum(data_immune$samp_cellid %in% data_full$samp_cellid)
cuties <- unique(data_immune$samp_cellid)
noncuties <- data_full[data_full$samp_cellid %in% cuties,]
unique(noncuties$cluster5m)
unique(noncuties$cluster)
nrow(noncuties)
nrow(data_immune)

data_full_th_tc_t_dc <- data_full
unique(data_full_th_tc_t_dc$cluster4m)


#save full data_full df and cleaned up data_full df
data_full_allclusterm <- data_full
cols_remove <- c("cluster1m", "cluster2m", "cluster3m", "cluster4m", "samp_cellid")
global_data_cleaned <- data_full[, !(colnames(data_full) %in% cols_remove)]
colnames(global_data_cleaned)[colnames(global_data_cleaned) == 'cluster5m'] <- 'cluster1m'
global_data_combined <- list(global_data_cleaned, data_full_allclusterm)
saveRDS(global_data_combined, "global_data_combined.RDS")









#FOR DC ONLY ONTO GLOBAL BROAD ANNOTATIONS
####DC cell subcluster to global cluster###############
DC_data<-readRDS("DC_data.RDS")
data_immune <- data.frame(DC_data[1])
#Create cluster column + consistent IDs to merge subcluster into global cluster
data_immune$cluster2m <- data_immune$cluster1m
data_immune <- data_immune %>% mutate(samp_cellid = paste(sample_id, CellId, sep='_'))

#Create cluster column + consistent IDs to merge subcluster into global cluster
data_full$cluster2m <- data_full$cluster1m
data_full <- data_full %>% mutate(samp_cellid = paste(sample_id, CellId, sep='_'))

#check DC subcluster cellIDs are mutually exclusive, sum should be zero
data_full_clean <- data_full[data_full$cluster2m %nin% c("DC"),]
test_immune <- data_immune$samp_cellid %in% data_full_clean$samp_cellid
sum(test_immune)

#merge DC subcluster annotations into global clusters - now it is putting in cluster2m of DC clusters into cluster 4m of global clusters
data_full[data_full$samp_cellid %in% data_immune$samp_cellid, c("samp_cellid", "cluster2m")] <- data_immune[data_immune$samp_cellid %in% data_full$samp_cellid, c("samp_cellid","cluster2m")]

#QC !!!!!!!!!!!
sum(data_full$samp_cellid %in% data_immune$samp_cellid)
sum(data_immune$samp_cellid %in% data_full$samp_cellid)
cuties <- unique(data_immune$samp_cellid)
noncuties <- data_full[data_full$samp_cellid %in% cuties,]
unique(noncuties$cluster2m)
unique(noncuties$cluster)
nrow(noncuties)
nrow(data_immune)

cols_remove <- c("cluster1m", "cluster3m","cluster4m","cluster5m","samp_cellid")
global_data_DCcleaned <- data_full[, !(colnames(data_full) %in% cols_remove)]
colnames(global_data_DCcleaned)[colnames(global_data_DCcleaned) == 'cluster2m'] <- 'cluster1m'
global_data_DCcleaned
saveRDS(global_data_DCcleaned, "global_data_DCcleaned.RDS")

#FOR T PAN T CELL CLUSTERS ONLY ONTO GLOBAL BROAD ANNOTATIONS THAT HAVE CLEANED DC CLUSTERS
####T PAN cell subcluster to global cluster+cleaned DC###############
data_full<-readRDS("global_data_DCcleaned.RDS")

T_data<-readRDS("t_data2.RDS")
data_immune <- data.frame(T_data[1])
#Create cluster column + consistent IDs to merge subcluster into global cluster
data_immune$cluster2m <- data_immune$cluster1m
data_immune <- data_immune %>% mutate(samp_cellid = paste(sample_id, CellId, sep='_'))

#Create cluster column + consistent IDs to merge subcluster into global cluster
data_full$cluster2m <- data_full$cluster1m
data_full <- data_full %>% mutate(samp_cellid = paste(sample_id, CellId, sep='_'))

#check T_pan subcluster cellIDs are mutually exclusive, sum should be zero
data_full_clean <- data_full[data_full$cluster2m %nin% c("T_Pan"),]
test_immune <- data_immune$samp_cellid %in% data_full_clean$samp_cellid
sum(test_immune)

#merge DC subcluster annotations into global clusters - now it is putting in cluster2m of T_pan clusters into cluster 2m of global clusters
data_full[data_full$samp_cellid %in% data_immune$samp_cellid, c("samp_cellid", "cluster2m")] <- data_immune[data_immune$samp_cellid %in% data_full$samp_cellid, c("samp_cellid","cluster2m")]

#QC !!!!!!!!!!!
sum(data_full$samp_cellid %in% data_immune$samp_cellid)
sum(data_immune$samp_cellid %in% data_full$samp_cellid)
cuties <- unique(data_immune$samp_cellid)
noncuties <- data_full[data_full$samp_cellid %in% cuties,]
unique(noncuties$cluster2m)
unique(noncuties$cluster)
nrow(noncuties)
nrow(data_immune)

cols_remove <- c("cluster1m", "samp_cellid")
global_data_DC_TPancleaned <- data_full[, !(colnames(data_full) %in% cols_remove)]
colnames(global_data_DC_TPancleaned)[colnames(global_data_DC_TPancleaned) == 'cluster2m'] <- 'cluster1m'
global_data_DC_TPancleaned
saveRDS(global_data_DC_TPancleaned, "global_data_DC_TPancleaned.RDS")

