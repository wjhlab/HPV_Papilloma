####PART 4 DISTANCE RELATIONSHIPS

rm(list = ls())
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
work<-getwd()

####REQUIRED LIBRARIES####
library(readxl)
library(stringr)
#library(matrixcalc)
library(matrixStats)
library(Hmisc)
library(reshape2)
library(dplyr)
library(multcomp)
library(flowCore)
library(sf)
library(limma)
library(corrplot)
library(packcircles)
library(cowplot)
library(ggplot2)
library(ggpubr)
library(ggridges)
library(gridExtra)
library(igraph)
library(qgraph)
library(circlize)
library(scales)
library(RColorBrewer)
library(ComplexHeatmap)
library(pheatmap)
library(pals)
library(basetheme)
library(spatstat)

####LOAD DATA FROM PRIOR SETUP SCRIPT####

output<-readRDS("global_data_combined.RDS")

data_full<-readRDS("data_w_annos_RRP16.rds")


##Levels
#Set up levels ======
samplevels=c("RRP16_C0_1",
             "RRP16_C0_2",
             "RRP16_C12_1",
             "RRP16_C12_2",
             "RRP16_C12_3",
             "RRP16_C12_4",
             "RRP16_C16_1",
             "RRP16_C16_2",
             "RRP16_C16_3",
             "RRP16_C16_4",
             "RRP16_C20_1",
             "RRP16_C20_2",
             "RRP16_C20_3",
             "RRP16_C20_4",
             "RRP16_C24_1",
             "RRP16_C24_2",
             "RRP16_C24_3",
             "RRP16_C24_4",
             "RRP16_C28_1",
             "RRP16_C28_2",
             #"RRP16_C28_3S", excluded due to inconsistent data format and poor DNA staining
             "RRP16_C32_1",
             "RRP16_C32_2",
             "RRP16_C32_3",
             "RRP16_C32_4",
             "RRP16_C4_1",
             "RRP16_C4_2",
             "RRP16_C4_3")

timepointlevels=c("C0", "C4", "C12", "C16", "C20", "C24", "C28", "C32")

caselevels=c("RRP16")

#full subcluster+global clustr levels
clusterlevels=c("DC",
                "Gran",
                "Mac",
                "ThProlif",
                "Th_TCF1",
                "Th_TCF1_CD39",
                "Th_CD39",
                "ThAcv_I",
                "ThAcv_II",
                "Treg",
                "TcProlif",
                "Tc_TCF1",
                "Tc_CD39",
                "TcAcv_I",
                "TcAcv_II",
                "Pap",
                "Pap_Prolif",
                "Vasc",
                "UA")


##colors
cbbPalette <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7")
colorassigned<-kovesi.rainbow_bgyrm_35_85_c69(length(unique(data_full$cluster1m)))
hex <- hue_pal()(9)
colorassignedbroad <- c(rep(hex[1],1), #DC - myl
                        rep(hex[1],1), #Gran - myl
                        rep(hex[1],1), #Mac - myl
                        rep(hex[2],12), #T cells - lym
                        rep(hex[3],2), #pap
                        rep(hex[4],1), #vasc
                        rep(hex[5],1)) #other
clusternames<-clusterlevels
names(colorassigned)<-clusternames

####EXTRACTING MEAN EXPRESSIONS OF KEY MARKERS AND COLORLEGENDS BASED ON EXPRESSION####

#list out the cell types and create a legends data frame

allcelltypes<-clusterlevels
legendctype<-as.data.frame(cbind(paste0("ctype",1:length(allcelltypes)),allcelltypes))
legendctype$maintype<-1
legendctype$maintype[str_detect(legendctype$allcelltypes,"Tc")]<-"Lym"
legendctype$maintype[str_detect(legendctype$allcelltypes,"Th")]<-"Lym"
legendctype$maintype[str_detect(legendctype$allcelltypes,"Treg")]<-"Lym"
legendctype$maintype[str_detect(legendctype$allcelltypes,"Mac")]<-"Myl"
legendctype$maintype[str_detect(legendctype$allcelltypes,"Gran")]<-"Myl"
legendctype$maintype[str_detect(legendctype$allcelltypes,"DC")]<-"Myl"
legendctype$maintype[str_detect(legendctype$allcelltypes,"Vasc")]<-"Vasc"
legendctype$maintype[str_detect(legendctype$allcelltypes,"Pap")]<-"Pap"
legendctype$maintype[str_detect(legendctype$allcelltypes,"UA")]<-"Other"

####DISTANCE RELATIONSHIPS####

#how many of each cell types are there in the dataset?

counts_table <- table(data_full$cluster1m, data_full$sample_id)
props_table <- t(t(counts_table) / colSums(counts_table)) * 100
counts <- as.data.frame.matrix(counts_table)
props <- as.data.frame.matrix(props_table)

ggdft <- melt(data.frame(cluster = rownames(counts), counts, check.names = FALSE),
              id.vars = "cluster", value.name = "counts", 
              variable.name = "sample_id")
ggdft$sample_id <- factor(ggdft$sample_id, levels=samplevels)
ggdft$cluster <- factor(ggdft$cluster, levels=clusterlevels)
ggdft$timepoint <- factor(md$Timepoint[match(ggdft$sample_id,md$sample_id)], levels=timepointlevels)

totalcounts_timepoint<- ggdft %>% group_by(cluster, timepoint) %>% summarize_at(vars(counts),funs(sum))

write.csv(totalcounts_timepoint,"Totalcounts.csv")


#percentage of each respective total

totalcounts_C0 <- totalcounts_timepoint[totalcounts_timepoint$timepoint=="C0",]
totalcounts_C4 <- totalcounts_timepoint[totalcounts_timepoint$timepoint=="C4",]
totalcounts_C12 <- totalcounts_timepoint[totalcounts_timepoint$timepoint=="C12",]
totalcounts_C16 <- totalcounts_timepoint[totalcounts_timepoint$timepoint=="C16",]
totalcounts_C20 <- totalcounts_timepoint[totalcounts_timepoint$timepoint=="C20",]
totalcounts_C24 <- totalcounts_timepoint[totalcounts_timepoint$timepoint=="C24",]
totalcounts_C28 <- totalcounts_timepoint[totalcounts_timepoint$timepoint=="C28",]
totalcounts_C32 <- totalcounts_timepoint[totalcounts_timepoint$timepoint=="C32",]

totalC0<-sum(totalcounts_C0$counts)
totalC4<-sum(totalcounts_C4$counts)
totalC12<-sum(totalcounts_C12$counts)
totalC16<-sum(totalcounts_C16$counts)
totalC20<-sum(totalcounts_C20$counts)
totalC24<-sum(totalcounts_C24$counts)
totalC28<-sum(totalcounts_C28$counts)
totalC32<-sum(totalcounts_C32$counts)

pct_C0 <- totalcounts_C0$counts/totalC0*100
names(pct_C0)<- totalcounts_C0$cluster

pct_C4 <- totalcounts_C4$counts/totalC4*100
names(pct_C4)<- totalcounts_C4$cluster

pct_C12 <- totalcounts_C12$counts/totalC12*100
names(pct_C12)<- totalcounts_C12$cluster

pct_C16 <- totalcounts_C16$counts/totalC16*100
names(pct_C16)<- totalcounts_C16$cluster

pct_C20 <- totalcounts_C20$counts/totalC20*100
names(pct_C20)<- totalcounts_C20$cluster

pct_C24 <- totalcounts_C24$counts/totalC24*100
names(pct_C24)<- totalcounts_C24$cluster

pct_C28 <- totalcounts_C28$counts/totalC28*100
names(pct_C28)<- totalcounts_C28$cluster

pct_C32 <- totalcounts_C32$counts/totalC32*100
names(pct_C32)<- totalcounts_C32$cluster




ggdf_pctC0 <- melt(pct_C0);ggdf_pctC0$timepoint<-"C0"
ggdf_pctC4 <- melt(pct_C4);ggdf_pctC4$timepoint<-"C4"
ggdf_pctC12 <- melt(pct_C12);ggdf_pctC12$timepoint<-"C12"
ggdf_pctC16 <- melt(pct_C16);ggdf_pctC16$timepoint<-"C16"
ggdf_pctC20 <- melt(pct_C20);ggdf_pctC20$timepoint<-"C20"
ggdf_pctC24 <- melt(pct_C24);ggdf_pctC24$timepoint<-"C24"
ggdf_pctC28 <- melt(pct_C28);ggdf_pctC28$timepoint<-"C28"
ggdf_pctC32 <- melt(pct_C32);ggdf_pctC32$timepoint<-"C32"


ggdf_pct<-rbind(ggdf_pctC0,ggdf_pctC4,ggdf_pctC12,ggdf_pctC16,ggdf_pctC20,ggdf_pctC24,ggdf_pctC28,ggdf_pctC32)
ggdf_pct$cluster<-c(rownames(ggdf_pctC0),rownames(ggdf_pctC4), rownames(ggdf_pctC12), rownames(ggdf_pctC16), rownames(ggdf_pctC20),
                    rownames(ggdf_pctC24), rownames(ggdf_pctC28), rownames(ggdf_pctC32))
rownames(ggdf_pct)<-1:nrow(ggdf_pct)
ggdf_pct$timepoint<-factor(ggdf_pct$timepoint, levels=timepointlevels)

bp <- ggplot(ggdf_pct, aes(x = timepoint, y = value, fill=cluster, order=cluster)) +
  geom_bar(stat = "identity", position="fill", width=0.8) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, vjust=0.5, hjust = 1, color="black", size=6),
        axis.text.y = element_text(color="black"),
        axis.ticks = element_line(size=0.25),
        strip.text=element_text(size=8),
        strip.background = element_rect(fill=NA, color=NA),
        panel.grid = element_blank(),
        legend.title = element_blank(),
        legend.key.size = unit(.75,'lines'),
        legend.text = element_text(size=5),
        legend.key = element_rect(fill="white"),
  ) +
  ylab("% of Total Cells")+
  scale_fill_manual(values = colorassigned,
                    breaks = clusterlevels,
                    labels = clusterlevels)+
  scale_y_continuous(expand = c(0,0))+
  guides(fill=guide_legend(ncol=2))
pdf('Abundance_stackedbar_timepoint.pdf', width=6, height=4); bp; dev.off()


#identify which cell types in either of the data subsets are very rare - exclude less than 5 cells

counts_C0 <- totalcounts_C0$counts
names(counts_C0)<- totalcounts_C0$cluster
counts_C4 <- totalcounts_C4$counts
names(counts_C4)<- totalcounts_C4$cluster
counts_C12 <- totalcounts_C12$counts
names(counts_C12)<- totalcounts_C12$cluster
counts_C16 <- totalcounts_C16$counts
names(counts_C16)<- totalcounts_C16$cluster
counts_C20 <- totalcounts_C20$counts
names(counts_C20)<- totalcounts_C20$cluster
counts_C24 <- totalcounts_C24$counts
names(counts_C24)<- totalcounts_C24$cluster
counts_C28 <- totalcounts_C28$counts
names(counts_C28)<- totalcounts_C28$cluster
counts_C32 <- totalcounts_C32$counts
names(counts_C32)<- totalcounts_C32$cluster



exclude_C0<-which(counts_C0<5) 
exclude_C0<-legendctype$V1[match(names(exclude_C0), legendctype$allcelltypes)]
exclude_C0<-union(exclude_C0, "ctype19")
exclude_C4<-which(counts_C4<5)
exclude_C4<-legendctype$V1[match(names(exclude_C4), legendctype$allcelltypes)]
exclude_C4<-union(exclude_C4, "ctype19")
exclude_C12<-which(counts_C12<5)
exclude_C12<-legendctype$V1[match(names(exclude_C12), legendctype$allcelltypes)]
exclude_C12<-union(exclude_C12, "ctype19")
exclude_C16<-which(counts_C16<5)
exclude_C16<-legendctype$V1[match(names(exclude_C16), legendctype$allcelltypes)]
exclude_C16<-union(exclude_C16, "ctype19")
exclude_C20<-which(counts_C20<6) #otherwise thprolif, with 5 counts error out
exclude_C20<-legendctype$V1[match(names(exclude_C20), legendctype$allcelltypes)]
exclude_C20<-union(exclude_C20, "ctype19")
exclude_C24<-which(counts_C24<5) 
exclude_C24<-legendctype$V1[match(names(exclude_C24), legendctype$allcelltypes)]
exclude_C24<-union(exclude_C24, "ctype19")
exclude_C28<-which(counts_C28<5) 
exclude_C28<-legendctype$V1[match(names(exclude_C28), legendctype$allcelltypes)]
exclude_C28<-union(exclude_C28, "ctype19")
exclude_C32<-which(counts_C32<5)
exclude_C32<-legendctype$V1[match(names(exclude_C32), legendctype$allcelltypes)]
exclude_C32<-union(exclude_C32, "ctype19")





#get out expression levels, X, and Y coords

#create expression matrix
expr0<-data.frame(data_full[,c(union(output$subtype_markers,output$functional_markers),"CellId","X_coord","Y_coord")],
                  cluster=data_full$cluster1m,
                  sample_id=data_full$sample_id)
expr0$timepoint <- factor(md$Timepoint[match(expr0$sample_id,md$sample_id)], levels=timepointlevels)
expr0$cluster <- factor(expr0$cluster, levels=clusterlevels)


expr0<-expr0[expr0$cluster!="UA",]

####Merge different ROIs for combined primary sample
expr0_C0<- expr0[expr0$timepoint=="C0",]
expr0_C4<- expr0[expr0$timepoint=="C4",]
expr0_C12<- expr0[expr0$timepoint=="C12",]
expr0_C16<- expr0[expr0$timepoint=="C16",]
expr0_C20<- expr0[expr0$timepoint=="C20",]
expr0_C24<- expr0[expr0$timepoint=="C24",]
expr0_C28<- expr0[expr0$timepoint=="C28",]
expr0_C32<- expr0[expr0$timepoint=="C32",]


###CREATE DISTANCE MATRICES FOR DIFFERENT LESIONS ONLY

####
C0_id<-unique(expr0_C0$sample_id)
C4_id<-unique(expr0_C4$sample_id)
C12_id<-unique(expr0_C12$sample_id)
C16_id<-unique(expr0_C16$sample_id)
C20_id<-unique(expr0_C20$sample_id)
C24_id<-unique(expr0_C24$sample_id)
C28_id<-unique(expr0_C28$sample_id)
C32_id<-unique(expr0_C32$sample_id)



##C0 ONLY====
expr_C0<-c()

for(k in 1:length(C0_id)){
  expr_k<-expr0_C0[expr0_C0$sample_id==C0_id[k],] 
  
  #create placer cols for shortest distance to each cell type
  dummy<-matrix(nrow=nrow(expr_k),ncol=length(allcelltypes)) 
  colnames(dummy)<-legendctype$allcelltypes
  dummy<-as.data.frame(dummy)
  expr_k<-data.frame(expr_k,dummy)
  
  X <- ppp(x=expr_k$X_coord,y=expr_k$Y_coord,marks = as.factor(expr_k$cluster), window = owin(xrange = range(expr_k$X_coord), yrange = range(expr_k$Y_coord )),checkdup = F)
  distByCelltype <- nndist(X, by=marks(X))
  
  for (i in 1:(ncol(distByCelltype))){
    d <- which(colnames(expr_k) == (colnames(distByCelltype)[i]))
    expr_k[d] <- distByCelltype[,i]
  }
  expr_C0 <- rbind(expr_C0, expr_k)
}
colnames(expr_C0)<-c(colnames(expr0_C0),legendctype$V1)
expr_C0_m<-as.matrix(expr_C0[,colnames(expr_C0)[str_detect(colnames(expr_C0),"ctype")]])
expr_C0$ctype_no<-paste0("ctype",match(expr_C0$cluster,legendctype$allcelltypes))
rownames(expr_C0_m)<-expr_C0$ctype_no
expr_C0_m[is.infinite(expr_C0_m)]<-NA

expr_C0_combined <- cbind(expr0_C0,expr_C0_m)

expr_C0<-expr_C0_m
expr_C0[expr_C0 == 0] <- NA

saveRDS(expr_C0,'backup_dist_expr_C0.rds')

#load previously saved distance matrix

expr_C0<- readRDS('backup_dist_expr_C0.rds')

#create expression + distance data frames

expr_C0_combined <- cbind(expr0_C0,expr_C0)

#improving robustness of distance relationships in the dataset by removing cell types without relationships or very rare cell types that would be overrepresented (sampling bias)

#remove cell type columns where there are no cells

expr_C0rm0<-expr_C0[,colnames(expr_C0) %nin% colnames(expr_C0)[colSums(expr_C0, na.rm = T)==0]]

#remove rows/columns where there are very rare Cell types

expr_C0rm<-expr_C0rm0[rownames(expr_C0rm0) %nin% exclude_C0, colnames(expr_C0rm0) %nin% exclude_C0]

##C4 ONLY====

expr_C4<-c()

for(k in 1:length(C4_id)){
  expr_k<-expr0_C4[expr0_C4$sample_id==C4_id[k],] 
  
  #create placer cols for shortest distance to each cell type
  dummy<-matrix(nrow=nrow(expr_k),ncol=length(allcelltypes)) 
  colnames(dummy)<-legendctype$allcelltypes
  dummy<-as.data.frame(dummy)
  expr_k<-data.frame(expr_k,dummy)
  
  X <- ppp(x=expr_k$X_coord,y=expr_k$Y_coord,marks = as.factor(expr_k$cluster), window = owin(xrange = range(expr_k$X_coord), yrange = range(expr_k$Y_coord )),checkdup = F)
  distByCelltype <- nndist(X, by=marks(X))
  
  for (i in 1:(ncol(distByCelltype))){
    d <- which(colnames(expr_k) == (colnames(distByCelltype)[i]))
    expr_k[d] <- distByCelltype[,i]
  }
  expr_C4 <- rbind(expr_C4, expr_k)
}
colnames(expr_C4)<-c(colnames(expr0_C4),legendctype$V1)
expr_C4_m<-as.matrix(expr_C4[,colnames(expr_C4)[str_detect(colnames(expr_C4),"ctype")]])
expr_C4$ctype_no<-paste0("ctype",match(expr_C4$cluster,legendctype$allcelltypes))
rownames(expr_C4_m)<-expr_C4$ctype_no
expr_C4_m[is.infinite(expr_C4_m)]<-NA

expr_C4_combined <- cbind(expr0_C4,expr_C4_m)

expr_C4<-expr_C4_m
expr_C4[expr_C4 == 0] <- NA

saveRDS(expr_C4,'backup_dist_expr_C4.rds')

#load previously saved distance matrix

expr_C4<- readRDS('backup_dist_expr_C4.rds')

#create expression + distance data frames

expr_C4_combined <- cbind(expr0_C4,expr_C4)

#improving robustness of distance relationships in the dataset by removing cell types without relationships or very rare cell types that would be overrepresented (sampling bias)

#remove cell type columns where there are no cells

expr_C4rm0<-expr_C4[,colnames(expr_C4) %nin% colnames(expr_C4)[colSums(expr_C4, na.rm = T)==0]]

#remove rows/columns where there are very rare Cell types

expr_C4rm<-expr_C4rm0[rownames(expr_C4rm0) %nin% exclude_C4, colnames(expr_C4rm0) %nin% exclude_C4]



## C12 ONLY ####
expr_C12<-c()

for(k in 1:length(C12_id)){
  expr_k<-expr0_C12[expr0_C12$sample_id==C12_id[k],] 
  
  #create placer cols for shortest distance to each cell type
  dummy<-matrix(nrow=nrow(expr_k),ncol=length(allcelltypes)) 
  colnames(dummy)<-legendctype$allcelltypes
  dummy<-as.data.frame(dummy)
  expr_k<-data.frame(expr_k,dummy)
  
  X <- ppp(x=expr_k$X_coord,y=expr_k$Y_coord,marks = as.factor(expr_k$cluster), window = owin(xrange = range(expr_k$X_coord), yrange = range(expr_k$Y_coord )),checkdup = F)
  distByCelltype <- nndist(X, by=marks(X))
  
  for (i in 1:(ncol(distByCelltype))){
    d <- which(colnames(expr_k) == (colnames(distByCelltype)[i]))
    expr_k[d] <- distByCelltype[,i]
  }
  expr_C12 <- rbind(expr_C12, expr_k)
}
colnames(expr_C12)<-c(colnames(expr0_C12),legendctype$V1)
expr_C12_m<-as.matrix(expr_C12[,colnames(expr_C12)[str_detect(colnames(expr_C12),"ctype")]])
expr_C12$ctype_no<-paste0("ctype",match(expr_C12$cluster,legendctype$allcelltypes))
rownames(expr_C12_m)<-expr_C12$ctype_no
expr_C12_m[is.infinite(expr_C12_m)]<-NA

expr_C12_combined <- cbind(expr0_C12,expr_C12_m)

expr_C12<-expr_C12_m
expr_C12[expr_C12 == 0] <- NA

saveRDS(expr_C12,'backup_dist_expr_C12.rds')

#load previously saved distance matrix

expr_C12<- readRDS('backup_dist_expr_C12.rds')

#create expression + distance data frames

expr_C12_combined <- cbind(expr0_C12,expr_C12)

#improving robustness of distance relationships in the dataset by removing cell types without relationships or very rare cell types that would be overrepresented (sampling bias)

#remove cell type columns where there are no cells

expr_C12rm0<-expr_C12[,colnames(expr_C12) %nin% colnames(expr_C12)[colSums(expr_C12, na.rm = T)==0]]

#remove rows/columns where there are very rare Cell types

expr_C12rm<-expr_C12rm0[rownames(expr_C12rm0) %nin% exclude_C12, colnames(expr_C12rm0) %nin% exclude_C12]


## C16 ONLY ####
expr_C16<-c()

for(k in 1:length(C16_id)){
  expr_k<-expr0_C16[expr0_C16$sample_id==C16_id[k],] 
  
  #create placer cols for shortest distance to each cell type
  dummy<-matrix(nrow=nrow(expr_k),ncol=length(allcelltypes)) 
  colnames(dummy)<-legendctype$allcelltypes
  dummy<-as.data.frame(dummy)
  expr_k<-data.frame(expr_k,dummy)
  
  X <- ppp(x=expr_k$X_coord,y=expr_k$Y_coord,marks = as.factor(expr_k$cluster), window = owin(xrange = range(expr_k$X_coord), yrange = range(expr_k$Y_coord )),checkdup = F)
  distByCelltype <- nndist(X, by=marks(X))
  
  for (i in 1:(ncol(distByCelltype))){
    d <- which(colnames(expr_k) == (colnames(distByCelltype)[i]))
    expr_k[d] <- distByCelltype[,i]
  }
  expr_C16 <- rbind(expr_C16, expr_k)
}
colnames(expr_C16)<-c(colnames(expr0_C16),legendctype$V1)
expr_C16_m<-as.matrix(expr_C16[,colnames(expr_C16)[str_detect(colnames(expr_C16),"ctype")]])
expr_C16$ctype_no<-paste0("ctype",match(expr_C16$cluster,legendctype$allcelltypes))
rownames(expr_C16_m)<-expr_C16$ctype_no
expr_C16_m[is.infinite(expr_C16_m)]<-NA

expr_C16_combined <- cbind(expr0_C16,expr_C16_m)

expr_C16<-expr_C16_m
expr_C16[expr_C16 == 0] <- NA

saveRDS(expr_C16,'backup_dist_expr_C16.rds')

#load previously saved distance matrix

expr_C16<- readRDS('backup_dist_expr_C16.rds')

#create expression + distance data frames

expr_C16_combined <- cbind(expr0_C16,expr_C16)

#improving robustness of distance relationships in the dataset by removing cell types without relationships or very rare cell types that would be overrepresented (sampling bias)

#remove cell type columns where there are no cells

expr_C16rm0<-expr_C16[,colnames(expr_C16) %nin% colnames(expr_C16)[colSums(expr_C16, na.rm = T)==0]]

#remove rows/columns where there are very rare Cell types

expr_C16rm<-expr_C16rm0[rownames(expr_C16rm0) %nin% exclude_C16, colnames(expr_C16rm0) %nin% exclude_C16]


## C20 ONLY ####
expr_C20<-c()

for(k in 1:length(C20_id)){
  expr_k<-expr0_C20[expr0_C20$sample_id==C20_id[k],] 
  
  #create placer cols for shortest distance to each cell type
  dummy<-matrix(nrow=nrow(expr_k),ncol=length(allcelltypes)) 
  colnames(dummy)<-legendctype$allcelltypes
  dummy<-as.data.frame(dummy)
  expr_k<-data.frame(expr_k,dummy)
  
  X <- ppp(x=expr_k$X_coord,y=expr_k$Y_coord,marks = as.factor(expr_k$cluster), window = owin(xrange = range(expr_k$X_coord), yrange = range(expr_k$Y_coord )),checkdup = F)
  distByCelltype <- nndist(X, by=marks(X))
  
  for (i in 1:(ncol(distByCelltype))){
    d <- which(colnames(expr_k) == (colnames(distByCelltype)[i]))
    expr_k[d] <- distByCelltype[,i]
  }
  expr_C20 <- rbind(expr_C20, expr_k)
}
colnames(expr_C20)<-c(colnames(expr0_C20),legendctype$V1)
expr_C20_m<-as.matrix(expr_C20[,colnames(expr_C20)[str_detect(colnames(expr_C20),"ctype")]])
expr_C20$ctype_no<-paste0("ctype",match(expr_C20$cluster,legendctype$allcelltypes))
rownames(expr_C20_m)<-expr_C20$ctype_no
expr_C20_m[is.infinite(expr_C20_m)]<-NA

expr_C20_combined <- cbind(expr0_C20,expr_C20_m)

expr_C20<-expr_C20_m
expr_C20[expr_C20 == 0] <- NA

saveRDS(expr_C20,'backup_dist_expr_C20.rds')

#load previously saved distance matrix

expr_C20<- readRDS('backup_dist_expr_C20.rds')

#create expression + distance data frames

expr_C20_combined <- cbind(expr0_C20,expr_C20)

#improving robustness of distance relationships in the dataset by removing cell types without relationships or very rare cell types that would be overrepresented (sampling bias)

#remove cell type columns where there are no cells

expr_C20rm0<-expr_C20[,colnames(expr_C20) %nin% colnames(expr_C20)[colSums(expr_C20, na.rm = T)==0]]

#remove rows/columns where there are very rare Cell types

expr_C20rm<-expr_C20rm0[rownames(expr_C20rm0) %nin% exclude_C20, colnames(expr_C20rm0) %nin% exclude_C20]



## C24 ONLY ####
expr_C24<-c()

for(k in 1:length(C24_id)){
  expr_k<-expr0_C24[expr0_C24$sample_id==C24_id[k],] 
  
  #create placer cols for shortest distance to each cell type
  dummy<-matrix(nrow=nrow(expr_k),ncol=length(allcelltypes)) 
  colnames(dummy)<-legendctype$allcelltypes
  dummy<-as.data.frame(dummy)
  expr_k<-data.frame(expr_k,dummy)
  
  X <- ppp(x=expr_k$X_coord,y=expr_k$Y_coord,marks = as.factor(expr_k$cluster), window = owin(xrange = range(expr_k$X_coord), yrange = range(expr_k$Y_coord )),checkdup = F)
  distByCelltype <- nndist(X, by=marks(X))
  
  for (i in 1:(ncol(distByCelltype))){
    d <- which(colnames(expr_k) == (colnames(distByCelltype)[i]))
    expr_k[d] <- distByCelltype[,i]
  }
  expr_C24 <- rbind(expr_C24, expr_k)
}
colnames(expr_C24)<-c(colnames(expr0_C24),legendctype$V1)
expr_C24_m<-as.matrix(expr_C24[,colnames(expr_C24)[str_detect(colnames(expr_C24),"ctype")]])
expr_C24$ctype_no<-paste0("ctype",match(expr_C24$cluster,legendctype$allcelltypes))
rownames(expr_C24_m)<-expr_C24$ctype_no
expr_C24_m[is.infinite(expr_C24_m)]<-NA

expr_C24_combined <- cbind(expr0_C24,expr_C24_m)

expr_C24<-expr_C24_m
expr_C24[expr_C24 == 0] <- NA

saveRDS(expr_C24,'backup_dist_expr_C24.rds')

#load previously saved distance matrix

expr_C24<- readRDS('backup_dist_expr_C24.rds')

#create expression + distance data frames

expr_C24_combined <- cbind(expr0_C24,expr_C24)

#improving robustness of distance relationships in the dataset by removing cell types without relationships or very rare cell types that would be overrepresented (sampling bias)

#remove cell type columns where there are no cells

expr_C24rm0<-expr_C24[,colnames(expr_C24) %nin% colnames(expr_C24)[colSums(expr_C24, na.rm = T)==0]]

#remove rows/columns where there are very rare Cell types

expr_C24rm<-expr_C24rm0[rownames(expr_C24rm0) %nin% exclude_C24, colnames(expr_C24rm0) %nin% exclude_C24]



## C28 ONLY ####
expr_C28<-c()

for(k in 1:length(C28_id)){
  expr_k<-expr0_C28[expr0_C28$sample_id==C28_id[k],] 
  
  #create placer cols for shortest distance to each cell type
  dummy<-matrix(nrow=nrow(expr_k),ncol=length(allcelltypes)) 
  colnames(dummy)<-legendctype$allcelltypes
  dummy<-as.data.frame(dummy)
  expr_k<-data.frame(expr_k,dummy)
  
  X <- ppp(x=expr_k$X_coord,y=expr_k$Y_coord,marks = as.factor(expr_k$cluster), window = owin(xrange = range(expr_k$X_coord), yrange = range(expr_k$Y_coord )),checkdup = F)
  distByCelltype <- nndist(X, by=marks(X))
  
  for (i in 1:(ncol(distByCelltype))){
    d <- which(colnames(expr_k) == (colnames(distByCelltype)[i]))
    expr_k[d] <- distByCelltype[,i]
  }
  expr_C28 <- rbind(expr_C28, expr_k)
}
colnames(expr_C28)<-c(colnames(expr0_C28),legendctype$V1)
expr_C28_m<-as.matrix(expr_C28[,colnames(expr_C28)[str_detect(colnames(expr_C28),"ctype")]])
expr_C28$ctype_no<-paste0("ctype",match(expr_C28$cluster,legendctype$allcelltypes))
rownames(expr_C28_m)<-expr_C28$ctype_no
expr_C28_m[is.infinite(expr_C28_m)]<-NA

expr_C28_combined <- cbind(expr0_C28,expr_C28_m)

expr_C28<-expr_C28_m
expr_C28[expr_C28 == 0] <- NA

saveRDS(expr_C28,'backup_dist_expr_C28.rds')

#load previously saved distance matrix

expr_C28<- readRDS('backup_dist_expr_C28.rds')

#create expression + distance data frames

expr_C28_combined <- cbind(expr0_C28,expr_C28)

#improving robustness of distance relationships in the dataset by removing cell types without relationships or very rare cell types that would be overrepresented (sampling bias)

#remove cell type columns where there are no cells

expr_C28rm0<-expr_C28[,colnames(expr_C28) %nin% colnames(expr_C28)[colSums(expr_C28, na.rm = T)==0]]

#remove rows/columns where there are very rare Cell types

expr_C28rm<-expr_C28rm0[rownames(expr_C28rm0) %nin% exclude_C28, colnames(expr_C28rm0) %nin% exclude_C28]




## C32 ONLY ####
expr_C32<-c()

for(k in 1:length(C32_id)){
  expr_k<-expr0_C32[expr0_C32$sample_id==C32_id[k],] 
  
  #create placer cols for shortest distance to each cell type
  dummy<-matrix(nrow=nrow(expr_k),ncol=length(allcelltypes)) 
  colnames(dummy)<-legendctype$allcelltypes
  dummy<-as.data.frame(dummy)
  expr_k<-data.frame(expr_k,dummy)
  
  X <- ppp(x=expr_k$X_coord,y=expr_k$Y_coord,marks = as.factor(expr_k$cluster), window = owin(xrange = range(expr_k$X_coord), yrange = range(expr_k$Y_coord )),checkdup = F)
  distByCelltype <- nndist(X, by=marks(X))
  
  for (i in 1:(ncol(distByCelltype))){
    d <- which(colnames(expr_k) == (colnames(distByCelltype)[i]))
    expr_k[d] <- distByCelltype[,i]
  }
  expr_C32 <- rbind(expr_C32, expr_k)
}
colnames(expr_C32)<-c(colnames(expr0_C32),legendctype$V1)
expr_C32_m<-as.matrix(expr_C32[,colnames(expr_C32)[str_detect(colnames(expr_C32),"ctype")]])
expr_C32$ctype_no<-paste0("ctype",match(expr_C32$cluster,legendctype$allcelltypes))
rownames(expr_C32_m)<-expr_C32$ctype_no
expr_C32_m[is.infinite(expr_C32_m)]<-NA

expr_C32_combined <- cbind(expr0_C32,expr_C32_m)

expr_C32<-expr_C32_m
expr_C32[expr_C32 == 0] <- NA

saveRDS(expr_C32,'backup_dist_expr_C32.rds')

#load previously saved distance matrix

expr_C32<- readRDS('backup_dist_expr_C32.rds')

#create expression + distance data frames

expr_C32_combined <- cbind(expr0_C32,expr_C32)

#improving robustness of distance relationships in the dataset by removing cell types without relationships or very rare cell types that would be overrepresented (sampling bias)

#remove cell type columns where there are no cells

expr_C32rm0<-expr_C32[,colnames(expr_C32) %nin% colnames(expr_C32)[colSums(expr_C32, na.rm = T)==0]]

#remove rows/columns where there are very rare Cell types

expr_C32rm<-expr_C32rm0[rownames(expr_C32rm0) %nin% exclude_C32, colnames(expr_C32rm0) %nin% exclude_C32]



##################################

expr_combined_all <- list_rbind(lapply(paste0("expr_",timepointlevels,"_combined"),get))
expr_combined_all$combinedId <- paste(expr_combined_all$sample_id,expr_combined_all$CellId,sep="_")

subset<-data_full[data_full$cluster1m!="UA",]
subset$originalid<-paste(subset$sample_id,subset$CellId,sep="_")

expr_combined_all<-cbind(expr_combined_all,
                         subset[match(expr_combined_all$combinedId,subset$originalid),
                                subtype_markers])

saveRDS(expr_combined_all,file="data_combined_expr_dist_RRP16.rds")
