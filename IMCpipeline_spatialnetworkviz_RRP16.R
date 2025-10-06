####PART 5 SIMPLIFIED NETWORK VISUALIZATION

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
#library(plotrix)
library(multcomp)
library(flowCore)
library(sf)
library(clusterSim)
library(limma)
library(corrplot)
library(packcircles)
library(cowplot)
#library(autoimage)
library(ggplot2)
library(ggpubr)
library(ggiraphExtra)
library(ggvoronoi)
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

####LOAD DATA####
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
####NETWORK VISUALIZATION#### 
###by a distance object (of matrix) of shortest distance between cell types

#for C0
mat_C0=aggregate(x=expr_C0rm, by=list(rownames(expr_C0rm)), FUN=mean, na.rm=T)
groupnames<-mat_C0$Group.1
mat_C0<-as.matrix(mat_C0[,2:ncol((mat_C0))])
rownames(mat_C0)<-str_sub(groupnames,6,) # add the rownames
colnames(mat_C0)<-str_sub(colnames(mat_C0),6,) #simplify colnames
mat_C0ex<-mat_C0[rownames(mat_C0)[c(rownames(mat_C0) %nin% "19")],colnames(mat_C0)[c(colnames(mat_C0) %nin% "19")]] #excluding Other subtypes
dist_C0<-mat_C0ex

#for C4
mat_C4=aggregate(x=expr_C4rm, by=list(rownames(expr_C4rm)), FUN=mean, na.rm=T)
groupnames<-mat_C4$Group.1
mat_C4<-as.matrix(mat_C4[,2:ncol((mat_C4))])
rownames(mat_C4)<-str_sub(groupnames,6,) # add the rownames
colnames(mat_C4)<-str_sub(colnames(mat_C4),6,) #simplify colnames
mat_C4ex<-mat_C4[rownames(mat_C4)[c(rownames(mat_C4) %nin% "19")],colnames(mat_C4)[c(colnames(mat_C4) %nin% "19")]] #excluding Other subtypes
dist_C4<-mat_C4ex

#for C12
mat_C12=aggregate(x=expr_C12rm, by=list(rownames(expr_C12rm)), FUN=mean, na.rm=T)
groupnames<-mat_C12$Group.1
mat_C12<-as.matrix(mat_C12[,2:ncol((mat_C12))])
rownames(mat_C12)<-str_sub(groupnames,6,) # add the rownames
colnames(mat_C12)<-str_sub(colnames(mat_C12),6,) #simplify colnames
mat_C12ex<-mat_C12[rownames(mat_C12)[c(rownames(mat_C12) %nin% "19")],colnames(mat_C12)[c(colnames(mat_C12) %nin% "19")]] #excluding Other subtypes
dist_C12<-mat_C12ex

#for C16
mat_C16=aggregate(x=expr_C16rm, by=list(rownames(expr_C16rm)), FUN=mean, na.rm=T)
groupnames<-mat_C16$Group.1
mat_C16<-as.matrix(mat_C16[,2:ncol((mat_C16))])
rownames(mat_C16)<-str_sub(groupnames,6,) # add the rownames
colnames(mat_C16)<-str_sub(colnames(mat_C16),6,) #simplify colnames
mat_C16ex<-mat_C16[rownames(mat_C16)[c(rownames(mat_C16) %nin% "19")],colnames(mat_C16)[c(colnames(mat_C16) %nin% "19")]] #excluding Other subtypes
dist_C16<-mat_C16ex

#for C20
mat_C20=aggregate(x=expr_C20rm, by=list(rownames(expr_C20rm)), FUN=mean, na.rm=T)
groupnames<-mat_C20$Group.1
mat_C20<-as.matrix(mat_C20[,2:ncol((mat_C20))])
rownames(mat_C20)<-str_sub(groupnames,6,) # add the rownames
colnames(mat_C20)<-str_sub(colnames(mat_C20),6,) #simplify colnames
mat_C20ex<-mat_C20[rownames(mat_C20)[c(rownames(mat_C20) %nin% "19")],colnames(mat_C20)[c(colnames(mat_C20) %nin% "19")]] #excluding Other subtypes
dist_C20<-mat_C20ex

#for C24
mat_C24=aggregate(x=expr_C24rm, by=list(rownames(expr_C24rm)), FUN=mean, na.rm=T)
groupnames<-mat_C24$Group.1
mat_C24<-as.matrix(mat_C24[,2:ncol((mat_C24))])
rownames(mat_C24)<-str_sub(groupnames,6,) # add the rownames
colnames(mat_C24)<-str_sub(colnames(mat_C24),6,) #simplify colnames
mat_C24ex<-mat_C24[rownames(mat_C24)[c(rownames(mat_C24) %nin% "19")],colnames(mat_C24)[c(colnames(mat_C24) %nin% "19")]] #excluding Other subtypes
dist_C24<-mat_C24ex

#for C28
mat_C28=aggregate(x=expr_C28rm, by=list(rownames(expr_C28rm)), FUN=mean, na.rm=T)
groupnames<-mat_C28$Group.1
mat_C28<-as.matrix(mat_C28[,2:ncol((mat_C28))])
rownames(mat_C28)<-str_sub(groupnames,6,) # add the rownames
colnames(mat_C28)<-str_sub(colnames(mat_C28),6,) #simplify colnames
mat_C28ex<-mat_C28[rownames(mat_C28)[c(rownames(mat_C28) %nin% "19")],colnames(mat_C28)[c(colnames(mat_C28) %nin% "19")]] #excluding Other subtypes
dist_C28<-mat_C28ex

#for C32
mat_C32=aggregate(x=expr_C32rm, by=list(rownames(expr_C32rm)), FUN=mean, na.rm=T)
groupnames<-mat_C32$Group.1
mat_C32<-as.matrix(mat_C32[,2:ncol((mat_C32))])
rownames(mat_C32)<-str_sub(groupnames,6,) # add the rownames
colnames(mat_C32)<-str_sub(colnames(mat_C32),6,) #simplify colnames
mat_C32ex<-mat_C32[rownames(mat_C32)[c(rownames(mat_C32) %nin% "19")],colnames(mat_C32)[c(colnames(mat_C32) %nin% "19")]] #excluding Other subtypes
dist_C32<-mat_C32ex


#color of legends revised
legendctypeex<-legendctype[legendctype$maintype!="Other",] #excluding Other subtypes
cols <- cbbPalette
colorlist <- cols[as.numeric(as.factor(legendctypeex$maintype))]


#### Generate HEATMAP and LINEPLOTS to show distance from DC (ctype1) to T cell subtypes ####

cycles<-timepointlevels
cycles<-paste("dist",cycles,sep="_")

#get retrieves the dist_CX objects that has DC cell type present
whichcycles <- c()
for(i in 1:length(cycles)){
  res <- sum(rownames(get(cycles[i])) %in% "1")>0
  whichcycles <- c(whichcycles,res)
}
cycles_select<-cycles[whichcycles]

#create a dummy matrix-data frame to input the distances from DC from every dist_CX object
a<-as.data.frame(matrix(nrow=nrow(legendctype), ncol=length(cycles_select)))
colnames(a)<-cycles_select

#inputting all distances
for(i in 1:length(cycles_select)){
  legendctype[names(get(cycles_select[i])["1",]), cycles_select[i]] <- get(cycles_select[i])["1",]
}

#scale the matrix to show relative DC proximity within each T cell subtypes for heatmap generation
mat=t(scale(t(as.matrix(legendctype[4:15,cycles_select]))))

#color annotations
annocols<-brewer.set1(3)
names(annocols)<-c("Tc","Th","Tr")

#heatmap annotations + heatmap object
row_ha = rowAnnotation(
  df=data.frame(anno=factor(substr(legendctype$allcelltypes[4:15],1,2), 
                            levels=c("Tc","Th","Tr"))),
  col=list(anno=annocols))
ht_dct<- Heatmap(mat, 
                 name = "avgmindist",
                 col = brewer.rdbu(100),
                 cluster_rows =F, cluster_columns = F, 
                 right_annotation = row_ha,
                 column_labels = sub(".*_","",cycles_select),
                 row_labels = legendctype$allcelltypes[4:15],
                 width = ncol(mat)*unit(4, "mm"), 
                 height = nrow(mat)*unit(4, "mm"))

#data frame generation of the distances for line plot
dc_t <- legendctype[4:15,cycles_select]
dc_t$anno <-legendctype$allcelltypes[4:15]
ggdf_dct<-melt(dc_t, id.var = "anno", value.name = "minavgdist", variable.name = "timepoint")
ggdf_dct$timepointnumber <- as.numeric(sub(".*C", "", ggdf_dct$timepoint))
ggdf_dct$majtype <- substr(ggdf_dct$anno,1,2)
ggp_dct<-ggplot(ggdf_dct, aes(x=timepointnumber, 
                              y=minavgdist, 
                              group=anno))+
  geom_line(data=ggdf_dct[!is.na(ggdf_dct$minavgdist),], 
            linewidth=0.5, alpha=0.5, linetype="dashed",
            aes(color=majtype))+
  geom_point(size=3, aes(color=majtype, shape=anno))+
  annotate('rect',ymin=100,ymax=Inf,xmin=0,xmax=Inf, alpha=0.2)+
  scale_shape_manual(values=1:length(legendctype$allcelltypes[4:15]))+
  scale_color_manual(values=annocols)+
  scale_y_continuous(transform="sqrt", limits = c(0,800))+
  ggtitle('RRP16')+
  xlab('Cycle Number')+
  ylab('Average Minimum Distance (DC to T cell subtype)')+
  theme(
    axis.ticks = element_line(linewidth=0.25, color="black"),
    axis.line = element_line(linewidth=0.25, color="black"),
    axis.text = element_text(size=8, color='black'),
    axis.title = element_text(size=8, color='black'),
    legend.key.size = unit(0.75,'lines'),
    panel.background = element_blank()
  )

#print out pdfs for the plots
pdf("Distance_DCtoT_heatmap.pdf",height=4, width=4)
ht_dct
dev.off()

pdf("Distance_DCtoT_lineplot.pdf",height=4, width=5)
ggp_dct
dev.off()





####Network Viz######
#generate visualizations of distance relationships using network qgraph
#for C0
pdf("Distance_Relationships_C0.pdf",width=8,height=6)

xx<-dist_C0
yy<-xx[as.character(sort(as.numeric(rownames(xx)))),#make sure all rows and cols are ordered
       as.character(sort(as.numeric(colnames(xx))))]

colorlist_C0<-colorlist[as.numeric(colnames(mat_C0))] #set color
names(colorlist_C0)<-as.character(colnames(mat_C0)) #set color reference names

g<-qgraph(1/yy, DoNotPlot=T) #save qgraph object
g_node_ind<-as.numeric(g$graphAttributes$Nodes$names)
nodesizes<-pct_C0[g_node_ind]
nodesizessc<-log(1.5+nodesizes)*3 #scale nodesizes
g<-qgraph(1/yy,
          title="C0 1/yy (from each cluster node)",
          layout='spring', repulsion=10, 
          maximum=max(1/dist_C0,1/dist_C4,1/dist_C12,1/dist_C24,1/dist_C16,#1/dist_C20,
                      1/dist_C28,1/dist_C32, na.rm=T), #IMPORTANT! (to SS - decide this after having more than one matrices to compare) -- max distance has to be chosen properly to scale across all plots
          vsize=nodesizessc,
          labels=legendctype[g$graphAttributes$Nodes$names,]$allcelltypes,
          label.scale=F,
          label.cex=1,
          curve=1.75, arrows=T, diag=F,
          node.label.offset=c(.5,2),
          edge.color="darkgray", edge.width=1.75, fade=T,
          minimum=1/250,
          borders=F,
          color=colorlist_C0[g$graphAttributes$Nodes$names])
legend("bottomleft", 
       legend=levels(as.factor(legendctype$maintype))[levels(as.factor(legendctype$maintype)) %nin% "Other"], 
       col = cols , 
       bty = "n", pch=20 , pt.cex = 2, cex = 0.75,
       text.col="black" , horiz = F)

g<-qgraph(1/t(yy), DoNotPlot=T) #save qgraph object
g_node_ind<-as.numeric(g$graphAttributes$Nodes$names)
nodesizes<-pct_C0[g_node_ind]
nodesizessc<-log(1.5+nodesizes)*3 #scale nodesizes
g<-qgraph(1/t(yy), 
          title="C0 1/t(yy) (to each cluster node)",
          layout='spring', repulsion=10, 
          maximum=max(1/dist_C0,1/dist_C4,1/dist_C12,1/dist_C24,1/dist_C16,#1/dist_C20,
                      1/dist_C28,1/dist_C32, na.rm=T), #IMPORTANT! (to SS - decide this after having more than one matrices to compare) -- max distance has to be chosen properly to scale across all plots
          vsize=nodesizessc,
          labels=legendctype[g$graphAttributes$Nodes$names,]$allcelltypes,
          label.scale=F,
          label.cex=1,
          curve=1.75, arrows=T, diag=F,
          node.label.offset=c(.5,2),
          edge.color="darkgray", edge.width=1.75, fade=T,
          minimum=1/250,
          borders=F,
          color=colorlist_C0[g$graphAttributes$Nodes$names])
legend("bottomleft", 
       legend=levels(as.factor(legendctype$maintype))[levels(as.factor(legendctype$maintype)) %nin% "Other"], 
       col = cols , 
       bty = "n", pch=20 , pt.cex = 2, cex = 0.75,
       text.col="black" , horiz = F)


dev.off()


#for C4
pdf("Distance_Relationships_C4.pdf",width=8,height=6)

xx<-dist_C4
yy<-xx[as.character(sort(as.numeric(rownames(xx)))),#make sure all rows and cols are ordered
       as.character(sort(as.numeric(colnames(xx))))]

colorlist_C4<-colorlist[as.numeric(colnames(mat_C4))] #set color
names(colorlist_C4)<-as.character(colnames(mat_C4)) #set color reference names

g<-qgraph(1/yy, DoNotPlot=T) #save qgraph object
g_node_ind<-as.numeric(g$graphAttributes$Nodes$names)
nodesizes<-pct_C4[g_node_ind]
nodesizessc<-log(1.5+nodesizes)*3 #scale nodesizes
g<-qgraph(1/yy,
          title="C4 1/yy (from each cluster node)",
          layout='spring', repulsion=10, 
          maximum=max(1/dist_C0,1/dist_C4,1/dist_C12,1/dist_C24,1/dist_C16,#1/dist_C20,
                      1/dist_C28,1/dist_C32, na.rm=T), #IMPORTANT! (to SS - decide this after having more than one matrices to compare) -- max distance has to be chosen properly to scale across all plots
          vsize=nodesizessc,
          labels=legendctype[g$graphAttributes$Nodes$names,]$allcelltypes,
          label.scale=F,
          label.cex=1,
          curve=1.75, arrows=T, diag=F,
          node.label.offset=c(.5,2),
          edge.color="darkgray", edge.width=1.75, fade=T,
          minimum=1/250,
          borders=F,
          color=colorlist_C4[g$graphAttributes$Nodes$names])
legend("bottomleft", 
       legend=levels(as.factor(legendctype$maintype))[levels(as.factor(legendctype$maintype)) %nin% "Other"], 
       col = cols , 
       bty = "n", pch=20 , pt.cex = 2, cex = 0.75,
       text.col="black" , horiz = F)

g<-qgraph(1/t(yy), DoNotPlot=T) #save qgraph object
g_node_ind<-as.numeric(g$graphAttributes$Nodes$names)
nodesizes<-pct_C4[g_node_ind]
nodesizessc<-log(1.5+nodesizes)*3 #scale nodesizes
g<-qgraph(1/t(yy), 
          title="C4 1/t(yy) (to each cluster node)",
          layout='spring', repulsion=10, 
          maximum=max(1/dist_C0,1/dist_C4,1/dist_C12,1/dist_C24,1/dist_C16,#1/dist_C20,
                      1/dist_C28,1/dist_C32, na.rm=T), #IMPORTANT! (to SS - decide this after having more than one matrices to compare) -- max distance has to be chosen properly to scale across all plots
          vsize=nodesizessc,
          labels=legendctype[g$graphAttributes$Nodes$names,]$allcelltypes,
          label.scale=F,
          label.cex=1,
          curve=1.75, arrows=T, diag=F,
          node.label.offset=c(.5,2),
          edge.color="darkgray", edge.width=1.75, fade=T,
          minimum=1/250,
          borders=F,
          color=colorlist_C4[g$graphAttributes$Nodes$names])
legend("bottomleft", 
       legend=levels(as.factor(legendctype$maintype))[levels(as.factor(legendctype$maintype)) %nin% "Other"], 
       col = cols , 
       bty = "n", pch=20 , pt.cex = 2, cex = 0.75,
       text.col="black" , horiz = F)


dev.off()


#for C12
pdf("Distance_Relationships_C12.pdf",width=8,height=6)

xx<-dist_C12
yy<-xx[as.character(sort(as.numeric(rownames(xx)))),#make sure all rows and cols are ordered
       as.character(sort(as.numeric(colnames(xx))))]

colorlist_C12<-colorlist[as.numeric(colnames(mat_C12))] #set color
names(colorlist_C12)<-as.character(colnames(mat_C12)) #set color reference names

g<-qgraph(1/yy, DoNotPlot=T) #save qgraph object
g_node_ind<-as.numeric(g$graphAttributes$Nodes$names)
nodesizes<-pct_C12[g_node_ind]
nodesizessc<-log(1.5+nodesizes)*3 #scale nodesizes
g<-qgraph(1/yy,
          title="C12 1/yy (from each cluster node)",
          layout='spring', repulsion=10, 
          maximum=max(1/dist_C0,1/dist_C4,1/dist_C12,1/dist_C24,1/dist_C16,#1/dist_C20,
                      1/dist_C28,1/dist_C32, na.rm=T), #IMPORTANT! (to SS - decide this after having more than one matrices to compare) -- max distance has to be chosen properly to scale across all plots
          vsize=nodesizessc,
          labels=legendctype[g$graphAttributes$Nodes$names,]$allcelltypes,
          label.scale=F,
          label.cex=1,
          curve=1.75, arrows=T, diag=F,
          node.label.offset=c(.5,2),
          edge.color="darkgray", edge.width=1.75, fade=T,
          minimum=1/250,
          borders=F,
          color=colorlist_C12[g$graphAttributes$Nodes$names])
legend("bottomleft", 
       legend=levels(as.factor(legendctype$maintype))[levels(as.factor(legendctype$maintype)) %nin% "Other"], 
       col = cols , 
       bty = "n", pch=20 , pt.cex = 2, cex = 0.75,
       text.col="black" , horiz = F)

g<-qgraph(1/t(yy), DoNotPlot=T) #save qgraph object
g_node_ind<-as.numeric(g$graphAttributes$Nodes$names)
nodesizes<-pct_C12[g_node_ind]
nodesizessc<-log(1.5+nodesizes)*3 #scale nodesizes
g<-qgraph(1/t(yy), 
          title="C12 1/t(yy) (to each cluster node)",
          layout='spring', repulsion=10, 
          maximum=max(1/dist_C0,1/dist_C4,1/dist_C12,1/dist_C24,1/dist_C16,#1/dist_C20,
                      1/dist_C28,1/dist_C32, na.rm=T), #IMPORTANT! (to SS - decide this after having more than one matrices to compare) -- max distance has to be chosen properly to scale across all plots
          vsize=nodesizessc,
          labels=legendctype[g$graphAttributes$Nodes$names,]$allcelltypes,
          label.scale=F,
          label.cex=1,
          curve=1.75, arrows=T, diag=F,
          node.label.offset=c(.5,2),
          edge.color="darkgray", edge.width=1.75, fade=T,
          minimum=1/250,
          borders=F,
          color=colorlist_C12[g$graphAttributes$Nodes$names])
legend("bottomleft", 
       legend=levels(as.factor(legendctype$maintype))[levels(as.factor(legendctype$maintype)) %nin% "Other"], 
       col = cols , 
       bty = "n", pch=20 , pt.cex = 2, cex = 0.75,
       text.col="black" , horiz = F)


dev.off()


#for C16
pdf("Distance_Relationships_C16.pdf",width=8,height=6)

xx<-dist_C16
yy<-xx[as.character(sort(as.numeric(rownames(xx)))),#make sure all rows and cols are ordered
       as.character(sort(as.numeric(colnames(xx))))]

colorlist_C16<-colorlist[as.numeric(colnames(mat_C16))] #set color
names(colorlist_C16)<-as.character(colnames(mat_C16)) #set color reference names

g<-qgraph(1/yy, DoNotPlot=T) #save qgraph object
g_node_ind<-as.numeric(g$graphAttributes$Nodes$names)
nodesizes<-pct_C16[g_node_ind]
nodesizessc<-log(1.5+nodesizes)*3 #scale nodesizes
g<-qgraph(1/yy,
          title="C16 1/yy (from each cluster node)",
          layout='spring', repulsion=10, 
          maximum=max(1/dist_C0,1/dist_C4,1/dist_C12,1/dist_C24,1/dist_C16,#1/dist_C20,
                      1/dist_C28,1/dist_C32, na.rm=T), #IMPORTANT! (to SS - decide this after having more than one matrices to compare) -- max distance has to be chosen properly to scale across all plots
          vsize=nodesizessc,
          labels=legendctype[g$graphAttributes$Nodes$names,]$allcelltypes,
          label.scale=F,
          label.cex=1,
          curve=1.75, arrows=T, diag=F,
          node.label.offset=c(.5,2),
          edge.color="darkgray", edge.width=1.75, fade=T,
          minimum=1/250,
          borders=F,
          color=colorlist_C16[g$graphAttributes$Nodes$names])
legend("bottomleft", 
       legend=levels(as.factor(legendctype$maintype))[levels(as.factor(legendctype$maintype)) %nin% "Other"], 
       col = cols , 
       bty = "n", pch=20 , pt.cex = 2, cex = 0.75,
       text.col="black" , horiz = F)

g<-qgraph(1/t(yy), DoNotPlot=T) #save qgraph object
g_node_ind<-as.numeric(g$graphAttributes$Nodes$names)
nodesizes<-pct_C16[g_node_ind]
nodesizessc<-log(1.5+nodesizes)*3 #scale nodesizes
g<-qgraph(1/t(yy), 
          title="C16 1/t(yy) (to each cluster node)",
          layout='spring', repulsion=10, 
          maximum=max(1/dist_C0,1/dist_C4,1/dist_C12,1/dist_C24,1/dist_C16,#1/dist_C20,
                      1/dist_C28,1/dist_C32, na.rm=T), #IMPORTANT! (to SS - decide this after having more than one matrices to compare) -- max distance has to be chosen properly to scale across all plots
          vsize=nodesizessc,
          labels=legendctype[g$graphAttributes$Nodes$names,]$allcelltypes,
          label.scale=F,
          label.cex=1,
          curve=1.75, arrows=T, diag=F,
          node.label.offset=c(.5,2),
          edge.color="darkgray", edge.width=1.75, fade=T,
          minimum=1/250,
          borders=F,
          color=colorlist_C16[g$graphAttributes$Nodes$names])
legend("bottomleft", 
       legend=levels(as.factor(legendctype$maintype))[levels(as.factor(legendctype$maintype)) %nin% "Other"], 
       col = cols , 
       bty = "n", pch=20 , pt.cex = 2, cex = 0.75,
       text.col="black" , horiz = F)


dev.off()


#for C20
pdf("Distance_Relationships_C20.pdf",width=8,height=6)

xx<-dist_C20
yy<-xx[as.character(sort(as.numeric(rownames(xx)))),#make sure all rows and cols are ordered
       as.character(sort(as.numeric(colnames(xx))))]

colorlist_C20<-colorlist[as.numeric(colnames(mat_C20))] #set color
names(colorlist_C20)<-as.character(colnames(mat_C20)) #set color reference names

g<-qgraph(1/yy, DoNotPlot=T) #save qgraph object
g_node_ind<-as.numeric(g$graphAttributes$Nodes$names)
nodesizes<-pct_C20[g_node_ind]
nodesizessc<-log(1.5+nodesizes)*3 #scale nodesizes
g<-qgraph(1/yy,
          title="C20 1/yy (from each cluster node)",
          layout='spring', repulsion=10, 
          maximum=max(1/dist_C0,1/dist_C4,1/dist_C12,1/dist_C24,1/dist_C16,#/dist_C20,
                      1/dist_C28,1/dist_C32, na.rm=T), #IMPORTANT! (to SS - decide this after having more than one matrices to compare) -- max distance has to be chosen properly to scale across all plots
          vsize=nodesizessc,
          labels=legendctype[g$graphAttributes$Nodes$names,]$allcelltypes,
          label.scale=F,
          label.cex=1,
          curve=1.75, arrows=T, diag=F,
          node.label.offset=c(.5,2),
          edge.color="darkgray", edge.width=1.75, fade=T,
          minimum=1/250,
          borders=F,
          color=colorlist_C20[g$graphAttributes$Nodes$names])
legend("bottomleft", 
       legend=levels(as.factor(legendctype$maintype))[levels(as.factor(legendctype$maintype)) %nin% "Other"], 
       col = cols , 
       bty = "n", pch=20 , pt.cex = 2, cex = 0.75,
       text.col="black" , horiz = F)

g<-qgraph(1/t(yy), DoNotPlot=T) #save qgraph object
g_node_ind<-as.numeric(g$graphAttributes$Nodes$names)
nodesizes<-pct_C20[g_node_ind]
nodesizessc<-log(1.5+nodesizes)*3 #scale nodesizes
g<-qgraph(1/t(yy), 
          title="C20 1/t(yy) (to each cluster node)",
          layout='spring', repulsion=10, 
          maximum=max(1/dist_C0,1/dist_C4,1/dist_C12,1/dist_C24,1/dist_C16,#1/dist_C20,
                      1/dist_C28,1/dist_C32, na.rm=T), #IMPORTANT! (to SS - decide this after having more than one matrices to compare) -- max distance has to be chosen properly to scale across all plots
          vsize=nodesizessc,
          labels=legendctype[g$graphAttributes$Nodes$names,]$allcelltypes,
          label.scale=F,
          label.cex=1,
          curve=1.75, arrows=T, diag=F,
          node.label.offset=c(.5,2),
          edge.color="darkgray", edge.width=1.75, fade=T,
          minimum=1/250,
          borders=F,
          color=colorlist_C20[g$graphAttributes$Nodes$names])
legend("bottomleft", 
       legend=levels(as.factor(legendctype$maintype))[levels(as.factor(legendctype$maintype)) %nin% "Other"], 
       col = cols , 
       bty = "n", pch=20 , pt.cex = 2, cex = 0.75,
       text.col="black" , horiz = F)


dev.off()



#for C24
pdf("Distance_Relationships_C24.pdf",width=8,height=6)

xx<-dist_C24
yy<-xx[as.character(sort(as.numeric(rownames(xx)))),#make sure all rows and cols are ordered
       as.character(sort(as.numeric(colnames(xx))))]

colorlist_C24<-colorlist[as.numeric(colnames(mat_C24))] #set color
names(colorlist_C24)<-as.character(colnames(mat_C24)) #set color reference names

g<-qgraph(1/yy, DoNotPlot=T) #save qgraph object
g_node_ind<-as.numeric(g$graphAttributes$Nodes$names)
nodesizes<-pct_C24[g_node_ind]
nodesizessc<-log(1.5+nodesizes)*3 #scale nodesizes
g<-qgraph(1/yy,
          title="C24 1/yy (from each cluster node)",
          layout='spring', repulsion=10, 
          maximum=max(1/dist_C0,1/dist_C4,1/dist_C12,1/dist_C24,1/dist_C16,#1/dist_C20,
                      1/dist_C28,1/dist_C32, na.rm=T), #IMPORTANT! (to SS - decide this after having more than one matrices to compare) -- max distance has to be chosen properly to scale across all plots
          vsize=nodesizessc,
          labels=legendctype[g$graphAttributes$Nodes$names,]$allcelltypes,
          label.scale=F,
          label.cex=1,
          curve=1.75, arrows=T, diag=F,
          node.label.offset=c(.5,2),
          edge.color="darkgray", edge.width=1.75, fade=T,
          minimum=1/250,
          borders=F,
          color=colorlist_C24[g$graphAttributes$Nodes$names])
legend("bottomleft", 
       legend=levels(as.factor(legendctype$maintype))[levels(as.factor(legendctype$maintype)) %nin% "Other"], 
       col = cols , 
       bty = "n", pch=20 , pt.cex = 2, cex = 0.75,
       text.col="black" , horiz = F)

g<-qgraph(1/t(yy), DoNotPlot=T) #save qgraph object
g_node_ind<-as.numeric(g$graphAttributes$Nodes$names)
nodesizes<-pct_C24[g_node_ind]
nodesizessc<-log(1.5+nodesizes)*3 #scale nodesizes
g<-qgraph(1/t(yy), 
          title="C24 1/t(yy) (to each cluster node)",
          layout='spring', repulsion=10, 
          maximum=max(1/dist_C0,1/dist_C4,1/dist_C12,1/dist_C24,1/dist_C16,#1/dist_C20,
                      1/dist_C28,1/dist_C32, na.rm=T), #IMPORTANT! (to SS - decide this after having more than one matrices to compare) -- max distance has to be chosen properly to scale across all plots
          vsize=nodesizessc,
          labels=legendctype[g$graphAttributes$Nodes$names,]$allcelltypes,
          label.scale=F,
          label.cex=1,
          curve=1.75, arrows=T, diag=F,
          node.label.offset=c(.5,2),
          edge.color="darkgray", edge.width=1.75, fade=T,
          minimum=1/250,
          borders=F,
          color=colorlist_C24[g$graphAttributes$Nodes$names])
legend("bottomleft", 
       legend=levels(as.factor(legendctype$maintype))[levels(as.factor(legendctype$maintype)) %nin% "Other"], 
       col = cols , 
       bty = "n", pch=20 , pt.cex = 2, cex = 0.75,
       text.col="black" , horiz = F)


dev.off()

#for C28
pdf("Distance_Relationships_C28.pdf",width=8,height=6)

xx<-dist_C28
yy<-xx[as.character(sort(as.numeric(rownames(xx)))),#make sure all rows and cols are ordered
       as.character(sort(as.numeric(colnames(xx))))]

colorlist_C28<-colorlist[as.numeric(colnames(mat_C28))] #set color
names(colorlist_C28)<-as.character(colnames(mat_C28)) #set color reference names

g<-qgraph(1/yy, DoNotPlot=T) #save qgraph object
g_node_ind<-as.numeric(g$graphAttributes$Nodes$names)
nodesizes<-pct_C28[g_node_ind]
nodesizessc<-log(1.5+nodesizes)*3 #scale nodesizes
g<-qgraph(1/yy,
          title="C28 1/yy (from each cluster node)",
          layout='spring', repulsion=10, 
          maximum=max(1/dist_C0,1/dist_C4,1/dist_C12,1/dist_C24,1/dist_C16,#1/dist_C20,
                      1/dist_C28,1/dist_C32, na.rm=T), #IMPORTANT! (to SS - decide this after having more than one matrices to compare) -- max distance has to be chosen properly to scale across all plots
          vsize=nodesizessc,
          labels=legendctype[g$graphAttributes$Nodes$names,]$allcelltypes,
          label.scale=F,
          label.cex=1,
          curve=1.75, arrows=T, diag=F,
          node.label.offset=c(.5,2),
          edge.color="darkgray", edge.width=1.75, fade=T,
          minimum=1/250,
          borders=F,
          color=colorlist_C28[g$graphAttributes$Nodes$names])
legend("bottomleft", 
       legend=levels(as.factor(legendctype$maintype))[levels(as.factor(legendctype$maintype)) %nin% "Other"], 
       col = cols , 
       bty = "n", pch=20 , pt.cex = 2, cex = 0.75,
       text.col="black" , horiz = F)

g<-qgraph(1/t(yy), DoNotPlot=T) #save qgraph object
g_node_ind<-as.numeric(g$graphAttributes$Nodes$names)
nodesizes<-pct_C28[g_node_ind]
nodesizessc<-log(1.5+nodesizes)*3 #scale nodesizes
g<-qgraph(1/t(yy), 
          title="C28 1/t(yy) (to each cluster node)",
          layout='spring', repulsion=10, 
          maximum=max(1/dist_C0,1/dist_C4,1/dist_C12,1/dist_C24,1/dist_C16,#1/dist_C20,
                      1/dist_C28,1/dist_C32, na.rm=T), #IMPORTANT! (to SS - decide this after having more than one matrices to compare) -- max distance has to be chosen properly to scale across all plots
          vsize=nodesizessc,
          labels=legendctype[g$graphAttributes$Nodes$names,]$allcelltypes,
          label.scale=F,
          label.cex=1,
          curve=1.75, arrows=T, diag=F,
          node.label.offset=c(.5,2),
          edge.color="darkgray", edge.width=1.75, fade=T,
          minimum=1/250,
          borders=F,
          color=colorlist_C28[g$graphAttributes$Nodes$names])
legend("bottomleft", 
       legend=levels(as.factor(legendctype$maintype))[levels(as.factor(legendctype$maintype)) %nin% "Other"], 
       col = cols , 
       bty = "n", pch=20 , pt.cex = 2, cex = 0.75,
       text.col="black" , horiz = F)


dev.off()



#for C32
pdf("Distance_Relationships_C32.pdf",width=8,height=6)

xx<-dist_C32
yy<-xx[as.character(sort(as.numeric(rownames(xx)))),#make sure all rows and cols are ordered
       as.character(sort(as.numeric(colnames(xx))))]

colorlist_C32<-colorlist[as.numeric(colnames(mat_C32))] #set color
names(colorlist_C32)<-as.character(colnames(mat_C32)) #set color reference names

g<-qgraph(1/yy, DoNotPlot=T) #save qgraph object
g_node_ind<-as.numeric(g$graphAttributes$Nodes$names)
nodesizes<-pct_C32[g_node_ind]
nodesizessc<-log(1.5+nodesizes)*3 #scale nodesizes
g<-qgraph(1/yy,
          title="C32 1/yy (from each cluster node)",
          layout='spring', repulsion=10, 
          maximum=max(1/dist_C0,1/dist_C4,1/dist_C12,1/dist_C24,1/dist_C16,#1/dist_C20,
                      1/dist_C28,1/dist_C32, na.rm=T), #IMPORTANT! (to SS - decide this after having more than one matrices to compare) -- max distance has to be chosen properly to scale across all plots
          vsize=nodesizessc,
          labels=legendctype[g$graphAttributes$Nodes$names,]$allcelltypes,
          label.scale=F,
          label.cex=1,
          curve=1.75, arrows=T, diag=F,
          node.label.offset=c(.5,2),
          edge.color="darkgray", edge.width=1.75, fade=T,
          minimum=1/250,
          borders=F,
          color=colorlist_C32[g$graphAttributes$Nodes$names])
legend("bottomleft", 
       legend=levels(as.factor(legendctype$maintype))[levels(as.factor(legendctype$maintype)) %nin% "Other"], 
       col = cols , 
       bty = "n", pch=20 , pt.cex = 2, cex = 0.75,
       text.col="black" , horiz = F)

g<-qgraph(1/t(yy), DoNotPlot=T) #save qgraph object
g_node_ind<-as.numeric(g$graphAttributes$Nodes$names)
nodesizes<-pct_C32[g_node_ind]
nodesizessc<-log(1.5+nodesizes)*3 #scale nodesizes
g<-qgraph(1/t(yy), 
          title="C32 1/t(yy) (to each cluster node)",
          layout='spring', repulsion=10, 
          maximum=max(1/dist_C0,1/dist_C4,1/dist_C12,1/dist_C24,1/dist_C16,#1/dist_C20,
                      1/dist_C28,1/dist_C32, na.rm=T), #IMPORTANT! (to SS - decide this after having more than one matrices to compare) -- max distance has to be chosen properly to scale across all plots
          vsize=nodesizessc,
          labels=legendctype[g$graphAttributes$Nodes$names,]$allcelltypes,
          label.scale=F,
          label.cex=1,
          curve=1.75, arrows=T, diag=F,
          node.label.offset=c(.5,2),
          edge.color="darkgray", edge.width=1.75, fade=T,
          minimum=1/250,
          borders=F,
          color=colorlist_C32[g$graphAttributes$Nodes$names])
legend("bottomleft", 
       legend=levels(as.factor(legendctype$maintype))[levels(as.factor(legendctype$maintype)) %nin% "Other"], 
       col = cols , 
       bty = "n", pch=20 , pt.cex = 2, cex = 0.75,
       text.col="black" , horiz = F)


dev.off()
