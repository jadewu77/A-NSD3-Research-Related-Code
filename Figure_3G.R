CellLineage <- list(
  CD4Tn=c('Cd4','Tcf7','Il7r'),CD4Tm=c('Gpr183','Cxcr6','Ifitm1'),CD4Treg=c('Foxp3','Ctla4'),Th_like=c('Cd200','Lag3','Ccl1'),CD4Temra=c('Gzma','Tyrobp'),
  CD8Tem=c('Gzmk','Hopx','Ccl5'),CD8Tex=c('Gzmb','Havcr2','Pdcd1','Lag3'),CD8Temra=c('Xcl1','Ifng','Ccl4'),
  ISG_T=c('Isg15','Ifit3'),proliferating=c('Stmn1','Top2a')
)

CellLineageMarkers <- data.frame(Markers=unlist(CellLineage),DefineTypes=rep(names(CellLineage),times=unlist(lapply(CellLineage,length))))
CellLineageMarkers <- CellLineageMarkers[!duplicated(CellLineageMarkers$Markers),]


tcell <- subset(WholeTissueHarmony,MainTypes == 'TCell')
tcell <- tcell %>% 
  RunHarmony("orig.ident", plot_convergence = TRUE,max.iter.harmony = 30)
harmony_embeddings <- Embeddings(tcell, 'harmony')
tcell <- tcell %>% 
  RunUMAP(reduction = "harmony", dims = 1:30) %>% 
  FindNeighbors(reduction = "harmony", dims = 1:30)
tcell <- FindClusters(tcell, resolution = 0.8, algorithm = 1)
DimPlot(tcell,label = T)


ModifyCl <- list(CD4Tn=c(1),CD4Tm=c(0),CD4Treg=c(6,2,7,14,15),Th_like=c(3),CD4Temra=c(13),
                 CD8Tem=c(9),CD8Tex=c(4,8),CD8Temra=c(16),
                 ISG_T=c(12),proliferating=c(11,5,10)
)

DefineTypes <- data.frame(RNA_snn_res.1.2 = unlist(ModifyCl),DefineTypes=rep(names(ModifyCl),times=unlist(lapply(ModifyCl,length))))

tcell@meta.data$DefineTypes <- DefineTypes$DefineTypes[match(tcell$RNA_snn_res.1.2,DefineTypes$RNA_snn_res.1.2)]
tcell$DefineTypes <- factor(tcell$DefineTypes,levels = names(ModifyCl))

DimPlot(tcell,cols = .cluster_cols,group.by = 'DefineTypes')

Idents(tcell) <- 'DefineTypes'

SubCellsDisA_T <- table(tcell@meta.data[,c("sample","DefineTypes")]) %>% 
  data.frame %>% set_colnames(c("Class","CellTypes","Number"))

SubCellsDisA_C <- lapply(split(SubCellsDisA_T,SubCellsDisA_T$Class),function(X){
  X%>% dplyr::mutate(Per=100*Number/sum(Number))
}) %>% dplyr::bind_rows(.)

ggplot(data = SubCellsDisA_C, aes(x = Class, y= CellTypes)) + #log2(as.numeric(CopyNumber)))
  geom_tile(aes(fill=CellTypes),color="black")+
  geom_text(aes(label= paste0(round(Per,2),"%")),size = 3)+
  coord_fixed(ratio = 0.75)+
  scale_x_discrete(limits=c("sh_NT","sh_P1","sh_SET"))+
  scale_y_discrete(limits = rev(unique(SubCellsDisA_C$CellTypes)))+
  labs(y="percentage(%)")+
  #scale_x_discrete(limits=names(EachSampleClusterDisC))+
  scale_fill_manual(limits= unique(SubCellsDisA_C$CellTypes),
                    values=.cluster_cols[1:length(unique(SubCellsDisA_C$CellTypes))],name="",guide=F)+
  theme(axis.text=element_text(color = "black",size = 12),
        panel.background = element_blank(),panel.grid=element_blank(),
        axis.text.y=element_text(color = "black",size = 12),axis.text.x = element_text(angle = 45,vjust = 0.5,size = 12),axis.ticks = element_blank(),
        axis.title = element_blank(),legend.text = element_text(size=8))

ggplot(data = SubCellsDisA_C, aes(x = Class, fill=CellTypes, y=Per)) + #log2(as.numeric(CopyNumber)))
  geom_bar(stat = "identity", width = 0.6) +
  scale_y_continuous(expand=c(0,0)) + labs(y="percentage(%)") +
  #facet_wrap(~Class) +
  #scale_x_discrete(limits=c("old","young")) +
  scale_fill_manual(limits=unique(SubCellsDisA_C$CellTypes),
                    values= .cluster_cols[1:length(unique(SubCellsDisA_C$CellTypes))], name="") +
  #ggtitle(name) +  # 使用 ggtitle 来设置标题
  theme(axis.text.x=element_text(color = "black", vjust=0.5), 
        panel.background = element_blank(), panel.grid=element_blank(), strip.background = element_blank(), strip.text = element_text(size=16),
        legend.title=element_blank(), axis.text.y=element_text(color = "black"),
        axis.title.x = element_blank(), axis.line = element_line(color="black"))



DotPlot(tcell,features =CellLineageMarkers$Markers)+theme(axis.text.x = element_text(angle=90,vjust=0.5,hjust=1))+
  scale_color_distiller(palette = "RdBu") 



