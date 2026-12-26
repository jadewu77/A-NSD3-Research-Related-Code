
cd8t <- subset(tcell,DefineTypes %in% c('CD8Tem','CD8Tex','CD8Temra'))

cd8t <- cd8t %>% 
  RunHarmony("orig.ident", plot_convergence = TRUE,max.iter.harmony = 30)
harmony_embeddings <- Embeddings(cd8t, 'harmony')
cd8t <- cd8t %>% 
  RunUMAP(reduction = "harmony", dims = 1:15) %>% 
  FindNeighbors(reduction = "harmony", dims = 1:15)

cd8t <- FindClusters(cd8t, resolution = 0.8, algorithm = 1)
DimPlot(cd8t,label = T)
markers <- FindAllMarkers(subset(cd8t,downsample=100),logfc.threshold = 0.25,min.pct = 0.2,only.pos = T)


CellLineage <- list(CD8Tm=c('Tcf7','Itgb7','Cxcr3'),CD8Tem=c('Gzma','Gzmk'),CD8Temra=c('Xcl1','Ifng','Ccl4'),
  CD8Tex=c('Pdcd1','Havcr2','Tox')
)
CellLineageMarkers <- data.frame(Markers=unlist(CellLineage),DefineTypes=rep(names(CellLineage),times=unlist(lapply(CellLineage,length))))
CellLineageMarkers <- CellLineageMarkers[!duplicated(CellLineageMarkers$Markers),]

ModifyCl <- list(CD8Tem=c(3,2),CD8Temra =c(7),CD8Tex=c(4,5,0,6,1)
)

DefineTypes <- data.frame(RNA_snn_res.1.2 = unlist(ModifyCl),DefineTypes=rep(names(ModifyCl),times=unlist(lapply(ModifyCl,length))))

cd8t@meta.data$DefineTypes2 <- DefineTypes$DefineTypes[match(cd8t$RNA_snn_res.1.2,DefineTypes$RNA_snn_res.1.2)]
cd8t$DefineTypes2 <- factor(cd8t$DefineTypes2,levels = names(ModifyCl))
Idents(cd8t) <- 'DefineTypes2'
col <- c("#f9e07f","#d46c4e","#43978d","#758eb7")

DimPlot(cd8t,cols = col)
DotPlot(cd8t,features =CellLineageMarkers$Markers,group.by = 'DefineTypes2')+theme(axis.text.x = element_text(angle=90,vjust=0.5,hjust=1))+
  scale_color_distiller(palette = "RdBu") 

SubCellsDisA_T <- table(cd8t@meta.data[,c("sample","DefineTypes2")]) %>% 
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
                    values=col[1:length(unique(SubCellsDisA_C$CellTypes))],name="",guide=F)+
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
                    values= col[1:length(unique(SubCellsDisA_C$CellTypes))], name="") +
  #ggtitle(name) +  # 使用 ggtitle 来设置标题
  theme(axis.text.x=element_text(color = "black", vjust=0.5), 
        panel.background = element_blank(), panel.grid=element_blank(), strip.background = element_blank(), strip.text = element_text(size=16),
        legend.title=element_blank(), axis.text.y=element_text(color = "black"),
        axis.title.x = element_blank(), axis.line = element_line(color="black"))









