set.seed(42)
options(stringsAsFactors = F)

set.seed(42)
WholeTissuData1 <- NormalizeData(WholeTissuData1)
WholeTissuData1 <- FindVariableFeatures(object = WholeTissuData1 , mean.function = ExpMean, dispersion.function = LogVMR)
WholeTissuData1 <- ScaleData(object =  WholeTissuData1 )
WholeTissuData1 <- RunPCA(object =  WholeTissuData1 ,  npcs = 50, verbose = FALSE)
WholeTissueHarmony <- WholeTissuData1 %>% 
  RunHarmony("orig.ident", plot_convergence = TRUE,max.iter.harmony = 30)
harmony_embeddings <- Embeddings(WholeTissueHarmony, 'harmony')
WholeTissueHarmony <- WholeTissueHarmony %>% 
  RunUMAP(reduction = "harmony", dims = 1:30) %>% 
  FindNeighbors(reduction = "harmony", dims = 1:30)
WholeTissueHarmony <- FindClusters(WholeTissueHarmony, resolution = 0.8, algorithm = 1)
DimPlot(WholeTissueHarmony,label = T)


ModifyCl <- list(NK=c(0,7,14,6,18),TCell=c(3,5,16,10,17,11),
                 BCell =c(13),Macro=c(1,2,20,12,15),Mast=c(4,21),Neutrophil=c(8),
                 DC=c(9,19))
DefineTypes <- data.frame(RNA_snn_res.0.6 = unlist(ModifyCl),DefineTypes=rep(names(ModifyCl),times=unlist(lapply(ModifyCl,length))))

WholeTissueHarmony@meta.data$MainTypes2 <- DefineTypes$DefineTypes[match(WholeTissueHarmony$RNA_snn_res.0.6,DefineTypes$RNA_snn_res.0.6)]
WholeTissueHarmony$MainTypes2 <- factor(WholeTissueHarmony$MainTypes2,levels = names(ModifyCl))
Idents(WholeTissueHarmony) <- 'MainTypes2'
maincol <- c('#E04832','#FBBA73','#F6F090','#B8DEEC','#85BAD9','#5488BF','#BFBEBE')
DimPlot(WholeTissueHarmony,cols = maincol)
DotPlot(WholeTissueHarmony,features =CellLineageMarkers$Markers)+theme(axis.text.x = element_text(angle=90,vjust=0.5,hjust=1))+
  scale_color_distiller(palette = "RdBu") 

exper <- data.frame(outname=unique(WholeTissueHarmony$orig.ident), sample=c('sh_NT','sh_P1','sh_SET'))
WholeTissueHarmony$sample <- exper$sample[match(WholeTissueHarmony$orig.ident,exper$outname)]
SubCellsDisA_T <- table(WholeTissueHarmony@meta.data[,c("sample","MainTypes2")]) %>% 
  data.frame %>% set_colnames(c("Class","CellTypes","Number"))

SubCellsDisA_C <- lapply(split(SubCellsDisA_T,SubCellsDisA_T$Class),function(X){
  X%>% dplyr::mutate(Per=100*Number/sum(Number))
}) %>% dplyr::bind_rows(.)

ggplot(data = SubCellsDisA_C, aes(x = Class, y= CellTypes)) + #log2(as.numeric(CopyNumber)))
  geom_tile(aes(fill=CellTypes),color="black")+
  geom_text(aes(label= paste0(round(Per,2),"%")),size = 4)+
  coord_fixed(ratio = 0.75)+
  scale_x_discrete(limits=c("sh_NT","sh_P1","sh_SET"))+
  scale_y_discrete(limits = rev(unique(SubCellsDisA_C$CellTypes)))+
  labs(y="percentage(%)")+
  #scale_x_discrete(limits=names(EachSampleClusterDisC))+
  scale_fill_manual(limits= unique(SubCellsDisA_C$CellTypes),
                    values=maincol[1:length(unique(SubCellsDisA_C$CellTypes))],name="",guide=F)+
  theme(axis.text=element_text(color = "black",size = 16),
        panel.background = element_blank(),panel.grid=element_blank(),
        axis.text.y=element_text(color = "black",size = 12),axis.text.x = element_text(angle = 45,vjust = 0.5,size = 12),axis.ticks = element_blank(),
        axis.title = element_blank(),legend.text = element_text(size=8))

ggplot(data = SubCellsDisA_C, aes(x = Class, fill=CellTypes, y=Per)) + #log2(as.numeric(CopyNumber)))
  geom_bar(stat = "identity", width = 0.6) +
  scale_y_continuous(expand=c(0,0)) + labs(y="percentage(%)") +
  #facet_wrap(~Class) +
  #scale_x_discrete(limits=c("old","young")) +
  scale_fill_manual(limits=unique(SubCellsDisA_C$CellTypes),
                    values= maincol[1:length(unique(SubCellsDisA_C$CellTypes))], name="") +
  #ggtitle(name) +  # 使用 ggtitle 来设置标题
  theme(axis.text.x=element_text(color = "black", vjust=0.5), 
        panel.background = element_blank(), panel.grid=element_blank(), strip.background = element_blank(), strip.text = element_text(size=16),
        legend.title=element_blank(), axis.text.y=element_text(color = "black"),
        axis.title.x = element_blank(), axis.line = element_line(color="black"), legend.text = element_text(size=16))






