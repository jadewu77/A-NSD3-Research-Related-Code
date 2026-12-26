data <- as(as.matrix(cd8t@assays$RNA@counts), 'sparseMatrix')
pd <- new('AnnotatedDataFrame', data = cd8t@meta.data)
fData <- data.frame(gene_short_name = row.names(data), row.names = row.names(data))
fd <- new('AnnotatedDataFrame', data = fData)
cds <- newCellDataSet(data,
                      phenoData = pd,
                      featureData = fd,
                      expressionFamily = negbinomial.size())

sub <- estimateSizeFactors(cds) ### 计算Size_factor
sub <- estimateDispersions(sub) ### 计算Size_factor，评估离散度

diff_test_res <- differentialGeneTest(sub,fullModelFormulaStr = "~DefineTypes2")
#write.table(diff_test_res,file="train.monocle.DEG.xls",col.names=T,row.names=F,sep="\t",quote=F)
ordering_genes <- row.names (subset(diff_test_res, qval < 1e-100)) ###Inte the DE genes for construct paths
sub <- setOrderingFilter(sub, ordering_genes)
plot_ordering_genes(sub)
sub <- reduceDimension(
  sub,
  max_components = 2,
  method = "DDTree")
sub <- orderCells(sub,root_state = 5)
table(sub@phenoData@data$State)

express_genes <- VariableFeatures(cd8t)
sub <- setOrderingFilter(sub,express_genes)
plot_ordering_genes(sub)
sub <- reduceDimension(
  sub,
  max_components = 2,
  method = "DDTree")
sub <- orderCells(sub)
table(sub@phenoData@data$State)


plot_cell_trajectory(sub,
                     color_by = "DefineTypes2",theta = -90,show_branch_points = F)+scale_color_manual(values = col )+theme(legend.position = "right")#+facet_wrap(~DefineTypes,nrow = 1)

plot_cell_trajectory(sub, 
                     color_by = "Pseudotime",theta = -90,show_branch_points = F)+theme(legend.position = "right")#+facet_wrap(~DefineTypes)
plot_cell_trajectory(sub, 
                     color_by = "State",theta = -90,show_branch_points = F)+theme(legend.position = "right")#+facet_wrap(~DefineTypes)


cd8t$pseudotime <- sub$Pseudotime[match(rownames(cd8t@meta.data),rownames(sub@phenoData))]
FeaturePlot(cd8t,'pseudotime',cols = c("#F0F921FF", "#7301A8FF"))

FeaturePlot(cd8t,'pseudotime',cols = plasma(10))


df <- Biobase::pData(sub)

Tex <- df %>% dplyr::filter(DefineTypes2 %in% c('CD8Tem','CD8Tex'
))#Tex

groupcol <- c('#648feb','#dc7a79','#01c5ac')

ggplot(Tex, aes(x = Pseudotime, color = sample, fill = sample)) +
  geom_density(#aes(y = after_stat(scaled)),  # 如果想标准化密度曲线可以加这行
               bw = 0.5, size = 1, alpha = 0.5) +
  theme_classic() +
  scale_color_manual(values = groupcol) +
  scale_fill_manual(values = groupcol)


Pdf <- Tex %>% tibble::rownames_to_column("cells") %>% dplyr::select(c(sample,cells,Pseudotime,State)) 
Tex.genes <- c("Btla","Ctla4","Havcr2","Tcf7","Pdcd1","Tox","Ifng","Gzmb","Tigit","Lag3")

for (i in Tex.genes){
  genedata=data.frame(exp=cd8t@assays$RNA@data[i,],cells=names(cd8t$orig.ident))
  rownames(genedata)=NULL
  pt_detail1=merge(Pdf,genedata,by="cells")
  p1 <-ggplot(pt_detail1,aes(x=Pseudotime,y=exp,color=sample))+geom_smooth()+theme_classic()+theme(legend.position = "none")+ggtitle(i)+scale_color_manual(values = groupcol)
  assign(paste("genes",i,sep="_"),p1)
}

CombinePlots(plots = list(genes_Ctla4,genes_Havcr2,genes_Pdcd1,
                          genes_Tox,genes_Lag3),ncol = 5)




plot_cell_trajectory(sub, color_by = "State",theta = -90,show_branch_points = F)+theme(legend.position = "right")



cd8t@meta.data$Texterm <- apply(cd8t@assays$RNA@data[rownames(cd8t@assays$RNA@data) %in% TcellPathways$Texterm,],2,mean)


genedata <- cd8t@meta.data %>% dplyr::select(c('Texterm')) %>% set_colnames("Score") %>% tibble::rownames_to_column("cells")
rownames(genedata)=NULL
pt_detail1=merge(Pdf,genedata,by="cells")
ggplot(pt_detail1,aes(x=Pseudotime,y=Score,color=sample))+geom_smooth()+theme_classic()+theme(legend.position = "none")+ggtitle('Texterm')+scale_color_manual(values = groupcol)
 

color_panel <- c("sh_NT" = '#648feb',
                 "sh_P1" = '#dc7a79',
                 "sh_SET" = '#01c5ac')

ggplot(cd8t@meta.data, aes(x = sample, y = Texterm)) + 
  geom_violin(aes(fill = sample), alpha = 0.3) +   
  scale_fill_manual(values = color_panel) +
  geom_boxplot(aes(fill = sample), width = 0.2, alpha = 1, outlier.colour = NA) + 
  labs(y = 'Texterm Score', x = NULL) + 
  theme(panel.background = element_blank(), 
        axis.line = element_line(colour = "black"), 
        plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(size = 12, angle = 45, vjust = 1, hjust = 1, color = "black"),
        axis.text.y = element_text(size = 9, color = "black")) +#+
  ggpubr::stat_compare_means(comparisons = list(c("sh_NT", "sh_P1"),
                                                c("sh_P1", "sh_SET"),c("sh_NT", "sh_SET")),method = 'wilcox')

