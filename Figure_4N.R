crcmut <- read_rds('crcmut.rds.gz')
crcmutkras <- subset(crcmut,KRAS_group=='MUT')
crcmutepi <- subset(crcmutkras, MainTypes == "Epithelial")
crcmutepi <- AddModuleScore(crcmutepi, features = list(NSD3Related = c("WHSC1L1", "HDAC2", "SAP18")), name = "NSD3Related")
colnames(crcmutepi@meta.data)[16] <- 'NSD3Related'
crcmutcd8 <- subset(crcmutkras,MainTypes == 'CD8T')


tumor_res <- crcmutepi@meta.data %>%
  group_by(Sample) %>%
  summarise(NSD3Related = mean(NSD3Related)) 
tumor_res$level <- ifelse(tumor_res$NSD3Related > median(tumor_res$NSD3Related),'High','Low')


################GSEA###################
crcmutcd8$NSD3related_level <- tumor_res$level[match(crcmutcd8$Sample,tumor_res$Sample)]
Idents(crcmutcd8) <- "NSD3related_level"

deg_res <- FindMarkers(crcmutcd8, 
                       ident.1 = "High", 
                       ident.2 = "Low", 
                       logfc.threshold = 0, 
                       min.pct = 0.1, 
                       test.use = "wilcox") 

deg_res$gene <- rownames(deg_res)
gene_list <- deg_res$avg_log2FC
names(gene_list) <- deg_res$gene

pathway_list <- m_df %>% 
  split(x = .$gene_symbol, f = .$gs_name)

library(fgsea)
m_t2g <- msigdbr(species = "Homo sapiens", category = "C5", subcategory = "BP") %>% 
  filter(gs_name %in% c(
    "GOBP_INFLAMMATORY_RESPONSE",
    "GOBP_RESPONSE_TO_INTERFERON_GAMMA"
  )) %>% 
  dplyr::select(gs_name, gene_symbol)

gene_list <- sort(gene_list, decreasing = TRUE)
gsea_results <- GSEA(gene_list, 
                     TERM2GENE = m_t2g, 
                     pvalueCutoff = 1, 
                     minGSSize = 1, 
                     maxGSSize = 500, 
                     eps = 0) 


target_ids <- gsea_results@result$ID[1:2] 

pdf('gsea.pdf',width = 6,height = 4.5)
enrichplot::gseaplot2(gsea_results, 
                      geneSetID = target_ids, 
                      color = c("#3da6ae", "#8887cb"), 
                      pvalue_table = TRUE,       
                      ES_geom = "line",
                      subplots = 1:2)       
dev.off()
