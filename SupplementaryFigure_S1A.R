crcmut <- read_rds('/work/wsy/collaboration/PXF/NSD3/v1/result/crcmut.rds.gz')
crcmutkras <- subset(crcmut,KRAS_group == 'MUT')
crcmutkras$NSD3 <- crcmutkras@assays$RNA@data['WHSC1L1',]


#########通过Epi的NSD3给样本分类#################
crcepi <- subset(crcmutkras,MainTypes == 'Epithelial')
exp_data <- data.frame(
  expression = crcepi@assays$RNA@data['WHSC1L1', ],
  sample_id = crcepi$Sample 
)
sample_means <- exp_data %>%
  group_by(sample_id) %>%
  summarize(mean_NSD3 = mean(expression))
sample_means <- sample_means %>%
  mutate(NSD3_Group = ifelse(mean_NSD3 > median(sample_means$mean_NSD3), "High", "Low"))

crcmutkras$NSD3_group <- sample_means$NSD3_Group[match(crcmutkras$Sample,sample_means$sample_id)]

##############对tnk进行分析#######################
tnk <- subset(crcmutkras,MainTypes %in% c('NK','CD8T','CD4Treg') & Class == 'Tumor')

Cytotoxicity <- c("GZMA", "GZMB", "GZMH", "GZMK", "GZMH", "NKG7", "PRF1", "KLRF1", "KLRK1", "FCGR3A",
                  "CSF1", "IL10RA", "IL16", "IL17RA", "IL18RAP", "IL21R", "IL2RB", "IL2RG", "IL32", "IL9R",
                  'IFNG', 'TNF')
tnk <- AddModuleScore(tnk,features = list(Cytotoxicity=Cytotoxicity),name = 'Cytotoxicity')


pdf('TNK_Cyto.pdf',width = 4.5,height = 5)
ggplot(tnk@meta.data, aes(x = NSD3_group, y = Cytotoxicity1)) + 
  geom_violin(aes(fill = NSD3_group), alpha = 0.3) +   
  scale_fill_manual(values = c("High" = "#ac99d2", "Low" = "#ffdd8e")) +
  geom_boxplot(aes(fill = NSD3_group), width = 0.2, alpha = 1, outlier.colour = NA) + 
  labs(y = 'Cytotoxicity Score', x = NULL) + 
  theme(panel.background = element_blank(), 
        axis.line = element_line(colour = "black"), 
        plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(size = 12, angle = 45, vjust = 1, hjust = 1, color = "black"),
        axis.text.y = element_text(size = 9, color = "black")) +
  ggpubr::stat_compare_means(comparisons = list(c('High','Low')))
dev.off()



hallmark_data <- msigdbr(species = "Homo sapiens", category = "H")
target_hallmark <- c("HALLMARK_INTERFERON_ALPHA_RESPONSE")

hm_list <- hallmark_data %>%
  filter(gs_name %in% target_hallmark) %>%
  split(x = .$gene_symbol, f = .$gs_name)

tnk <- AddModuleScore(tnk,features = hm_list[[1]], name = names(hm_list)[[1]])
pdf('TNK_ifna.pdf',width = 4.5,height = 5)
ggplot(tnk@meta.data, aes(x = NSD3_group, y = HALLMARK_INTERFERON_ALPHA_RESPONSE1)) + 
  geom_violin(aes(fill = NSD3_group), alpha = 0.3) +   
  scale_fill_manual(values = c("High" = "#ac99d2", "Low" = "#ffdd8e")) +
  geom_boxplot(aes(fill = NSD3_group), width = 0.2, alpha = 1, outlier.colour = NA) + 
  labs(y = 'HALLMARK_INTERFERON_ALPHA_RESPONSE Score', x = NULL) + 
  theme(panel.background = element_blank(), 
        axis.line = element_line(colour = "black"), 
        plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(size = 12, angle = 45, vjust = 1, hjust = 1, color = "black"),
        axis.text.y = element_text(size = 9, color = "black")) +
  ggpubr::stat_compare_means(comparisons = list(c('High','Low')))
dev.off()







