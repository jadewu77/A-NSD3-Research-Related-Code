# density plot
# sparkling density plot
theme_black <- function(base_size = 12, base_family = "") {
  theme_grey(base_size = base_size, base_family = base_family) %+replace%
    theme(
      axis.line = element_blank(),
      axis.text.x = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks = element_blank(),
      axis.title.x = element_blank(),
      axis.title.y = element_blank(),
      legend.background = element_rect(color = NA, fill = "black"),
      legend.key = element_rect(color = "white",  fill = "black"),
      legend.key.size = unit(1.2, "lines"),
      legend.key.height = NULL,
      legend.key.width = NULL,
      legend.text = element_text(size = base_size*0.8, color = "white"),
      legend.title = element_text(size = base_size*0.8, face = "bold", hjust = 0, color = "white"),
      legend.position = "none",
      legend.text.align = NULL,
      legend.title.align = NULL,
      legend.direction = "vertical",
      legend.box = NULL,
      panel.background = element_rect(fill = "black", color  =  NA),
      panel.border = element_blank(),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.spacing = unit(0, "lines"),
      strip.background = element_rect(fill = "grey30", color = "grey10"),
      strip.text.x = element_text(size = base_size*0.8, color = "white"),
      strip.text.y = element_text(size = base_size*0.8, color = "white",angle = -90),
      plot.background = element_rect(color = "black", fill = "black"),
      plot.title = element_text(size = base_size*1.2, color = "white"),
      plot.margin = unit(rep(0, 4), "lines")
    )
}
get_density <- function(x, y, ...) {
  dens <- MASS::kde2d(x, y, ...)
  ix <- findInterval(x, dens$x)
  iy <- findInterval(y, dens$y)
  ii <- cbind(ix, iy)
  return(dens$z[ii])
}
umapColor <- c("#6DCCDD","#9ACBDE","#C8CADF","#EDC6DD","#F092B1","#F27FA5","#F47892",
               "#F6A395","#F8AD77","#E7B080","#C9AFA2","#ABADC5","#AEB9AC","#B9C984",
               "#C4DA5D")


Idents(tcell) <- tcell$sample
coord = Embeddings(object = tcell, reduction = "umap")
coord = coord[,c(1,2)]
colnames(coord) = c("UMAP_1", "UMAP_2")
coord = data.frame(ID = rownames(coord), coord)
meta = tcell@meta.data
meta = data.frame(ID = rownames(meta), meta,stringsAsFactors = F)
meta = left_join(meta, coord, by = 'ID')

minNum <- min(table(meta$sample))

meta <- meta %>%
  group_by(sample) %>%
  slice_sample(n = minNum)
meta$sample <- factor(meta$sample,levels = c('sh_NT','sh_P1','sh_SET'))

data <- cbind(Embeddings(tcell[['umap']]), FetchData(tcell, c('sample', 'DefineTypes')))

##shnt
meta_tin <- data[data$sample == 'sh_NT',]

ggplot(data = meta_tin, mapping = aes(x = UMAP_1, y = UMAP_2)) +
  stat_density_2d(aes(fill = ..density..), geom = "raster", contour = F) +
  geom_point(color = 'white', size = .05) +
  scale_fill_viridis(option="magma") +
  theme_black()

##shP1
meta_tin <- data[data$sample == 'sh_P1',]

ggplot(data = meta_tin, mapping = aes(x = UMAP_1, y = UMAP_2)) +
  stat_density_2d(aes(fill = ..density..), geom = "raster", contour = F) +
  geom_point(color = 'white', size = .05) +
  scale_fill_viridis(option="magma") +
  theme_black()

##shSET
meta_tin <- data[data$sample == 'sh_SET',]

ggplot(data = meta_tin, mapping = aes(x = UMAP_1, y = UMAP_2)) +
  stat_density_2d(aes(fill = ..density..), geom = "raster", contour = F) +
  geom_point(color = 'white', size = .05) +
  scale_fill_viridis(option="magma") +
  theme_black()

