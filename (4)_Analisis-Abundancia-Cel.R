#===============================================
# TFM
#===============================================
# BLOQUE 4 - ABUNDANCIA CELULAR
#===============================================
# CONTENIDO
# 13) Estadística Milo
# 14) Wilcoxon test

#===============================================
# objeto utilizado:  
# pbmc.anotated <- readRDS(here("resultados", "2026-06-26-exp32-Resolution", "objeto-seurat-Anotación-combinada-sinEritrocitos-exp32.rds"))

# https://bioinformatics-core-shared-training.github.io/SingleCell_RNASeq_May23/UnivCambridge_ScRnaSeqIntro_Base/Markdowns/11_Differential_Abundance.html#03_Differential_abundance_between_conditions

# CREACIÓN DE CARPETA RESULTADOS Y ARCHIVO LOG
#-------------------------------------------------------------------------------
#rm(list = ls())
#rm(list = setdiff(ls(), c("exp.hoy", "exp", "dir", "runlog", "results.dir", "pbmc.anotated")))

exp <- "exp39" 
fecha <- "2026-07-21-"
exp.hoy <- paste0(fecha, "-",exp, "-Abundancia-Celltype")   

# here() para construir la ruta relativa desde la raíz del proyecto
results.dir <- here("resultados", exp.hoy) 
dir.create(results.dir, recursive = TRUE, showWarnings = FALSE)
runlog <- file.path(results.dir, paste0("runlog-", exp, ".txt")) 
file.create(runlog)

# LIBRERÍAS
#-------------------------------------------------------------------------------
library(here)
library(Seurat)
library(miloR)
library(BiocParallel)
library(scran)
library(scater)
library(tidyverse)
library(patchwork)
library(loomR)
library(SingleCellExperiment)
library(magrittr)


#-------------------------------------------------------------------------------
# 13) Estadísitca Milo
#-------------------------------------------------------------------------------
# transformación objeto seurat to objeto single cel expreriment
pbmc.sce <- as.SingleCellExperiment(pbmc.anotated, assay = "SCT")


# 13.1) Differential abundance with Milo 
#-------------------------------------------------------------------------------
table(pbmc.sce$celltype3, pbmc.sce$orig.ident)
table(pbmc.sce$celltype3, pbmc.sce$orig.ident, pbmc.sce$ORR_1)

# create the Milo object can be simply converted from a SCE
milo <- Milo(pbmc.sce)
milo

## Add metadata to colData slot (porque no se ha guardado al transformar el objeto)
milo@colData@metadata <- pbmc.anotated@meta.data

table(milo@colData@metadata$orig.ident, milo@colData@metadata$ORR_1, milo@colData@metadata$celltype3)

saveRDS(milo, file = "objeto_milo.rds")

# 13.2) Build KNN graph
#-------------------------------------------------------------------------------
# add KNN graph to Milo object

# Reductions(pbmc.anotated)
# [1] "pca"         "harmony"     "umapharmony"
# dim(Embeddings(pbmc.anotated, reduction = "harmony"))
# [1] 64965    50

# reducedDimNames(milo)
# [1] "PCA"         "HARMONY"     "UMAPHARMONY"

milo <- buildGraph(milo,     
                   k = 60, #number of nearest neighbours to build the graph
                   #author’s recommendation is to use a value of k as you did for clustering and UMAP visualisation - this is what we’ve done in this case.
                   d = 9, #number of dimensions from our dimensionality reduction matrix to use
                   reduced.dim = "HARMONY", 
                   BPPARAM = SnowParam(7)) #MulticoreParam() not supported on Windows, use SnowParam()

# the graph is stored as a standard igraph object
graph(milo)

# 13.3) Define neighbourhoods
#-------------------------------------------------------------------------------
# sample index cells to define neighbourhoods
milo <- makeNhoods(milo, 
                   prop = 0.1, #proportion of cells to sample (the authors advise 0.1 - 0.2).
                   k = 60, #should be set the same as the k value used to build the original KNN graph
                   d = 9, #should be set the same as the k value used to build the original KNN graph
                   reduced_dims = "HARMONY")

# check our object again
milo


#One good QC metric to check at this stage is to create a histogram of cell counts per neighbourhood.
# distribution of neighbourhood sizes

png(filename = file.path(results.dir, paste0("Hist-nCells-Neigbourhood-", exp, ".png")),
    width = 10, 
    height = 10, 
    units = "in", 
    res = 300,
    bg = "white")
plotNhoodSizeHist(milo) +
  geom_vline(xintercept = 100, col = "salmon")
dev.off()
# con k=20 y d=9 está detectando mirovencindades

# 13.4) Counting cels
#-------------------------------------------------------------------------------
# count cells in each neighbourhood
milo <- countCells(milo, 
                   meta.data = colData(milo),
                   samples = "orig.ident")

# Milo now has a counts matrix
head(nhoodCounts(milo))

# 13.5) Neighbourhood connectivity
#-------------------------------------------------------------------------------
# calculate distances between neighbourhoods - for p-value correction
milo <- calcNhoodDistance(milo, d = 9, reduced.dim = "HARMONY")
  #tarda un poco


saveRDS(milo, file = "objeto-milo-d9-k60.rds")
# milo <- readRDS(here("resultados", "2026-07-21-exp39-Abundancia-Celltype", "objeto-milo-d9-k60.rds"))

# 13.6) DA tests
#-------------------------------------------------------------------------------
# define a table for our model design
sample_info <- unique(colData(milo)[,c("orig.ident", "ORR_1", "Time")])
rownames(sample_info) <- sample_info$orig.ident 
sample_info <- unique(sample_info)

sample_info

sample_info.T1 <- sample_info[grep("001", rownames(sample_info)), ]
sample_info.T3 <- sample_info[grep("003", rownames(sample_info)), ]

sample_info.R <- sample_info[grep("Respondedor", sample_info$ORR_1), ]
sample_info.NR <- sample_info[grep("No-respondedor", sample_info$ORR_1), ]


#ordenar
#sample_info <- sample_info[colnames(nhoodCounts(milo)), , drop = FALSE]

# run DA test
# T1  (tarda)
da_results.T1 <- testNhoods(milo, 
                            design = ~ ORR_1, 
                            design.df = sample_info.T1, 
                            reduced.dim = "HARMONY")

# T3
da_results.T3 <- testNhoods(milo, 
                            design = ~ ORR_1, 
                            design.df = sample_info.T3, 
                            reduced.dim = "HARMONY")

# Respondedores
da_results.R <- testNhoods(milo, 
                           design = ~ Time, 
                           design.df = sample_info.R, 
                           reduced.dim = "HARMONY")


# No-respondedores
da_results.NR <- testNhoods(milo, 
                            design = ~ Time, 
                            design.df = sample_info.NR, 
                            reduced.dim = "HARMONY")

# results are returned as a data.frame
da_results.T1 %>%
  arrange(SpatialFDR) %>%
  head()
da_results.T3 %>%
  arrange(SpatialFDR) %>%
  head()

da_results.R %>%
  arrange(SpatialFDR) %>%
  head()
da_results.NR %>%
  arrange(SpatialFDR) %>%
  head()


write_xlsx(da_results.T1, path="df-DA-milo-T1.xlsx" )
write_xlsx(da_results.T3, path="df-DA-milo-T3.xlsx" )
write_xlsx(da_results.R, path="df-DA-milo-R.xlsx" )
write_xlsx(da_results.NR, path="df-DA-milo-NR.xlsx" )


# p-value histogram
png(filename = file.path(results.dir, paste0("T1-pvalue-Hist-", exp, ".png")),
    width = 10, 
    height = 10, 
    units = "in", 
    res = 300,
    bg = "white")
ggplot(da_results.T1, aes(PValue)) + 
  geom_histogram(bins = 50)
dev.off()

png(filename = file.path(results.dir, paste0("T3-pvalue-Hist-", exp, ".png")),
    width = 10, 
    height = 10, 
    units = "in", 
    res = 300,
    bg = "white")
ggplot(da_results.T3, aes(PValue)) + 
  geom_histogram(bins = 50)
dev.off()

ggplot(da_results.R, aes(PValue)) + 
  geom_histogram(bins = 50)
ggplot(da_results.NR, aes(PValue)) + # sale bonito
  geom_histogram(bins = 50)


# volcano plot  ###NO SALE NINGUNO TRUE
# each point in this plot corresponds to a neighbourhood (not a cell)
png(filename = file.path(results.dir, paste0("T1-Volcano-", exp, ".png")),
    width = 10, 
    height = 10, 
    units = "in", 
    res = 300,
    bg = "white")
ggplot(da_results.T1, aes(logFC, -log10(SpatialFDR))) + 
  geom_point(aes(colour = FDR < 0.1)) +
  geom_hline(yintercept = 1) 
dev.off()


png(filename = file.path(results.dir, paste0("T3-Volcano-", exp, ".png")),
    width = 10, 
    height = 10, 
    units = "in", 
    res = 300,
    bg = "white")
ggplot(da_results.T3, aes(logFC, -log10(SpatialFDR))) + 
  geom_point(aes(colour = FDR < 0.1)) +
  geom_hline(yintercept = 1) 
dev.off()

ggplot(da_results.R, aes(logFC, -log10(SpatialFDR))) + 
  geom_point(aes(colour = FDR < 0.1)) +
  geom_hline(yintercept = 1) 
ggplot(da_results.NR, aes(logFC, -log10(SpatialFDR))) + 
  geom_point(aes(colour = FDR < 0.1)) +
  geom_hline(yintercept = 1) 


# build neighbourhood graph embedding
milo <- buildNhoodGraph(milo)

# our original UMAP with our previously annotated cell labels
umap_plot <- plotReducedDim(milo, 
                            dimred = "UMAPHARMONY", 
                            colour_by = "celltype3", 
                            text_by = "celltype3")

# the neighbourhood map adjusted to match UMAP embedding
nh_graph_plot.T1 <- plotNhoodGraphDA(milo, 
                                  da_results.T1, 
                                  layout = "UMAPHARMONY",
                                  alpha = 0.05)
nh_graph_plot.T3 <- plotNhoodGraphDA(milo, 
                                  da_results.T3, 
                                  layout = "UMAPHARMONY",
                                  alpha = 0.05)
nh_graph_plot.R <- plotNhoodGraphDA(milo, 
                                     da_results.R, 
                                     layout = "UMAPHARMONY",
                                     alpha = 0.05)
nh_graph_plot.NR <- plotNhoodGraphDA(milo, 
                                     da_results.NR, 
                                     layout = "UMAPHARMONY",
                                     alpha = 0.05)

# the two plots together side-by-side
umap_plot + nh_graph_plot.NR +
  plot_layout(guides="collect")

head(da_results.T1)
head(da_results.T3)

head(da_results.R)
head(da_results.NR)

# annotate our neighbourhood DA results with our cell labels
da_results.T1 <- annotateNhoods(milo, da_results.T1, coldata_col = "celltype3")
head(da_results.T1)
da_results.T3 <- annotateNhoods(milo, da_results.T3, coldata_col = "celltype3")
head(da_results.T3)

da_results.R <- annotateNhoods(milo, da_results.R, coldata_col = "celltype3")
head(da_results.R)
da_results.NR <- annotateNhoods(milo, da_results.NR, coldata_col = "celltype3")
head(da_results.NR)

# histogram of fraction of cells in the neighbourhood with the same label
png(filename = file.path(results.dir, paste0("T1-celltye-fraction-", exp, ".png")),
    width = 10, 
    height = 10, 
    units = "in", 
    res = 300,
    bg = "white")
ggplot(da_results.T1, aes(celltype3_fraction)) + 
  geom_histogram(bins = 50)
dev.off()

png(filename = file.path(results.dir, paste0("T3-celltye-fraction-", exp, ".png")),
    width = 10, 
    height = 10, 
    units = "in", 
    res = 300,
    bg = "white")
ggplot(da_results.T3, aes(celltype3_fraction)) + 
  geom_histogram(bins = 50)
dev.off()

ggplot(da_results.R, aes(celltype3_fraction)) + #esto sí salen bien ambos
  geom_histogram(bins = 50)
ggplot(da_results.NR, aes(celltype3_fraction)) + 
  geom_histogram(bins = 50)


# add "mixed" label to neighbourhoods with less 70% consistency
da_results.T1$celltype3 <- ifelse(da_results.T1$celltype3_fraction < 0.7, 
                           "Mixed", 
                           da_results.T1$celltype3)
head(da_results.T1)

da_results.T3$celltype3 <- ifelse(da_results.T3$celltype3_fraction < 0.7, 
                                  "Mixed", 
                                  da_results.T3$celltype3)
head(da_results.T3)

da_results.R$celltype3 <- ifelse(da_results.R$celltype3_fraction < 0.7, 
                                  "Mixed", 
                                  da_results.R$celltype3)
head(da_results.R)

da_results.NR$celltype3 <- ifelse(da_results.NR$celltype3_fraction < 0.7, 
                                  "Mixed", 
                                  da_results.NR$celltype3)

head(da_results.NR)

# distribution of logFC across neighbourhood labels
plotDAbeeswarm(da_results.T1, group.by = "celltype3")
plotDAbeeswarm(da_results.T3, group.by = "celltype3")

plotDAbeeswarm(da_results.R, group.by = "celltype3")
plotDAbeeswarm(da_results.NR, group.by = "celltype3")


#-------------------------------------------------------------------------------
# 13) Wilcoxon test
#-------------------------------------------------------------------------------
library(Seurat)
library(tidyverse)
library(rstatix) # Útil para hacer los tests estadísticos de forma cómoda

# 1. Extraer el metadata y calcular el porcentaje de cada tipo celular por muestra
meta <- pbmc.anotated@meta.data

# Contar cuántas células hay por muestra y tipo celular, y calcular el porcentaje
df_cell_counts <- meta %>%
  group_by(orig.ident, Time, ORR_1, celltype3) %>%
  summarise(n = n(), .groups = "drop") %>% #se pone drops para volver a dejar el df sin grupos
  group_by(orig.ident) %>%
  mutate(percentage = (n / sum(n)) * 100) %>% #mutate crea una nueva columna
  ungroup()

# Si hay muestras donde un tipo celular es 0, es recomendable rellenarlas con 0, 
# pero para un análisis rápido de proporciones relativas, este data frame es funcional.

# 2. Definir las comparaciones para el test de Wilcoxon

# A. En Respondedores: T1 vs T3
wilcox_respondedores <- df_cell_counts %>%
  filter(ORR_1 == "Respondedor") %>% # Ajusta el valor según tus datos ("Responder", "R", etc.)
  group_by(celltype3) %>%
  wilcox_test(percentage ~ Time) %>%
  add_significance()

# B. En No-respondedores: T1 vs T3
wilcox_no_respondedores <- df_cell_counts %>%
  filter(ORR_1 == "No-respondedor") %>% # Ajusta el valor según tus datos
  group_by(celltype3) %>%
  wilcox_test(percentage ~ Time) %>%
  add_significance()

# C. En T1: Respondedores vs No-respondedores
wilcox_t1 <- df_cell_counts %>%
  filter(Time == "T1") %>%
  group_by(celltype3) %>%
  wilcox_test(percentage ~ ORR_1) %>%
  add_significance()

# D. En T3: Respondedores vs No-respondedores
wilcox_t3 <- df_cell_counts %>%
  filter(Time == "T3") %>%
  group_by(celltype3) %>%
  wilcox_test(percentage ~ ORR_1) %>%
  add_significance()

# 3. Ver los resultados (ejemplo para Respondedores T1 vs T3)
print(wilcox_respondedores)

write_xlsx(wilcox_respondedores, path="df-DA-wilcoxon-T1.xlsx" )
write_xlsx(wilcox_no_respondedores, path="df-DA-wilcoxon-T3.xlsx" )
write_xlsx(wilcox_t1, path="df-DA-wilcoxon-R.xlsx" )
write_xlsx(wilcox_t3, path="df-DA-wilcoxon-NR.xlsx" )
