#===============================================
# TFM
#===============================================
# BLOQUE 3 - EXPRESIÓN DIFERENCIAL
#===============================================
# CONTENIDO
# 10) Análisis DE célula a célula con FindMarkers()
# 11) Análisis DE por muestra con DESeq2() 
# 12) Análisis DE por tipo celular con FindMarkers()
# 13) clusterprofiler (GO y KEGG)
#===============================================
# objeto utilizado: pbmc.anotated - exp32

# pbmc.anotated <- readRDS(here("resultados", "2026-06-26exp32-Resolution", "objeto-seurat-Anotación-combinada-sinEritrocitos-exp32.rds"))
# pbmc.anotated.prepared <- readRDS(here("resultados", "2026-07-06-exp33-ExprDif-sctype", "objeto-seurat-annotated-prepared-exp33.rds"))

# LIBRERÍAS
#-------------------------------------------------------------------------------
library(here)
library(Seurat)
library(dplyr)
library(ggplot2)
library(pheatmap)
library(matrixStats)
library(ComplexHeatmap)
library(biomaRt)
library(DESeq2)
library(tidyverse)
library(circlize)
library(clusterProfiler)
library(writexl)


# CREACIÓN DE CARPETA RESULTADOS Y ARCHIVO LOG
#-------------------------------------------------------------------------------
#rm(list = ls())
#rm(list = setdiff(ls(), c("exp.hoy", "exp", "dir", "runlog", "results.dir", "pbmc.anotated")))

exp <- "exp43" 
fecha <- "2026-08-13"
exp.hoy <- paste0(fecha, "-",exp, "-ExprDif-sctype/") 

# here() para construir la ruta relativa desde la raíz del proyecto
results.dir <- here("resultados", exp.hoy) 
dir.create(results.dir, recursive = TRUE, showWarnings = FALSE)
runlog <- file.path(results.dir, paste0("runlog-", exp, ".txt")) 
file.create(runlog)

# here() para construir la ruta relativa desde la raíz del proyecto
results.dir <- here("resultados", exp.hoy) 
dir.create(results.dir, recursive = TRUE, showWarnings = FALSE)
runlog <- file.path(results.dir, paste0("runlog-", exp, ".txt")) 
file.create(runlog)

#trabajo con pbmc.anotated
#exp32

# > table(pbmc.anotated$ORR_1, pbmc.anotated$Time)
# 
#                   T1    T3
# No-respondedor 14873 18921
# Respondedor    23716  7455
#                   células?
              
#-------------------------------------------------------------------------------
# Determinación genes sexuales
#-------------------------------------------------------------------------------
# genes sex base datos
ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
atributos <- c("external_gene_name", "chromosome_name")
genes_sex <- getBM(attributes = atributos,
                   filters = "chromosome_name",
                   values = c("X", "Y"),
                   mart = ensembl)
head(genes_sex)
unique(genes_sex$chromosome_name)
nrow(genes_sex)
# [1] 2366

saveRDS(genes_sex,file = file.path(results.dir, paste0("Genes-sex-", exp,".rds")))


#-------------------------------------------------------------------------------
# 10) Análisis DE Célula a célula con FindMarkers()
#-------------------------------------------------------------------------------
unique(pbmc.anotated@meta.data[["Time"]] )

# Aplicación del PrepSCTFindMarkers para todo el objeto una sola vez
pbmc.anotated.prepared <- PrepSCTFindMarkers(pbmc.anotated, assay = "SCT", verbose = TRUE)

saveRDS(pbmc.anotated.prepared, file = file.path(results.dir, paste0("objeto-seurat-annotated-prepared-", exp,".rds")))
#exp33

# Guardamos la identidad actual para no perderla
identidad_original <- Idents(pbmc.anotated.prepared)
# La cambiamos temporalmente a "Time"
Idents(pbmc.anotated.prepared) <- "Time"

# Buscar marcadores
markers.T1 <- FindMarkers(object = pbmc.anotated.prepared, 
                          ident.1 = "Respondedor", 
                          ident.2 = "No-respondedor",
                          group.by = "ORR_1", 
                          subset.ident = "T1",
                          verbose = TRUE,
                          recorrect_umi=F) #importante este parámetro cuando se usa subset
markers.T3 <- FindMarkers(object = pbmc.anotated.prepared, assay = 'SCT', 
                          ident.1 = "Respondedor", 
                          ident.2 = "No-respondedor",
                          group.by = "ORR_1", 
                          subset.ident = "T3",
                          verbose = TRUE, 
                          recorrect_umi=F)
# Aplicar filtros
markers.T1.fil <- markers.T1[
  !(rownames(markers.T1) %in% genes_sex[ ,"external_gene_name"]) & 
    (
      (markers.T1$avg_log2FC > 1.5 & markers.T1$p_val_adj < 0.05 & markers.T1$pct.1 > 0.05) | 
        (markers.T1$avg_log2FC < -1.5 & markers.T1$p_val_adj < 0.05 & markers.T1$pct.2 > 0.05)
    ), 
]
# > rownames(markers.T1.fil)
# [1] "TXNIP"      "HSP90AA1"   "FCER1G"     "MNDA"       "PLCG2"      "DNAJB1"     "HSPA1A"     "HSPA1B"    
# [9] "AL627171.2" "FGL2"       "MTRNR2L8"   "AC007952.4" "CLEC12A"    "HSPA8"      "MT2A"       "GZMA"      
# [17] "PSME1"      "HSPH1"      "CEBPD"      "GPM6A"      "IL7R"       "ARHGAP24"   "IL32"       "HSPD1"     
# [25] "CXCL8"      "LINC02224"  "WDR74"      "HNRNPDL"    "HSPA6"      "CCDC200"    "IFITM1"     "CD109"     
# [33] "GPR132"     "FCGR3A"     "IFITM3"     "SAMD3"      "AC068282.1" "ELL"        "HSPE1"      "KDM6B"     
# [41] "C1orf162"   "SOCS3"      "CD2"        "LRRK2"      "EMP1"       "SPON2"      "KLRD1"      "CST7"      
# [49] "RNF144B"    "PRKCQ-AS1"  "CSRNP1"     "PRF1"       "TNFSF10"    "PSME2"      "TXK"        "CTSW"      
# [57] "AREG"       "GZMB"       "AMPD3"      "AC058791.1" "MS4A1"      "BANK1"      "PYHIN1"     "HIGD2A"    
# [65] "AL606489.1" "LINC00861"  "CD7"        "RALGPS2" 

markers.T3.fil <- markers.T3[
  !(rownames(markers.T3) %in% genes_sex[ ,"external_gene_name"]) & 
    (
      (markers.T3$avg_log2FC > 1.5 & markers.T3$p_val_adj < 0.05 & markers.T3$pct.1 > 0.05) | 
        (markers.T3$avg_log2FC < -1.5 & markers.T3$p_val_adj < 0.05 & markers.T3$pct.2 > 0.05)
    ), 
]
# > rownames(markers.T3.fil)
# [1] "GZMA"       "PPBP"       "FCGR3A"     "GP1BB"      "PRF1"       "NRGN"       "RPS27L"     "PF4"       
# [9] "BAX"        "CAVIN2"     "TUBB1"      "GNG11"      "CLU"        "KLRF1"      "PRKAR2B"    "HSPA1A"    
# [17] "HSPA1B"     "RGS18"      "MTRNR2L8"   "SPARC"      "GP9"        "DNAJB1"     "MYL9"       "CD109"     
# [25] "ACRBP"      "FCRL6"      "ITGA2B"     "TREML1"     "MPIG6B"     "TNFSF10"    "RUFY1"      "CTSA"      
# [33] "MARCH2"     "SNCA"       "C2orf88"    "ANXA6"      "CMTM5"      "CALM3"      "TRDC"       "MAP3K7CL"  
# [41] "TMEM40"     "MMD"        "PF4V1"      "PTCRA"      "MTURN"      "NORAD"      "LINGO2"     "CARD19"    
# [49] "HIST1H3H"   "TLN1"       "YWHAH"      "NRG1"       "PARVB"      "AC127502.2" "EIF2AK1"    "ILK"       
# [57] "EPHA4"      "IFIT2"

saveRDS(markers.T1.fil, file = file.path(results.dir, paste0("objeto-seurat-markers-T1-CelltoCell-", exp,".rds")))
saveRDS(markers.T3.fil, file = file.path(results.dir, paste0("objeto-seurat-markers-T3-CelltoCell-", exp,".rds")))


# Restauramos la identidad original al terminar
Idents(pbmc.anotated.prepared) <- identidad_original

# Guardo en tablas
#añado columna con los nombres de los genes
markers.T1.fil$gene <- rownames(markers.T1.fil)
markers.T3.fil$gene <- rownames(markers.T3.fil)
write.xlsx(markers.T1.fil, file="markers-T1-CelltoCell.xlsx", asTable = FALSE )
write.xlsx(markers.T3.fil, file="markers-T3-CelltoCell.xlsx" , asTable = FALSE )

gene.markers.T1.fil <- list(rownames(markers.T1.fil))
gene.markers.T3.fil <- list(rownames(markers.T3.10))

write.table(gene.markers.T1.fil, file = "genes-DE-T1-10-CelltoCell.txt", 
            row.names = FALSE, col.names = FALSE, quote = FALSE)
write.table(gene.markers.T3.10, file = "genes-DE-T3-10-CelltoCell.txt", 
            row.names = FALSE, col.names = FALSE, quote = FALSE)
# para volver a él: gene.markers.T1.fil <- readLines("genes_para_clusterprofiler.txt")

##

# logNormalized para el RNA assay
pbmc.anotated <- NormalizeData(pbmc.anotated, normalization.method = "LogNormalize", scale.factor = 10000, assay = "RNA")

# agregamos por muestras para visualizar
pseudobulk <- AggregateExpression(
  object = pbmc.anotated, 
  group.by = "orig.ident",
  assays = "RNA",
  return.seurat = FALSE
)
matriz.pseudo <- pseudobulk$RNA


# Creación matriz T1
genes.T1 <- rownames(markers.T1.fil) 
muestras.T1 <- grep("001", colnames(matriz.pseudo), value = TRUE) 
matriz.T1 <- matriz.pseudo[genes.T1, muestras.T1]

#normalización matriz T1
matriz.log.T1 <- log2(matriz.T1 + 1)
matriz.escalada.T1 <- t(scale(t(matriz.log.T1)))

#preparación colores
colores <- circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
colores.anot.sup <- list(
  ORR_1 = c("Respondedor" = "goldenrod1", "No-respondedor" = "lightskyblue4")
)
colores.anot.lat <- list(
  foldFC = c("UP" = "#76EE00", "DOWN" = "#A3123A")
)

# preparación anotaciones en gráfico
anotacion_superior <- ComplexHeatmap::HeatmapAnnotation(
  ORR_1 = unique(pbmc.anotated@meta.data[pbmc.anotated$Time%in%"T1", c("orig.ident", "ORR_1")])[, 2],
  col = colores.anot.sup
)
anotacion_lateral <- ComplexHeatmap::rowAnnotation(
  foldFC = ifelse(markers.T1.fil$avg_log2FC>1.5, "UP", "DOWN"),
  col = colores.anot.lat
)

# gráfico HeatMap T1
Heatmap.T1 <- ComplexHeatmap::Heatmap(
  matriz.escalada.T1, 
  name = "Z-score", 
  col = colores,
  cluster_rows = TRUE,
  cluster_columns = T,
  show_row_names = TRUE,
  top_annotation = anotacion_superior,
  left_annotation = anotacion_lateral,
  show_column_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 8),
  column_names_gp = grid::gpar(fontsize = 10)
)
ggsave(filename = paste0("Heatmap-T1-10-CelltoCell-", exp, ".png"),
       plot = Heatmap.T1, 
       width = 10, 
       height = 13, 
       dpi = 800, 
       units = "in") 

# Creación matriz T3
genes.T3 <- rownames(markers.T3.10) 
muestras.T3 <- grep("003", colnames(matriz.pseudo), value = TRUE) 
matriz.T3 <- matriz.pseudo[genes.T3, muestras.T3]

# Normalización matriz T3
matriz.log.T3 <- log2(matriz.T3 + 1)
matriz.escalada.T3 <- t(scale(t(matriz.log.T3)))

#preparación colores
colores <- circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
colores.anot.sup <- list(
  ORR_1 = c("Respondedor" = "goldenrod1", "No-respondedor" = "lightskyblue4")
)
colores.anot.lat <- list(
  foldFC = c("UP" = "#76EE00", "DOWN" = "#A3123A")
)

# preparación anotaciones en gráfico
anotacion_superior <- ComplexHeatmap::HeatmapAnnotation(
  ORR_1 = unique(pbmc.anotated@meta.data[pbmc.anotated$Time%in%"T3", c("orig.ident", "ORR_1")])[, 2],
  col = colores.anot.sup
)
anotacion_lateral <- ComplexHeatmap::rowAnnotation(
  foldFC = ifelse(markers.T3.10$avg_log2FC>1.5, "UP", "DOWN"),
  col = colores.anot.lat
)

# gráfico HeatMap
Heatmap.T3 <- ComplexHeatmap::Heatmap(
  matriz.escalada.T3, 
  name = "Z-score", 
  col = colores,
  cluster_rows = TRUE,
  cluster_columns = T,
  show_row_names = TRUE,
  top_annotation = anotacion_superior,
  left_annotation = anotacion_lateral,
  show_column_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 8),
  column_names_gp = grid::gpar(fontsize = 10)
)
ggsave(filename = paste0("Heatmap-T3-10-CelltoCell-", exp, ".png"),
       plot = Heatmap.T3, 
       width = 10, 
       height = 13, 
       dpi = 800, 
       units = "in") 



#-------------------------------------------------------------------------------
# 11) Anális DE por muestra (Pseudobulk) con DESeq2()
#-------------------------------------------------------------------------------
# # logNormalized para el RNA assay
# pbmc.anotated <- NormalizeData(pbmc.anotated, normalization.method = "LogNormalize", scale.factor = 10000, assay = "RNA")
# 
#  #  Promedio por muestra
# pseudobulk <- AggregateExpression( ## As of Seurat v5, we recommend using AggregateExpression to perform pseudo-bulk analysis.
#    object = pbmc.anotated,
#    group.by = "orig.ident", #por muestra (que abarca tiempo y paciente)
#    assays = "RNA", #esta función usa el assay RNA y no el SCT
#    return.seurat = FALSE)
# 
# # Extraer la matriz de expresión del objeto resultante (devuelve una lista)
# matriz.pseudo <- pseudobulk$RNA

# para T1 -----------
# Preparativos para DESeq
  # countData
muestras.T1 <- grep("001", colnames(matriz.pseudo), value = TRUE)
countData.T1 <- matriz.pseudo[, muestras.T1]
colnames(countData.T1) <- gsub("-", "_", colnames(countData.T1))

  #colData
col.data.T1 <- unique(pbmc.anotated@meta.data[pbmc.anotated$Time%in%"T1", c("orig.ident", "ORR_1")])
rownames(col.data.T1) <- col.data.T1$orig.ident

  # preparación matriz 
dds.T1 <- DESeqDataSetFromMatrix(
  countData = countData.T1, #matriz de conteo RNA sin genes sex
  colData = col.data.T1[colnames(countData.T1), ], #se indica aquí para que estén en el mismo orden
  design = ~ ORR_1
)

  # Filtro calidad (más de 10 conteos)
genes.interes <- rowSums(counts(dds.T1)) >= 10   #(todos tienen ya más de 10 conteos, supongo que es por los filtros del preprocesamiento no?)
dds.T1 <- dds.T1[genes.interes,]

# Análisis de expresion diferencial
dds.T1 <- DESeq(dds.T1)
# normaliza
# estima dispersión
# aplica modelo GLM para cada gen

# Filtro de los Resultados
genes.totales <- rownames(matriz.pseudo) # 36601 genes
genes.XY <- intersect(genes_sex$external_gene_name, genes.totales) # 1005 genes sex
genes.totales.sinXY <- genes.totales[!(genes.totales%in%genes.XY)]  #35596 genes

result.T1 <- as.data.frame(results(dds.T1)) 
result.T1.fil.sinXY <- result.T1[which(
  result.T1$padj<0.05 & abs(result.T1$log2FoldChange)>1.5 & rownames(result.T1)%in%genes.totales.sinXY
), ]

# normalización matriz
matriz.vst.T1.sinXY <- assay(vst(dds.T1))[rownames(result.T1.fil.sinXY), ] 
matriz.vst.escalada.T1.sinXY <- t(scale(t(matriz.vst.T1.sinXY))) 

#preparación colores
colores <- circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
colores.anot.sup <- list(
  ORR_1 = c("Respondedor" = "goldenrod1", "No-respondedor" = "lightskyblue4")
)
colores.anot.lat <- list(
  foldFC = c("UP" = "#76EE00", "DOWN" = "#A3123A")
)

# preparación anotación
anotacion_superior <- ComplexHeatmap::HeatmapAnnotation(
  ORR_1 = dds.T1$ORR_1,
  col = colores.anot.sup
)
anotacion_lateral <- ComplexHeatmap::rowAnnotation(
  foldFC = ifelse(result.T1.fil.sinXY$log2FoldChange>1.5, "UP", "DOWN"),
  col = colores.anot.lat
)

# gráfico HeatMap
png(filename = file.path(results.dir, paste0("Heatmap-T1-11-Pseudobulk-", exp, ".png")),
    width = 8, 
    height = 7, 
    units = "in", 
    res = 800,
    bg = "white")
ComplexHeatmap::Heatmap(
  matriz.vst.escalada.T1.sinXY, 
  name = "Z-score", 
  col = colores,
  cluster_rows = TRUE,
  cluster_columns = T,
  show_row_names = TRUE,
  top_annotation = anotacion_superior,
  left_annotation = anotacion_lateral,
  show_column_names = TRUE,
  
  #Tamaño para letra filas/columnas
  row_names_gp = grid::gpar(fontsize = 14),
  column_names_gp = grid::gpar(fontsize = 14),
  
  column_title = "Pseudobulk T1",
  column_title_gp = grid::gpar(fontsize = 16, fontface = "bold") , 
  
  # Tamaño letra leyenda
  heatmap_legend_param = list(
    title_gp = grid::gpar(fontsize = 16, fontface = "bold"),
    labels_gp = grid::gpar(fontsize = 16)
  )
)
  
dev.off()

# para T3 -----------
#countData
muestras.T3 <- grep("003", colnames(matriz.pseudo), value = TRUE) 
countData.T3 <- matriz.pseudo[, muestras.T3]
colnames(countData.T3) <- gsub("-", "_", colnames(countData.T3))


#colData
col.data.T3 <- unique(pbmc.anotated@meta.data[pbmc.anotated$Time%in%"T3", c("orig.ident", "ORR_1")])
rownames(col.data.T3) <- col.data.T3$orig.ident

#preparación 
dds.T3 <- DESeqDataSetFromMatrix(
  countData = countData.T3, #matriz de conteo RNA sin genes sex
  colData = col.data.T3[colnames(countData.T3), ], #se indica aquí para que estén en el mismo orden
  design = ~ ORR_1
)

# filtros
genes.interes <- rowSums(counts(dds.T3)) >= 10   #(todos tienen ya más de 10 conteos, supongo que es por los filtros del preprocesamiento no?)
dds.T3 <- dds.T3[genes.interes,]

# Análisis de expresion diferencial
dds.T3 <- DESeq(dds.T3)
# normaliza
# estima dispersión
# aplica modelo GLM para cada gen

# Filtro de resultados
result.T3 <- as.data.frame(results(dds.T3)) #tengo p-values con valores NA ¿qué ocurre?
# colSums(is.na(result.T3)) # Hay muchos muchos p-value y p-value-adj que son NA
result.T3.fil.sinXY <- result.T3[which(
  result.T3$padj<0.05 & abs(result.T3$log2FoldChange)>1.5 & rownames(result.T3)%in%genes.totales.sinXY
), ]

# normalización matriz
matriz.vst.T3.sinXY <- assay(vst(dds.T3))[rownames(result.T3.fil.sinXY), ] 
matriz.vst.escalada.T3.sinXY <- t(scale(t(matriz.vst.T3.sinXY))) #para no repetir normbre cn análisis DE anterior

# #preparación colores
# colores <- circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
# colores.anot.sup <- list(
#   ORR_1 = c("Respondedor" = "goldenrod1", "No-respondedor" = "lightskyblue4")
# )
# colores.anot.lat <- list(
#   foldFC = c("UP" = "#76EE00", "DOWN" = "#A3123A")
# )

# preparación anotación
anotacion_superior <- ComplexHeatmap::HeatmapAnnotation(
  ORR_1 = dds.T3$ORR_1,
  col = colores.anot.sup
)
anotacion_lateral <- ComplexHeatmap::rowAnnotation(
  foldFC = ifelse(result.T3.fil.sinXY$log2FoldChange>1.5, "UP", "DOWN"),
  col = colores.anot.lat
)

# gráfico HeatMap
png(filename = file.path(results.dir, paste0("Heatmap-T3-11-Pseudobulk-", exp, ".png")),
    width = 8, 
    height = 6, 
    units = "in", 
    res = 800,
    bg = "white")
ComplexHeatmap::Heatmap(
  matriz.vst.escalada.T3.sinXY, 
  name = "Z-score", 
  col = colores,
  cluster_rows = TRUE,
  cluster_columns = T,
  show_row_names = TRUE,
  top_annotation = anotacion_superior,
  left_annotation = anotacion_lateral,
  show_column_names = TRUE,
  
  #Tamaño para letra filas/columnas
  row_names_gp = grid::gpar(fontsize = 14),
  column_names_gp = grid::gpar(fontsize = 14),
  
  column_title = "Pseudobulk T3",
  column_title_gp = grid::gpar(fontsize = 16, fontface = "bold") , 
  
  # Tamaño letra leyenda
  heatmap_legend_param = list(
    title_gp = grid::gpar(fontsize = 16, fontface = "bold"),
    labels_gp = grid::gpar(fontsize = 16)
  )
)

dev.off()

#Guardado resultados
saveRDS(result.T1.fil.sinXY, file = file.path(results.dir, paste0("markers-T1-11-Pseudobulk.rds")))
saveRDS(result.T3.fil.sinXY, file = file.path(results.dir, paste0("markers-T3-11-Pseudobulk.rds")))

#añado columna con los nombres de los genes
result.T1.fil.sinXY$gene <- rownames(result.T1.fil.sinXY)
result.T3.fil.sinXY$gene <- rownames(result.T3.fil.sinXY)
write.xlsx(result.T1.fil.sinXY, file="markers-T1-11-Pseudobulk.xlsx", asTable = FALSE )
write.xlsx(result.T3.fil.sinXY, file="markers-T3-11-Pseudobulk.xlsx" , asTable = FALSE )

# write.csv(result.T1.fil.sinXY, file = "markers-T1-11-Pseudobulk.csv", row.names = TRUE)
# write.csv(result.T3.fil.sinXY, file = "markers-T3-11-Pseudobulk.csv", row.names = TRUE)

gene.markers.T1.11 <- list(rownames(result.T1.fil.sinXY))
write.table(gene.markers.T1.11, file = "genes-DE-T1-11-Pseudobulk.txt", 
            row.names = FALSE, col.names = FALSE, quote = FALSE)
gene.markers.T3.11 <- list(rownames(result.T3.fil.sinXY))
write.table(gene.markers.T3.11, file = "genes-DE-T3-11-Pseudobulk.txt", 
            row.names = FALSE, col.names = FALSE, quote = FALSE)




#-------------------------------------------------------------------------------
# 12) Análisis DE por tipo celular con FindMarkers()
#-------------------------------------------------------------------------------
#listas para guardar los DataFrames de marcadores
mk.T1.celltype <- list() 
mk.T3.celltype <- list()

for(i in unique(pbmc.anotated$celltype3)){ # cada tipo celular
  message(i)
  mk.T1.celltype[[i]] <- FindMarkers(pbmc.anotated.prepared[, pbmc.anotated.prepared$celltype3%in%i
                                                            & pbmc.anotated.prepared$Time == "T1"], 
                                     ident.1 = "Respondedor", 
                                     ident.2 = "No-respondedor", 
                                     group.by = "ORR_1", 
                                     recorrect_umi=F,
                                     verbose = TRUE,
                                     )
  # añado columna con el nombre del gen
  mk.T1.celltype[[i]]$gene <- rownames( mk.T1.celltype[[i]])
  mk.T3.celltype[[i]] <- FindMarkers(pbmc.anotated.prepared[, pbmc.anotated.prepared$celltype3%in%i
                                                            & pbmc.anotated.prepared$Time == "T3"], 
                                     ident.1 = "Respondedor", 
                                     ident.2 = "No-respondedor", 
                                     group.by = "ORR_1", 
                                     recorrect_umi=F,
                                     verbose = TRUE,
  )
  mk.T3.celltype[[i]]$gene <- rownames( mk.T3.celltype[[i]])
  
}
# devuelve un objeto con capas y cada capa tiene la tabla (lista de tablas)


# listas para guardar los DataFrames filtrados
mk.T1.celltype.sig <- list() # sig = significativo
mk.T3.celltype.sig <- list()

for(i in unique(pbmc.anotated$celltype3)){
  message(i)
  # para T1
  bla <- mk.T1.celltype[[i]]
  bla$celltype <- i  #añade columna celtype al DataFrame
  bla$gene <- rownames(bla) # añade los genes como columna dentro del DataFrame (hasta ahora eran los nombres de las filas)
  bla <- bla[which(
    bla$p_val_adj<0.05 &
      (
        (bla$avg_log2FC>1.5 & (bla$pct.1-bla$pct.2)>0.2) | 
          (bla$avg_log2FC< -1.5 & (bla$pct.2-bla$pct.1)>0.2)
      ) &
      (!bla$gene%in%genes_sex[["external_gene_name"]])
  ), ]
  mk.T1.celltype.sig[[i]] <- bla  #guardado del DataFrame filtrado en la lista creada antes
  
  # para T3
  bla <- mk.T3.celltype[[i]]
  bla$celltype <- i
  bla$gene <- rownames(bla)
  bla <- bla[which(
    bla$p_val_adj<0.05 &
      (
        (bla$avg_log2FC>1.5 & (bla$pct.1-bla$pct.2)>0.2) |
          (bla$avg_log2FC< -1.5 & (bla$pct.2-bla$pct.1)>0.2)
      ) &
      (!bla$gene%in%genes_sex[["external_gene_name"]])
  ), ]
  mk.T3.celltype.sig[[i]] <- bla
}

mk.T1.celltype.sig 
mk.T3.celltype.sig 

#library(writexl)
# Guardar excels con cada una de las tablas
lapply(names(mk.T1.celltype.sig), function(i) {
  tabla_actual <- mk.T1.celltype.sig[[i]]
  nombre_archivo <- paste0("markers-T1-", i, "-",exp,".xlsx")
  write_xlsx(tabla_actual, path = nombre_archivo)
})

lapply(names(mk.T3.celltype.sig), function(i) {
  tabla_actual <- mk.T3.celltype.sig[[i]]
  nombre_archivo <- paste0("markers-T3-", i, "-",exp,".xlsx")
  write_xlsx(tabla_actual, path = nombre_archivo)
})

##
# RIDGE PLOT y FEATURE PLOT
##
df_total_T1 <- bind_rows(mk.T1.celltype.sig, .id = "celltype")
df_total_T3 <- bind_rows(mk.T3.celltype.sig, .id = "celltype")

# df_total_T1 <- df_total_T1 %>% filter(
#   p_val_adj < 0.05,
#   !gene %in% genes_sex[["external_gene_name"]],
#   (avg_log2FC > 1.5 & (pct.1 - pct.2) > 0.2) |
#     (avg_log2FC < -1.5 & (pct.2 - pct.1) > 0.2)
#   )
# df_total_T3 <- df_total_T3 %>% filter(
#   p_val_adj < 0.05,
#   !gene %in% genes_sex[["external_gene_name"]],
#   (avg_log2FC > 1.5 & (pct.1 - pct.2) > 0.2) |
#     (avg_log2FC < -1.5 & (pct.2 - pct.1) > 0.2)
# )

##
n.genes.T1 <- as.data.frame(table(df_total_T1$celltype))
n.genes.T3 <- as.data.frame(table(df_total_T3$celltype))

colnames(n.genes.T1)[1] <- "Celltype"
colnames(n.genes.T3)[1] <- "Celltype"

colnames(n.genes.T1)[2] <- "genes-DE-T1"
colnames(n.genes.T3)[2] <- "genes-DE-T3"

#write.csv(n.genes, "genes-DE-celtype-02.csv", row.names = TRUE)
write.table(n.genes.T1, "genes-DE-T1-12-celltype.tsv", sep = "\t", row.names = TRUE, quote = FALSE)
write.table(n.genes.T3, "genes-DE-T3-12-celltype.tsv", sep = "\t", row.names = TRUE, quote = FALSE)

##

# Busqueda genes 
head(sort(table(df_total_T1$gene), decreasing = T), 10)
# PPBP    TXNIP HSP90AA1     MNDA    PLCG2  CLEC12A 
# 6        6        5        5        5        4 
genes_top.T1 <- c("PPBP", "TXNIP", "HSP90AA1", "MNDA", "PLCG2")

head(sort(table(df_total_T3$gene), decreasing = T), 10)
# MTRNR2L12   CLEC12A   MT-ATP8     RPS19      AIF1    CALHM6    CDKN1C    CPPED1    FCER1G    FCGR3A 
# 4         3         3         3         2         2         2         2         2         2 
genes_top.T3 <- c("MTRNR2L12", "CLEC12A", "MT-ATP8", "RPS19")

# en T1, los genes que más aparecen son PPBP y TXNIP, estando en 6 tipos celulares diferentes.
# Es decir, que son dos genes diferencialmente expresados en 6 tipos celulares en T1
# Me quedo solo con los que aparecen en 5 y 6 tipos celulares en T1
# y en T3 con los que aparecen 3 y 4 veces

##

#FeaturePlot 
png(filename = file.path(results.dir, paste0("FeaturePlot-T1-PPBP", exp, ".png")),
    width = 12, 
    height = 8, 
    units = "in", 
    res = 800,
    bg = "white")
FeaturePlot(pbmc.anotated, features = genes_top.T1, pt.size = 0.2,
            ncol = 3) + 
  theme(
  axis.title = element_text(size = 16, face = "bold"), #nombre ejes
  axis.text = element_text(size = 14),                 # numeros ejes
  plot.title = element_text(size = 16, face = "bold", hjust = 0.5) # Titulo
  ) +
    guides( #leyenda
    color = guide_colorbar(
      title.theme = element_text(size = 16, face = "bold"), # Titulo leyenda
      label.theme = element_text(size = 14)                 # numeros leyenda
    )
  )
dev.off()

png(filename = file.path(results.dir, paste0("FeaturePlot-T3-", exp, ".png")),
    width = 16, 
    height = 11, 
    units = "in", 
    res = 300,
    bg = "white")
FeaturePlot(pbmc.anotated.prepared, features = genes_top.T3, pt.size = 0.2,
            ncol = 3)
dev.off()

##  para T1

# Filtrar el dataframe total para ver las filas donde el gen es PPBP
# y mostrar las columnas relevantes (por ejemplo, el tipo celular y el gen)
celltype.PPBP <- df_total_T1[df_total_T1$gene == "PPBP", ]
celltype.PPBP$celltype
celltype.TXNIP <- df_total_T1[df_total_T1$gene == "TXNIP", ]
celltype.TXNIP$celltype
celltype.HSP90AA1 <- df_total_T1[df_total_T1$gene == "HSP90AA1", ]
celltype.HSP90AA1$celltype
celltype.MNDA <- df_total_T1[df_total_T1$gene == "MNDA", ]
celltype.MNDA$celltype
celltype.PLCG2 <- df_total_T1[df_total_T1$gene == "PLCG2", ]
celltype.PLCG2$celltype



# creamos la categoría conjunta porque solo  coje una
pbmc.anotated$celltype3_response <- paste0(pbmc.anotated$celltype3, "_", pbmc.anotated$ORR_1)
paleta.cells <- c(
  "Neutrophils_Respondedor" = "#E7B5F5",
  "Neutrophils_No-respondedor" = "#E7B5F5",
  "CD8+ NKT-like cells_Respondedor"  = "#F09574",
  "CD8+ NKT-like cells_No-respondedor"  = "#F09574",
  "Naive CD4+ T cells_Respondedor"   = "#008698",
  "Naive CD4+ T cells_No-respondedor"   = "#008698",
  "Memory CD4+ T cells_Respondedor"  = "#5CDCAE",
  "Memory CD4+ T cells_No-respondedor"  = "#5CDCAE",
  "Memory B cells_Respondedor"  = "#BB253E",
  "Memory B cells_No-respondedor"  = "#BB253E",
  "Naive B cells_Respondedor" = "#26B300",
  "Naive B cells_No-respondedor" = "#26B300",
  "Myeloid Dendritic cells_Respondedor"= "#ED567D",
  "Myeloid Dendritic cells_No-respondedor"= "#ED567D",
  "Classical Monocytes_Respondedor"  = "#00ACAC", 
  "Classical Monocytes_No-respondedor"  = "#00ACAC",
  "Non-classical monocytes_Respondedor"  = "#F7A72B",
  "Non-classical monocytes_No-respondedor"  = "#F7A72B",
  "Platelets_Respondedor"   = "#AADB41",
  "Platelets_No-respondedor"   = "#AADB41"
)

png(filename = file.path(results.dir, paste0("RidgePlot-T1-PPBP-", exp, ".png")),
    width = 16, 
    height = 11, 
    units = "in", 
    res = 800,
    bg = "white")
Seurat::RidgePlot(pbmc.anotated[, pbmc.anotated$celltype3%in%c("Neutrophils","Myeloid Dendritic cells","Classical Monocytes","Memory CD4+ T cells","Non-classical monocytes","Memory B cells")], 
                  features = c('PPBP'),
                  group.by = c('celltype3_response'), 
                  assay = "RNA")  + 
  ggplot2::scale_fill_manual(values = paleta.cells) +
  theme(
    axis.title = element_text(size = 18, face = "bold"), #nombre ejes
    axis.text = element_text(size = 18),                 # numeros ejes
    plot.title = element_text(size = 20, face = "bold", hjust = 0.5) # Titulo
  ) +
  guides( #leyenda
    color = guide_colorbar(
      title.theme = element_text(size = 18, face = "bold"), # Titulo leyenda
      label.theme = element_text(size = 18)                 # numeros leyenda
    )
  )
dev.off()



png(filename = file.path(results.dir, paste0("RidgePlot-T1-TXNIP-", exp, ".png")),
    width = 16, 
    height = 11, 
    units = "in", 
    res = 800,
    bg = "white")
Seurat::RidgePlot(pbmc.anotated[, pbmc.anotated$celltype3%in%c("Neutrophils","Myeloid Dendritic cells","Classical Monocytes","Platelets","Memory CD4+ T cells","Memory B cells")], 
                  features = c('TXNIP'), 
                  group.by = c('celltype3_response'), 
                  assay = "RNA")  + 
  ggplot2::scale_fill_manual(values = paleta.cells) +
  theme(
    axis.title = element_text(size = 18, face = "bold"), #nombre ejes
    axis.text = element_text(size = 18),                 # numeros ejes
    plot.title = element_text(size = 20, face = "bold", hjust = 0.5) # Titulo
  ) +
  guides( #leyenda
    color = guide_colorbar(
      title.theme = element_text(size = 18, face = "bold"), # Titulo leyenda
      label.theme = element_text(size = 18)                 # numeros leyenda
    )
  )
dev.off()



png(filename = file.path(results.dir, paste0("RidgePlot-T1-HSP90AA1-", exp, ".png")),
    width = 16, 
    height = 11, 
    units = "in", 
    res = 800,
    bg = "white")
Seurat::RidgePlot(pbmc.anotated[, pbmc.anotated$celltype3%in%c("Neutrophils","Myeloid Dendritic cells","Classical Monocytes","Non-classical monocytes","Memory B cells")], 
                  features = c('HSP90AA1'), 
                  group.by = c('celltype3_response'), 
                  assay = "RNA")  + 
  ggplot2::scale_fill_manual(values = paleta.cells) +
  theme(
    axis.title = element_text(size = 18, face = "bold"), #nombre ejes
    axis.text = element_text(size = 18),                 # numeros ejes
    plot.title = element_text(size = 20, face = "bold", hjust = 0.5) # Titulo
  ) +
  guides( #leyenda
    color = guide_colorbar(
      title.theme = element_text(size = 18, face = "bold"), # Titulo leyenda
      label.theme = element_text(size = 18)                 # numeros leyenda
    )
  )
dev.off()



png(filename = file.path(results.dir, paste0("RidgePlot-T1-MNDA-", exp, ".png")),
    width = 16, 
    height = 11, 
    units = "in", 
    res = 800,
    bg = "white")
Seurat::RidgePlot(pbmc.anotated[, pbmc.anotated$celltype3%in%c("Neutrophils","Myeloid Dendritic cells","Classical Monocytes","Platelets","Non-classical monocytes")], 
                  features = c('MNDA'), 
                  group.by = c('celltype3_response'), 
                  assay = "RNA")  + 
  ggplot2::scale_fill_manual(values = paleta.cells) +
  theme(
    axis.title = element_text(size = 18, face = "bold"), #nombre ejes
    axis.text = element_text(size = 18),                 # numeros ejes
    plot.title = element_text(size = 20, face = "bold", hjust = 0.5) # Titulo
  ) +
  guides( #leyenda
    color = guide_colorbar(
      title.theme = element_text(size = 18, face = "bold"), # Titulo leyenda
      label.theme = element_text(size = 18)                 # numeros leyenda
    )
  )
dev.off()



png(filename = file.path(results.dir, paste0("RidgePlot-T1-PLCG2-", exp, ".png")),
    width = 16, 
    height = 11, 
    units = "in", 
    res = 800,
    bg = "white")
Seurat::RidgePlot(pbmc.anotated[, pbmc.anotated$celltype3%in%c("CD8+ NKT-like cells","Naive B cells","Naive CD4+ T cells","Classical Monocytes","Non-classical monocytes")], 
                  features = c('PLCG2'), 
                  group.by = c('celltype3_response'), 
                  assay = "RNA")  + 
  ggplot2::scale_fill_manual(values = paleta.cells) +
  theme(
    axis.title = element_text(size = 18, face = "bold"), #nombre ejes
    axis.text = element_text(size = 18),                 # numeros ejes
    plot.title = element_text(size = 20, face = "bold", hjust = 0.5) # Titulo
  ) +
  guides( #leyenda
    color = guide_colorbar(
      title.theme = element_text(size = 18, face = "bold"), # Titulo leyenda
      label.theme = element_text(size = 18)                 # numeros leyenda
    )
  )
dev.off()


## PAra T3


# Filtrar el dataframe total para ver las filas donde el gen es PPBP
# y mostrar las columnas relevantes (por ejemplo, el tipo celular y el gen)
genes_top.T3 <- c("MTRNR2L12", "CLEC12A", "MT-ATP8", "RPS19")

celltype.MTRNR2L12 <- df_total_T3[df_total_T3$gene == "MTRNR2L12", ]
celltype.MTRNR2L12$celltype
celltype.CLEC12A <- df_total_T3[df_total_T3$gene == "CLEC12A", ]
celltype.CLEC12A$celltype
celltype.MTATP8 <- df_total_T3[df_total_T3$gene == "MT-ATP8", ]
celltype.MTATP8$celltype
celltype.RPS19 <- df_total_T3[df_total_T3$gene == "RPS19", ]
celltype.RPS19$celltype



# creamos la categoría conjunta porque solo  coje una
#pbmc.anotated$celltype3_response <- paste0(pbmc.anotated$celltype3, "_", pbmc.anotated$ORR_1)

png(filename = file.path(results.dir, paste0("RidgePlot-T3-MTRNR2L12-", exp, ".png")),
    width = 16, 
    height = 11, 
    units = "in", 
    res = 300,
    bg = "white")
Seurat::RidgePlot(pbmc.anotated[, pbmc.anotated$celltype3%in%c("CD8+ NKT-like cells","Classical Monocytes","Non-classical monocytes","Memory B cells")], 
                  features = c('MTRNR2L12'),
                  group.by = c('celltype3_response'), 
                  assay = "RNA")
dev.off()


png(filename = file.path(results.dir, paste0("RidgePlot-T3-CLEC12A-", exp, ".png")),
    width = 16, 
    height = 11, 
    units = "in", 
    res = 300,
    bg = "white")
Seurat::RidgePlot(pbmc.anotated[, pbmc.anotated$celltype3%in%c("Neutrophils","Myeloid Dendritic cells","Classical Monocytes")], 
                  features = c('CLEC12A'), 
                  group.by = c('celltype3_response'), 
                  assay = "RNA")
dev.off()


png(filename = file.path(results.dir, paste0("RidgePlot-T3-MT-ATP8-", exp, ".png")),
    width = 16, 
    height = 11, 
    units = "in", 
    res = 300,
    bg = "white")
Seurat::RidgePlot(pbmc.anotated[, pbmc.anotated$celltype3%in%c("Myeloid Dendritic cells","Memory CD4+ T cells","Non-classical monocytes")], 
                  features = c('MT-ATP8'), 
                  group.by = c('celltype3_response'), 
                  assay = "RNA")
dev.off()

png(filename = file.path(results.dir, paste0("RidgePlot-T3-RPS19-", exp, ".png")),
    width = 16, 
    height = 11, 
    units = "in", 
    res = 300,
    bg = "white")
Seurat::RidgePlot(pbmc.anotated[, pbmc.anotated$celltype3%in%c("Myeloid Dendritic cells","Memory CD4+ T cells","Non-classical monocytes")], 
                  features = c('RPS19'), 
                  group.by = c('celltype3_response'), 
                  assay = "RNA")
dev.off()



remotes::install_github("pwwang/scplotter")
library(scplotter)
FeatureStatPlot(pbmc.anotated, features = c("PPBP", "TXNIP"), group.by = "ORR_1")


##

# Heatmap por tipo celular  T1=================================================
#

# Neutrofilos inicia -----------------------------------------------------------

pseudobulk.neutro <- AggregateExpression(
  object = pbmc.anotated[, pbmc.anotated$celltype3%in%"Neutrophils"],
  group.by = c("orig.ident", "celltype3"),
  assays = "RNA",
  return.seurat = FALSE
)

matriz.pseudo.neutro <- pseudobulk.neutro$RNA

genes.Neutrophils <- mk.T1.celltype.sig$Neutrophils$gene
muestras.T1 <- grep("001", colnames(matriz.pseudo.neutro), value = TRUE) 
matriz.T1.neutro <- matriz.pseudo.neutro[genes.Neutrophils, muestras.T1]

# Normalización matriz T3
matriz.log.T1.neutro <- log2(matriz.T1.neutro + 1)
matriz.escalada.T1 <- t(scale(t(matriz.log.T1.neutro)))

colores <- circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
colores.anot.sup <- list(
ORR_1 = c("Respondedor" = "goldenrod1", "No-respondedor" = "lightskyblue4")
)
colores.anot.lat <- list(
  foldFC = c("UP" = "#76EE00", "DOWN" = "#A3123A")
)

# preparación anotaciones en gráfico
anotacion_superior <- ComplexHeatmap::HeatmapAnnotation(
  ORR_1 = unique(pbmc.anotated@meta.data[pbmc.anotated$Time%in%"T1", c("orig.ident", "ORR_1")])[, 2],
  col = colores.anot.sup
)
anotacion_lateral <- ComplexHeatmap::rowAnnotation(
  foldFC = ifelse(mk.T1.celltype.sig$Neutrophils$avg_log2FC>1.5, "UP", "DOWN"),
  col = colores.anot.lat
)

png(filename = file.path(results.dir, paste0("Heatmap-T1-Neutrofilos-12-", exp, ".png")),
    width = 8, 
    height = 11, 
    units = "in", 
    res = 800,
    bg = "white")
ComplexHeatmap::Heatmap(
  matriz.escalada.T1, 
  name = "Z-score", 
  
  col = colores,
  cluster_rows = TRUE,
  cluster_columns = T,
  show_row_names = TRUE,
  top_annotation = anotacion_superior,
  left_annotation = anotacion_lateral,
  show_column_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 14),
  column_names_gp = grid::gpar(fontsize = 14),
  
  column_title = "Neutrofilos",
  column_title_gp = grid::gpar(fontsize = 16, fontface = "bold") , 
  
  # Tamaño letra leyenda
  heatmap_legend_param = list(
  title_gp = grid::gpar(fontsize = 16, fontface = "bold"),
  labels_gp = grid::gpar(fontsize = 16)
  )
)

dev.off()


# Neutrofilos fin --------------------------------------------------------------

# Platelets inicia -----------------------------------------------------------

pseudobulk.Platelets <- AggregateExpression(
  object = pbmc.anotated[, pbmc.anotated$celltype3%in%"Platelets"],
  group.by = c("orig.ident", "celltype3"),
  assays = "RNA",
  return.seurat = FALSE
)

matriz.pseudo.Platelets <- pseudobulk.Platelets$RNA

genes.Platelets <- mk.T1.celltype.sig$Platelets$gene
muestras.T1 <- grep("001", colnames(matriz.pseudo.Platelets), value = TRUE) 
matriz.T1.Platelets <- matriz.pseudo.Platelets[genes.Platelets, muestras.T1]

# Normalización matriz T3
matriz.log.T1.Platelets <- log2(matriz.T1.Platelets + 1)
matriz.escalada.T1.Platelets <- t(scale(t(matriz.log.T1.Platelets)))

colores <- circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
colores.anot.sup <- list(
  ORR_1 = c("Respondedor" = "goldenrod1", "No-respondedor" = "lightskyblue4")
)
colores.anot.lat <- list(
  foldFC = c("UP" = "#76EE00", "DOWN" = "#A3123A")
)

# preparación anotaciones en gráfico
anotacion_superior <- ComplexHeatmap::HeatmapAnnotation(
  ORR_1 = unique(pbmc.anotated@meta.data[pbmc.anotated$Time%in%"T1", c("orig.ident", "ORR_1")])[, 2],
  col = colores.anot.sup
)
anotacion_lateral <- ComplexHeatmap::rowAnnotation(
  foldFC = ifelse(mk.T1.celltype.sig$Platelets$avg_log2FC>1.5, "UP", "DOWN"),
  col = colores.anot.lat
)

png(filename = file.path(results.dir, paste0("Heatmap-T1-Platelets-12-", exp, ".png")),
    width = 7, 
    height = 22, 
    units = "in", 
    res = 800,
    bg = "white")
ComplexHeatmap::Heatmap(
  matriz.escalada.T1.Platelets, 
  name = "Z-score", 
  col = colores,
  cluster_rows = TRUE,
  cluster_columns = T,
  show_row_names = TRUE,
  top_annotation = anotacion_superior,
  left_annotation = anotacion_lateral,
  show_column_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 10),
  column_names_gp = grid::gpar(fontsize = 14),
  
  column_title = "Plaquetas",
  column_title_gp = grid::gpar(fontsize = 16, fontface = "bold") , 
  
  # Tamaño letra leyenda
  heatmap_legend_param = list(
    title_gp = grid::gpar(fontsize = 16, fontface = "bold"),
    labels_gp = grid::gpar(fontsize = 16)
  )
)
dev.off()

# Platelets fin --------------------------------------------------------------

# Memory B cells inicia --------------------------------------------------------------
pseudobulk.Bcells <- AggregateExpression(
  object = pbmc.anotated[, pbmc.anotated$celltype3%in%"Memory B cells"],
  group.by = c("orig.ident", "celltype3"),
  assays = "RNA",
  return.seurat = FALSE
)

matriz.pseudo.Bcells <- pseudobulk.Bcells$RNA

genes.Bcells <- mk.T1.celltype.sig$"Memory B cells"$gene
muestras.T1 <- grep("001", colnames(matriz.pseudo.Bcells), value = TRUE) 
matriz.T1.Bcells <- matriz.pseudo.Bcells[genes.Bcells, muestras.T1]

# Normalización matriz T1
matriz.log.T1.Bcells <- log2(matriz.T1.Bcells + 1)
matriz.escalada.T1.Bcells <- t(scale(t(matriz.log.T1.Bcells)))

colores <- circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
colores.anot.sup <- list(
  ORR_1 = c("Respondedor" = "goldenrod1", "No-respondedor" = "lightskyblue4")
)
colores.anot.lat <- list(
  foldFC = c("UP" = "#76EE00", "DOWN" = "#A3123A")
)

# preparación anotaciones en gráfico
meta.T1 <- unique(pbmc.anotated@meta.data[pbmc.anotated$Time %in% "T1", c("orig.ident", "ORR_1")])
vector_meta <- setNames(meta.T1$ORR_1, meta.T1$orig.ident)
names(vector_meta) <- gsub("_", "-", names(vector_meta))
  # Filtrar y ordenar el vector usando estrictamente las 5 columnas de la matriz de B cells
vector_anotacion_filtrado <- vector_meta[match(colnames(matriz.escalada.T1.Bcells), names(vector_meta))]

anotacion_superior.Bcells <- ComplexHeatmap::HeatmapAnnotation(
  ORR_1 = vector_anotacion_filtrado,
  col = colores.anot.sup
)

anotacion_lateral <- ComplexHeatmap::rowAnnotation(
  foldFC = ifelse(mk.T1.celltype.sig$"Memory B cells"$avg_log2FC>1.5, "UP", "DOWN"),
  col = colores.anot.lat
)

png(filename = file.path(results.dir, paste0("Heatmap-T1-Bcells-Memory-12-", exp, ".png")),
    width = 7, 
    height =20, 
    units = "in", 
    res = 800,
    bg = "white")
ComplexHeatmap::Heatmap(
  matriz.escalada.T1.Bcells, # no sale porque la anotación es para 6 muestras y Bcells solo hay 5
  name = "Z-score", 
  col = colores,
  cluster_rows = TRUE,
  cluster_columns = T,
  show_row_names = TRUE,
  top_annotation = anotacion_superior.Bcells,
  left_annotation = anotacion_lateral,
  show_column_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 10),
  column_names_gp = grid::gpar(fontsize = 14),
  
  column_title = "Celulas B de memoria",
  column_title_gp = grid::gpar(fontsize = 16, fontface = "bold") , 
  
  # Tamaño letra leyenda
  heatmap_legend_param = list(
    title_gp = grid::gpar(fontsize = 16, fontface = "bold"),
    labels_gp = grid::gpar(fontsize = 16))
)
dev.off()

# Memory B cells fin --------------------------------------------------------------

# Naive B cells inicia --------------------------------------------------------------
pseudobulk.BcellsNaive <- AggregateExpression(
  object = pbmc.anotated[, pbmc.anotated$celltype3%in%"Naive B cells"],
  group.by = c("orig.ident", "celltype3"),
  assays = "RNA",
  return.seurat = FALSE
)

matriz.pseudo.BcellsNaive <- pseudobulk.BcellsNaive$RNA

genes.BcellsNaive <- mk.T1.celltype.sig$"Naive B cells"$gene

muestras.T1 <- grep("001", colnames(matriz.pseudo.BcellsNaive), value = TRUE) 
matriz.T1.BcellsNaive <- matriz.pseudo.BcellsNaive[genes.BcellsNaive, muestras.T1]

# Normalización matriz T3
matriz.log.T1.BcellsNaive <- log2(matriz.T1.BcellsNaive + 1)
matriz.escalada.T1.BcellsNaive <- t(scale(t(matriz.log.T1.BcellsNaive)))

colores <- circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
colores.anot.sup <- list(
  ORR_1 = c("Respondedor" = "goldenrod1", "No-respondedor" = "lightskyblue4")
)
colores.anot.lat <- list(
  foldFC = c("UP" = "#76EE00", "DOWN" = "#A3123A")
)

# preparación anotaciones en gráfico
anotacion_superior <- ComplexHeatmap::HeatmapAnnotation(
  ORR_1 = unique(pbmc.anotated@meta.data[pbmc.anotated$Time%in%"T1", c("orig.ident", "ORR_1")])[, 2],
  col = colores.anot.sup
)
anotacion_lateral <- ComplexHeatmap::rowAnnotation(
  foldFC = ifelse(mk.T1.celltype.sig$"Naive B cells"$avg_log2FC>1.5, "UP", "DOWN"),
  col = colores.anot.lat
)

png(filename = file.path(results.dir, paste0("Heatmap-T1-Bcells-Naive-12-", exp, ".png")),
    width = 8, 
    height = 6, 
    units = "in", 
    res = 800,
    bg = "white")
ComplexHeatmap::Heatmap(
  matriz.escalada.T1.BcellsNaive, 
  name = "Z-score", 
  col = colores,
  cluster_rows = TRUE,
  cluster_columns = T,
  show_row_names = TRUE,
  top_annotation = anotacion_superior,
  left_annotation = anotacion_lateral,
  show_column_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 14),
  column_names_gp = grid::gpar(fontsize = 14),
  column_title = "Celulas B Naive",
  column_title_gp = grid::gpar(fontsize = 16, fontface = "bold") , 
  
  # Tamaño letra leyenda
  heatmap_legend_param = list(
    title_gp = grid::gpar(fontsize = 16, fontface = "bold"),
    labels_gp = grid::gpar(fontsize = 16))
)
dev.off()

# Naive B cells fin ------------------------------------------------------------


# Non Clasical Monocytes inicia --------------------------------------------------------------
pseudobulk.NonCMonocytes <- AggregateExpression(
  object = pbmc.anotated[, pbmc.anotated$celltype3%in%"Non-classical monocytes"],
  group.by = c("orig.ident", "celltype3"),
  assays = "RNA",
  return.seurat = FALSE
)

matriz.pseudo.NonCMonocytes <- pseudobulk.NonCMonocytes$RNA

genes.NonCMonocytes <- mk.T1.celltype.sig$"Non-classical monocytes"$gene

muestras.T1 <- grep("001", colnames(matriz.pseudo.NonCMonocytes), value = TRUE) 
matriz.T1.NonCMonocytes <- matriz.pseudo.NonCMonocytes[genes.NonCMonocytes, muestras.T1]

# Normalización matriz T3
matriz.log.T1.NonCMonocytes <- log2(matriz.T1.NonCMonocytes + 1)
matriz.escalada.T1.NonCMonocytes <- t(scale(t(matriz.log.T1.NonCMonocytes)))

colores <- circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
colores.anot.sup <- list(
  ORR_1 = c("Respondedor" = "goldenrod1", "No-respondedor" = "lightskyblue4")
)
colores.anot.lat <- list(
  foldFC = c("UP" = "#76EE00", "DOWN" = "#A3123A")
)

# preparación anotaciones en gráfico
anotacion_superior <- ComplexHeatmap::HeatmapAnnotation(
  ORR_1 = unique(pbmc.anotated@meta.data[pbmc.anotated$Time%in%"T1", c("orig.ident", "ORR_1")])[, 2],
  col = colores.anot.sup
)
anotacion_lateral <- ComplexHeatmap::rowAnnotation(
  foldFC = ifelse(mk.T1.celltype.sig$"Non-classical monocytes"$avg_log2FC>1.5, "UP", "DOWN"),
  col = colores.anot.lat
)

png(filename = file.path(results.dir, paste0("Heatmap-T1-NonCMonocytes-12-", exp, ".png")),
    width = 8, 
    height = 13, 
    units = "in", 
    res = 800,
    bg = "white")
ComplexHeatmap::Heatmap(
  matriz.escalada.T1.NonCMonocytes, 
  name = "Z-score", 
  col = colores,
  cluster_rows = TRUE,
  cluster_columns = T,
  show_row_names = TRUE,
  top_annotation = anotacion_superior,
  left_annotation = anotacion_lateral,
  show_column_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 14),
  column_names_gp = grid::gpar(fontsize = 14),
  
  column_title = "Monocitos no clásicos",
  column_title_gp = grid::gpar(fontsize = 16, fontface = "bold") , 
  
  # Tamaño letra leyenda
  heatmap_legend_param = list(
    title_gp = grid::gpar(fontsize = 16, fontface = "bold"),
    labels_gp = grid::gpar(fontsize = 16))
)
dev.off()

# Non Clasical Monocytes fin ------------------------------------------------------------


# Clasical Monocytes inicia --------------------------------------------------------------
pseudobulk.ClassMonocytes <- AggregateExpression(
  object = pbmc.anotated[, pbmc.anotated$celltype3%in%"Classical Monocytes"],
  group.by = c("orig.ident", "celltype3"),
  assays = "RNA",
  return.seurat = FALSE
)

matriz.pseudo.ClassMonocytes <- pseudobulk.ClassMonocytes$RNA

genes.ClassMonocytes <- mk.T1.celltype.sig$"Classical Monocytes"$gene

muestras.T1 <- grep("001", colnames(matriz.pseudo.ClassMonocytes), value = TRUE) 
matriz.T1.ClassMonocytes <- matriz.pseudo.ClassMonocytes[genes.ClassMonocytes, muestras.T1]

# Normalización matriz T3
matriz.log.T1.ClassMonocytes <- log2(matriz.T1.ClassMonocytes + 1)
matriz.escalada.T1.ClassMonocytes <- t(scale(t(matriz.log.T1.ClassMonocytes)))

colores <- circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
colores.anot.sup <- list(
  ORR_1 = c("Respondedor" = "goldenrod1", "No-respondedor" = "lightskyblue4")
)
colores.anot.lat <- list(
  foldFC = c("UP" = "#76EE00", "DOWN" = "#A3123A")
)

# preparación anotaciones en gráfico
anotacion_superior <- ComplexHeatmap::HeatmapAnnotation(
  ORR_1 = unique(pbmc.anotated@meta.data[pbmc.anotated$Time%in%"T1", c("orig.ident", "ORR_1")])[, 2],
  col = colores.anot.sup,
  annotation_name_gp = grid::gpar(fontsize = 14),
  simple_anno_size = unit(0.5, "cm")
)
anotacion_lateral <- ComplexHeatmap::rowAnnotation(
  foldFC = ifelse(mk.T1.celltype.sig$"Classical Monocytes"$avg_log2FC>1.5, "UP", "DOWN"),
  col = colores.anot.lat,
  annotation_name_gp = grid::gpar(fontsize = 14)
)

png(filename = file.path(results.dir, paste0("Heatmap-T1-ClassMonocytes-12-", exp, ".png")),
    width = 7, 
    height = 11, 
    units = "in", 
    res = 800,
    bg = "white")
ComplexHeatmap::Heatmap(
  matriz.escalada.T1.ClassMonocytes, 
  name = "Z-score", 
  col = colores,
  cluster_rows = TRUE,
  cluster_columns = T,
  show_row_names = TRUE,
  top_annotation = anotacion_superior,
  left_annotation = anotacion_lateral,
  show_column_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 14),
  column_names_gp = grid::gpar(fontsize = 14),
  
  column_title = "Monocitos clasicos",
  column_title_gp = grid::gpar(fontsize = 16, fontface = "bold") , 
  
  # Tamaño letra leyenda
  heatmap_legend_param = list(
    title_gp = grid::gpar(fontsize = 16, fontface = "bold"),
    labels_gp = grid::gpar(fontsize = 16))
  )

dev.off()

#  Clasical Monocytes fin ------------------------------------------------------------


# Naive CD4+ T cells inicia --------------------------------------------------------------
pseudobulk.CD4Naive <- AggregateExpression(
  object = pbmc.anotated[, pbmc.anotated$celltype3%in%"Naive CD4+ T cells"],
  group.by = c("orig.ident", "celltype3"),
  assays = "RNA",
  return.seurat = FALSE
)

matriz.pseudo.CD4Naive <- pseudobulk.CD4Naive$RNA

genes.CD4Naive <- mk.T1.celltype.sig$"Naive CD4+ T cells"$gene

muestras.T1 <- grep("001", colnames(matriz.pseudo.CD4Naive), value = TRUE) 
matriz.T1.CD4Naive <- matriz.pseudo.CD4Naive[genes.CD4Naive, muestras.T1]

# Normalización matriz T3
matriz.log.T1.CD4Naive <- log2(matriz.T1.CD4Naive + 1)
matriz.escalada.T1.CD4Naive <- t(scale(t(matriz.log.T1.CD4Naive)))

colores <- circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
colores.anot.sup <- list(
  ORR_1 = c("Respondedor" = "goldenrod1", "No-respondedor" = "lightskyblue4")
)
colores.anot.lat <- list(
  foldFC = c("UP" = "#76EE00", "DOWN" = "#A3123A")
)

# preparación anotaciones en gráfico
anotacion_superior <- ComplexHeatmap::HeatmapAnnotation(
  ORR_1 = unique(pbmc.anotated@meta.data[pbmc.anotated$Time%in%"T1", c("orig.ident", "ORR_1")])[, 2],
  col = colores.anot.sup
)
anotacion_lateral <- ComplexHeatmap::rowAnnotation(
  foldFC = ifelse(mk.T1.celltype.sig$"Naive CD4+ T cells"$avg_log2FC>1.5, "UP", "DOWN"),
  col = colores.anot.lat
)

png(filename = file.path(results.dir, paste0("Heatmap-T1-CD4Naive-12-", exp, ".png")),
    width = 8, 
    height = 6, 
    units = "in", 
    res = 800,
    bg = "white")
ComplexHeatmap::Heatmap(
  matriz.escalada.T1.CD4Naive, 
  name = "Z-score", 
  col = colores,
  cluster_rows = TRUE,
  cluster_columns = T,
  show_row_names = TRUE,
  top_annotation = anotacion_superior,
  left_annotation = anotacion_lateral,
  show_column_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 14),
  column_names_gp = grid::gpar(fontsize = 14),
  
  column_title = "Celulas T CD4+ naive",
  column_title_gp = grid::gpar(fontsize = 16, fontface = "bold") , 
  
  # Tamaño letra leyenda
  heatmap_legend_param = list(
    title_gp = grid::gpar(fontsize = 16, fontface = "bold"),
    labels_gp = grid::gpar(fontsize = 16))
)
dev.off()

# Naive CD4+ T cells fin ------------------------------------------------------------


# Memory CD4+ T cells inicia --------------------------------------------------------------
pseudobulk.CD4Memory <- AggregateExpression(
  object = pbmc.anotated[, pbmc.anotated$celltype3%in%"Memory CD4+ T cells"],
  group.by = c("orig.ident", "celltype3"),
  assays = "RNA",
  return.seurat = FALSE
)

matriz.pseudo.CD4Memory <- pseudobulk.CD4Memory$RNA

genes.CD4Memory <- mk.T1.celltype.sig$"Memory CD4+ T cells"$gene

muestras.T1 <- grep("001", colnames(matriz.pseudo.CD4Memory), value = TRUE) 
matriz.T1.CD4Memory <- matriz.pseudo.CD4Memory[genes.CD4Memory, muestras.T1]

# Normalización matriz T3
matriz.log.T1.CD4Memory <- log2(matriz.T1.CD4Memory + 1)
matriz.escalada.T1.CD4Memory <- t(scale(t(matriz.log.T1.CD4Memory)))

colores <- circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
colores.anot.sup <- list(
  ORR_1 = c("Respondedor" = "goldenrod1", "No-respondedor" = "lightskyblue4")
)
colores.anot.lat <- list(
  foldFC = c("UP" = "#76EE00", "DOWN" = "#A3123A")
)

# preparación anotaciones en gráfico
anotacion_superior <- ComplexHeatmap::HeatmapAnnotation(
  ORR_1 = unique(pbmc.anotated@meta.data[pbmc.anotated$Time%in%"T1", c("orig.ident", "ORR_1")])[, 2],
  col = colores.anot.sup
)
anotacion_lateral <- ComplexHeatmap::rowAnnotation(
  foldFC = ifelse(mk.T1.celltype.sig$"Memory CD4+ T cells"$avg_log2FC>1.5, "UP", "DOWN"),
  col = colores.anot.lat
)

png(filename = file.path(results.dir, paste0("Heatmap-T1-CD4Memory-12-", exp, ".png")),
    width = 8, 
    height = 8, 
    units = "in", 
    res = 800,
    bg = "white")
ComplexHeatmap::Heatmap(
  matriz.escalada.T1.CD4Memory, 
  name = "Z-score", 
  col = colores,
  cluster_rows = TRUE,
  cluster_columns = T,
  show_row_names = TRUE,
  top_annotation = anotacion_superior,
  left_annotation = anotacion_lateral,
  show_column_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 14),
  column_names_gp = grid::gpar(fontsize = 14),
  
  column_title = "Celulas T CD4+ de memoria",
  column_title_gp = grid::gpar(fontsize = 16, fontface = "bold") , 
  
  # Tamaño letra leyenda
  heatmap_legend_param = list(
    title_gp = grid::gpar(fontsize = 16, fontface = "bold"),
    labels_gp = grid::gpar(fontsize = 16))
  
)
dev.off()

# Memory CD4+ T cells fin ------------------------------------------------------------


# CD8+ NKT-like cells inicia --------------------------------------------------------------
pseudobulk.CD8NK <- AggregateExpression(
  object = pbmc.anotated[, pbmc.anotated$celltype3%in%"CD8+ NKT-like cells"],
  group.by = c("orig.ident", "celltype3"),
  assays = "RNA",
  return.seurat = FALSE
)

matriz.pseudo.CD8NK <- pseudobulk.CD8NK$RNA

genes.CD8NK <- mk.T1.celltype.sig$"CD8+ NKT-like cells"$gene

muestras.T1 <- grep("001", colnames(matriz.pseudo.CD8NK), value = TRUE) 
matriz.T1.CD8NK <- matriz.pseudo.CD8NK[genes.CD8NK, muestras.T1]

# Normalización matriz T3
matriz.log.T1.CD8NK <- log2(matriz.T1.CD8NK + 1)
matriz.escalada.T1.CD8NK <- t(scale(t(matriz.log.T1.CD8NK)))

colores <- circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
colores.anot.sup <- list(
  ORR_1 = c("Respondedor" = "goldenrod1", "No-respondedor" = "lightskyblue4")
)
colores.anot.lat <- list(
  foldFC = c("UP" = "#76EE00", "DOWN" = "#A3123A")
)

# preparación anotaciones en gráfico
anotacion_superior <- ComplexHeatmap::HeatmapAnnotation(
  ORR_1 = unique(pbmc.anotated@meta.data[pbmc.anotated$Time%in%"T1", c("orig.ident", "ORR_1")])[, 2],
  col = colores.anot.sup
)
anotacion_lateral <- ComplexHeatmap::rowAnnotation(
  foldFC = ifelse(mk.T1.celltype.sig$"CD8+ NKT-like cells"$avg_log2FC>1.5, "UP", "DOWN"),
  col = colores.anot.lat
)

png(filename = file.path(results.dir, paste0("Heatmap-T1-CD8NK-12-", exp, ".png")),
    width = 8, 
    height = 6, 
    units = "in", 
    res = 800,
    bg = "white")
ComplexHeatmap::Heatmap(
  matriz.escalada.T1.CD8NK, 
  name = "Z-score", 
  col = colores,
  cluster_rows = TRUE,
  cluster_columns = T,
  show_row_names = TRUE,
  top_annotation = anotacion_superior,
  left_annotation = anotacion_lateral,
  show_column_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 14),
  column_names_gp = grid::gpar(fontsize = 14),
  
  column_title = "Celulas tipo NKT CD8+",
  column_title_gp = grid::gpar(fontsize = 16, fontface = "bold") , 
  
  # Tamaño letra leyenda
  heatmap_legend_param = list(
    title_gp = grid::gpar(fontsize = 16, fontface = "bold"),
    labels_gp = grid::gpar(fontsize = 16))
)
dev.off()

# CD8+ NKT-like cells fin ------------------------------------------------------------

# Myeloid Dendritic cells inicia --------------------------------------------------------------
pseudobulk.MyeloidD <- AggregateExpression(
  object = pbmc.anotated[, pbmc.anotated$celltype3%in%"Myeloid Dendritic cells"],
  group.by = c("orig.ident", "celltype3"),
  assays = "RNA",
  return.seurat = FALSE
)

matriz.pseudo.MyeloidD <- pseudobulk.MyeloidD$RNA

genes.MyeloidD <- mk.T1.celltype.sig$"Myeloid Dendritic cells"$gene

muestras.T1 <- grep("001", colnames(matriz.pseudo.MyeloidD), value = TRUE) 
matriz.T1.MyeloidD <- matriz.pseudo.MyeloidD[genes.MyeloidD, muestras.T1]

# Normalización matriz T3
matriz.log.T1.MyeloidD <- log2(matriz.T1.MyeloidD + 1)
matriz.escalada.T1.MyeloidD <- t(scale(t(matriz.log.T1.MyeloidD)))

colores <- circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
colores.anot.sup <- list(
  ORR_1 = c("Respondedor" = "goldenrod1", "No-respondedor" = "lightskyblue4")
)
colores.anot.lat <- list(
  foldFC = c("UP" = "#76EE00", "DOWN" = "#A3123A")
)

# preparación anotaciones en gráfico
anotacion_superior <- ComplexHeatmap::HeatmapAnnotation(
  ORR_1 = unique(pbmc.anotated@meta.data[pbmc.anotated$Time%in%"T1", c("orig.ident", "ORR_1")])[, 2],
  col = colores.anot.sup
)
anotacion_lateral <- ComplexHeatmap::rowAnnotation(
  foldFC = ifelse(mk.T1.celltype.sig$"Myeloid Dendritic cells"$avg_log2FC>1.5, "UP", "DOWN"),
  col = colores.anot.lat
)

png(filename = file.path(results.dir, paste0("Heatmap-T1-MyeloidD-12-", exp, ".png")),
    width = 7, 
    height = 14, 
    units = "in", 
    res = 800,
    bg = "white")
ComplexHeatmap::Heatmap(
  matriz.escalada.T1.MyeloidD, 
  name = "Z-score", 
  col = colores,
  cluster_rows = TRUE,
  cluster_columns = T,
  show_row_names = TRUE,
  top_annotation = anotacion_superior,
  left_annotation = anotacion_lateral,
  show_column_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 13),
  column_names_gp = grid::gpar(fontsize = 14),
  
  column_title = "Celulas dendriticas mieloides",
  column_title_gp = grid::gpar(fontsize = 16, fontface = "bold") , 
  
  # Tamaño letra leyenda
  heatmap_legend_param = list(
    title_gp = grid::gpar(fontsize = 16, fontface = "bold"),
    labels_gp = grid::gpar(fontsize = 16))
)
dev.off()

# Myeloid Dendritic cells fin ------------------------------------------------------------


# Heatmap por tipo celular  T3 =================================================
#

# juanlu inicia -----------------------------------------------------------

pseudobulk.neutro <- AggregateExpression(
  object = pbmc.anotated[, pbmc.anotated$celltype3%in%"Neutrophils"],
  group.by = c("orig.ident", "celltype3"),
  assays = "RNA",
  return.seurat = FALSE
)

matriz.pseudo.neutro <- pseudobulk.neutro$RNA

genes.Neutrophils <- mk.T3.celltype.sig$Neutrophils$gene
muestras.T3 <- grep("003", colnames(matriz.pseudo.neutro), value = TRUE) 
matriz.T3.neutro <- matriz.pseudo.neutro[genes.Neutrophils, muestras.T3]

# Normalización matriz T3
matriz.log.T3.neutro <- log2(matriz.T3.neutro + 1)
matriz.escalada.T3 <- t(scale(t(matriz.log.T3.neutro)))

colores <- circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
colores.anot.sup <- list(
  ORR_1 = c("Respondedor" = "goldenrod1", "No-respondedor" = "lightskyblue4")
)
colores.anot.lat <- list(
  foldFC = c("UP" = "#76EE00", "DOWN" = "#A3123A")
)

# preparación anotaciones en gráfico
anotacion_superior <- ComplexHeatmap::HeatmapAnnotation(
  ORR_1 = unique(pbmc.anotated@meta.data[pbmc.anotated$Time%in%"T3", c("orig.ident", "ORR_1")])[, 2],
  col = colores.anot.sup
)
anotacion_lateral <- ComplexHeatmap::rowAnnotation(
  foldFC = ifelse(mk.T3.celltype.sig$Neutrophils$avg_log2FC>1.5, "UP", "DOWN"),
  col = colores.anot.lat
)

png(filename = file.path(results.dir, paste0("Heatmap-T3-Neutrofilos-12-", exp, ".png")),
    width = 10, 
    height = 13, 
    units = "in", 
    res = 300,
    bg = "white")
ComplexHeatmap::Heatmap(
  matriz.escalada.T3, 
  name = "Z-score", 
  col = colores,
  cluster_rows = TRUE,
  cluster_columns = T,
  show_row_names = TRUE,
  top_annotation = anotacion_superior,
  left_annotation = anotacion_lateral,
  show_column_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 8),
  column_names_gp = grid::gpar(fontsize = 10),
) 
dev.off()


# juanlu fin --------------------------------------------------------------

# Platelets inicia -----------------------------------------------------------

pseudobulk.Platelets <- AggregateExpression(
  object = pbmc.anotated[, pbmc.anotated$celltype3%in%"Platelets"],
  group.by = c("orig.ident", "celltype3"),
  assays = "RNA",
  return.seurat = FALSE
)

matriz.pseudo.Platelets <- pseudobulk.Platelets$RNA

genes.Platelets <- mk.T3.celltype.sig$Platelets$gene
muestras.T3 <- grep("003", colnames(matriz.pseudo.Platelets), value = TRUE) 
matriz.T3.Platelets <- matriz.pseudo.Platelets[genes.Platelets, muestras.T3]

# Normalización matriz T3
matriz.log.T3.Platelets <- log2(matriz.T3.Platelets + 1)
matriz.escalada.T3.Platelets <- t(scale(t(matriz.log.T3.Platelets)))

colores <- circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
colores.anot.sup <- list(
  ORR_1 = c("Respondedor" = "goldenrod1", "No-respondedor" = "lightskyblue4")
)
colores.anot.lat <- list(
  foldFC = c("UP" = "#76EE00", "DOWN" = "#A3123A")
)

# preparación anotaciones en gráfico
anotacion_superior <- ComplexHeatmap::HeatmapAnnotation(
  ORR_1 = unique(pbmc.anotated@meta.data[pbmc.anotated$Time%in%"T3", c("orig.ident", "ORR_1")])[, 2],
  col = colores.anot.sup
)
anotacion_lateral <- ComplexHeatmap::rowAnnotation(
  foldFC = ifelse(mk.T3.celltype.sig$Platelets$avg_log2FC>1.5, "UP", "DOWN"),
  col = colores.anot.lat
)

png(filename = file.path(results.dir, paste0("Heatmap-T3-Platelets-12-", exp, ".png")),
    width = 10, 
    height = 13, 
    units = "in", 
    res = 300,
    bg = "white")
ComplexHeatmap::Heatmap(
  matriz.escalada.T3.Platelets, 
  name = "Z-score", 
  col = colores,
  cluster_rows = TRUE,
  cluster_columns = T,
  show_row_names = TRUE,
  top_annotation = anotacion_superior,
  left_annotation = anotacion_lateral,
  show_column_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 8),
  column_names_gp = grid::gpar(fontsize = 10)
)
dev.off()

# Platelets fin --------------------------------------------------------------

# Memory B cells inicia --------------------------------------------------------------
pseudobulk.Bcells <- AggregateExpression(
  object = pbmc.anotated[, pbmc.anotated$celltype3%in%"Memory B cells"],
  group.by = c("orig.ident", "celltype3"),
  assays = "RNA",
  return.seurat = FALSE
)

matriz.pseudo.Bcells <- pseudobulk.Bcells$RNA

genes.Bcells <- mk.T3.celltype.sig$"Memory B cells"$gene

muestras.T3 <- grep("003", colnames(matriz.pseudo.Bcells), value = TRUE) 
matriz.T3.Bcells <- matriz.pseudo.Bcells[genes.Bcells, muestras.T3]

# Normalización matriz T3
matriz.log.T3.Bcells <- log2(matriz.T3.Bcells + 1)
matriz.escalada.T3.Bcells <- t(scale(t(matriz.log.T3.Bcells)))

colores <- circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
colores.anot.sup <- list(
  ORR_1 = c("Respondedor" = "goldenrod1", "No-respondedor" = "lightskyblue4")
)
colores.anot.lat <- list(
  foldFC = c("UP" = "#76EE00", "DOWN" = "#A3123A")
)

# preparación anotaciones en gráfico
meta.Bcells.T3 <- unique(pbmc.anotated@meta.data[pbmc.anotated$Time %in% "T3", c("orig.ident", "ORR_1")])
vector_meta.Bcells <- setNames(meta.Bcells$ORR_1, meta.Bcells$orig.ident)
names(vector_meta.Bcells) <- gsub("_", "-", names(vector_meta.Bcells))
# Filtrar y ordenar el vector usando estrictamente las 5 columnas de la matriz de B cells
vector_anotacion_filtrado.Bcells <- vector_meta.Bcells[match(colnames(matriz.escalada.T3.Bcells), names(vector_meta.Bcells))]

anotacion_superior.Bcells <- ComplexHeatmap::HeatmapAnnotation(
  ORR_1 = vector_anotacion_filtrado.Bcells,
  col = colores.anot.sup
)

anotacion_lateral <- ComplexHeatmap::rowAnnotation(
  foldFC = ifelse(mk.T3.celltype.sig$"Memory B cells"$avg_log2FC>1.5, "UP", "DOWN"),
  col = colores.anot.lat
)

png(filename = file.path(results.dir, paste0("Heatmap-T3-Bcells-Memory-12-", exp, ".png")),
    width = 10, 
    height = 13, 
    units = "in", 
    res = 300,
    bg = "white")
ComplexHeatmap::Heatmap(
  matriz.escalada.T3.Bcells, 
  name = "Z-score", 
  col = colores,
  cluster_rows = TRUE,
  cluster_columns = T,
  show_row_names = TRUE,
  top_annotation = anotacion_superior.Bcells,
  left_annotation = anotacion_lateral,
  show_column_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 8),
  column_names_gp = grid::gpar(fontsize = 10)
)
dev.off()

# Memory B cells fin --------------------------------------------------------------

# Naive B cells inicia --------------------------------------------------------------
pseudobulk.BcellsNaive <- AggregateExpression(
  object = pbmc.anotated[, pbmc.anotated$celltype3%in%"Naive B cells"],
  group.by = c("orig.ident", "celltype3"),
  assays = "RNA",
  return.seurat = FALSE
)

matriz.pseudo.BcellsNaive <- pseudobulk.BcellsNaive$RNA

genes.BcellsNaive <- mk.T3.celltype.sig$"Naive B cells"$gene

muestras.T3 <- grep("003", colnames(matriz.pseudo.BcellsNaive), value = TRUE) 
matriz.T3.BcellsNaive <- matriz.pseudo.BcellsNaive[genes.BcellsNaive, muestras.T3]

# Normalización matriz T3
matriz.log.T3.BcellsNaive <- log2(matriz.T3.BcellsNaive + 1)
matriz.escalada.T3.BcellsNaive <- t(scale(t(matriz.log.T3.BcellsNaive)))

colores <- circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
colores.anot.sup <- list(
  ORR_1 = c("Respondedor" = "goldenrod1", "No-respondedor" = "lightskyblue4")
)
colores.anot.lat <- list(
  foldFC = c("UP" = "#76EE00", "DOWN" = "#A3123A")
)

# preparación anotaciones en gráfico
anotacion_superior <- ComplexHeatmap::HeatmapAnnotation(
  ORR_1 = unique(pbmc.anotated@meta.data[pbmc.anotated$Time%in%"T3", c("orig.ident", "ORR_1")])[, 2],
  col = colores.anot.sup
)
anotacion_lateral <- ComplexHeatmap::rowAnnotation(
  foldFC = ifelse(mk.T3.celltype.sig$"Naive B cells"$avg_log2FC<1.5, "DOWN", "UP"),
  col = colores.anot.lat
)

png(filename = file.path(results.dir, paste0("Heatmap-T3-Bcells-Naive-12-", exp, ".png")),
    width = 10, 
    height = 13, 
    units = "in", 
    res = 300,
    bg = "white")
ComplexHeatmap::Heatmap(
  matriz.escalada.T3.BcellsNaive, 
  name = "Z-score", 
  col = colores,
  cluster_rows = TRUE,
  cluster_columns = T,
  show_row_names = TRUE,
  top_annotation = anotacion_superior,
  left_annotation = anotacion_lateral,
  show_column_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 8),
  column_names_gp = grid::gpar(fontsize = 10)
)
dev.off()

# Naive B cells fin ------------------------------------------------------------


# Non Clasical Monocytes inicia --------------------------------------------------------------
pseudobulk.NonCMonocytes <- AggregateExpression(
  object = pbmc.anotated[, pbmc.anotated$celltype3%in%"Non-classical monocytes"],
  group.by = c("orig.ident", "celltype3"),
  assays = "RNA",
  return.seurat = FALSE
)

matriz.pseudo.NonCMonocytes <- pseudobulk.NonCMonocytes$RNA

genes.NonCMonocytes <- mk.T3.celltype.sig$"Non-classical monocytes"$gene

muestras.T3 <- grep("003", colnames(matriz.pseudo.NonCMonocytes), value = TRUE) 
matriz.T3.NonCMonocytes <- matriz.pseudo.NonCMonocytes[genes.NonCMonocytes, muestras.T3]

# Normalización matriz T3
matriz.log.T3.NonCMonocytes <- log2(matriz.T3.NonCMonocytes + 1)
matriz.escalada.T3.NonCMonocytes <- t(scale(t(matriz.log.T3.NonCMonocytes)))

colores <- circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
colores.anot.sup <- list(
  ORR_1 = c("Respondedor" = "goldenrod1", "No-respondedor" = "lightskyblue4")
)
colores.anot.lat <- list(
  foldFC = c("UP" = "#76EE00", "DOWN" = "#A3123A")
)

# preparación anotaciones en gráfico
anotacion_superior <- ComplexHeatmap::HeatmapAnnotation(
  ORR_1 = unique(pbmc.anotated@meta.data[pbmc.anotated$Time%in%"T3", c("orig.ident", "ORR_1")])[, 2],
  col = colores.anot.sup
)
anotacion_lateral <- ComplexHeatmap::rowAnnotation(
  foldFC = ifelse(mk.T3.celltype.sig$"Non-classical monocytes"$avg_log2FC>1.5, "UP", "DOWN"),
  col = colores.anot.lat
)

png(filename = file.path(results.dir, paste0("Heatmap-T3-NonCMonocytes-12-", exp, ".png")),
    width = 10, 
    height = 13, 
    units = "in", 
    res = 300,
    bg = "white")
ComplexHeatmap::Heatmap(
  matriz.escalada.T3.NonCMonocytes, 
  name = "Z-score", 
  col = colores,
  cluster_rows = TRUE,
  cluster_columns = T,
  show_row_names = TRUE,
  top_annotation = anotacion_superior,
  left_annotation = anotacion_lateral,
  show_column_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 8),
  column_names_gp = grid::gpar(fontsize = 10)
)
dev.off()

# Non Clasical Monocytes fin ------------------------------------------------------------


# Clasical Monocytes inicia --------------------------------------------------------------
pseudobulk.ClassMonocytes <- AggregateExpression(
  object = pbmc.anotated[, pbmc.anotated$celltype3%in%"Classical Monocytes"],
  group.by = c("orig.ident", "celltype3"),
  assays = "RNA",
  return.seurat = FALSE
)

matriz.pseudo.ClassMonocytes <- pseudobulk.ClassMonocytes$RNA

genes.ClassMonocytes <- mk.T3.celltype.sig$"Classical Monocytes"$gene

muestras.T3 <- grep("003", colnames(matriz.pseudo.ClassMonocytes), value = TRUE) 
matriz.T3.ClassMonocytes <- matriz.pseudo.ClassMonocytes[genes.ClassMonocytes, muestras.T3]

# Normalización matriz T3
matriz.log.T3.ClassMonocytes <- log2(matriz.T3.ClassMonocytes + 1)
matriz.escalada.T3.ClassMonocytes <- t(scale(t(matriz.log.T3.ClassMonocytes)))

colores <- circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
colores.anot.sup <- list(
  ORR_1 = c("Respondedor" = "goldenrod1", "No-respondedor" = "lightskyblue4")
)
colores.anot.lat <- list(
  foldFC = c("UP" = "#76EE00", "DOWN" = "#A3123A")
)

# preparación anotaciones en gráfico
anotacion_superior <- ComplexHeatmap::HeatmapAnnotation(
  ORR_1 = unique(pbmc.anotated@meta.data[pbmc.anotated$Time%in%"T3", c("orig.ident", "ORR_1")])[, 2],
  col = colores.anot.sup
)
anotacion_lateral <- ComplexHeatmap::rowAnnotation(
  foldFC = ifelse(mk.T3.celltype.sig$"Classical Monocytes"$avg_log2FC>1.5, "UP", "DOWN"),
  col = colores.anot.lat
)

png(filename = file.path(results.dir, paste0("Heatmap-T3-ClassMonocytes-12-", exp, ".png")),
    width = 10, 
    height = 13, 
    units = "in", 
    res = 300,
    bg = "white")
ComplexHeatmap::Heatmap(
  matriz.escalada.T3.ClassMonocytes, 
  name = "Z-score", 
  col = colores,
  cluster_rows = TRUE,
  cluster_columns = T,
  show_row_names = TRUE,
  top_annotation = anotacion_superior,
  left_annotation = anotacion_lateral,
  show_column_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 8),
  column_names_gp = grid::gpar(fontsize = 10)
)
dev.off()

#  Clasical Monocytes fin ------------------------------------------------------------


# Naive CD4+ T cells inicia --------------------------------------------------------------
pseudobulk.CD4Naive <- AggregateExpression(
  object = pbmc.anotated[, pbmc.anotated$celltype3%in%"Naive CD4+ T cells"],
  group.by = c("orig.ident", "celltype3"),
  assays = "RNA",
  return.seurat = FALSE
)

matriz.pseudo.CD4Naive <- pseudobulk.CD4Naive$RNA

genes.CD4Naive <- mk.T3.celltype.sig$"Naive CD4+ T cells"$gene

muestras.T3 <- grep("003", colnames(matriz.pseudo.CD4Naive), value = TRUE) 
matriz.T3.CD4Naive <- matriz.pseudo.CD4Naive[genes.CD4Naive, muestras.T3]

# Normalización matriz T3
matriz.log.T3.CD4Naive <- log2(matriz.T3.CD4Naive + 1)
matriz.escalada.T3.CD4Naive <- t(scale(t(matriz.log.T3.CD4Naive)))

colores <- circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
colores.anot.sup <- list(
  ORR_1 = c("Respondedor" = "goldenrod1", "No-respondedor" = "lightskyblue4")
)
colores.anot.lat <- list(
  foldFC = c("UP" = "#76EE00", "DOWN" = "#A3123A")
)

# preparación anotaciones en gráfico
anotacion_superior <- ComplexHeatmap::HeatmapAnnotation(
  ORR_1 = unique(pbmc.anotated@meta.data[pbmc.anotated$Time%in%"T3", c("orig.ident", "ORR_1")])[, 2],
  col = colores.anot.sup
)
anotacion_lateral <- ComplexHeatmap::rowAnnotation(
  foldFC = ifelse(mk.T3.celltype.sig$"Naive CD4+ T cells"$avg_log2FC>1.5, "UP", "DOWN"),
  col = colores.anot.lat
)

png(filename = file.path(results.dir, paste0("Heatmap-T3-CD4Naive-12-", exp, ".png")),
    width = 10, 
    height = 13, 
    units = "in", 
    res = 300,
    bg = "white")
ComplexHeatmap::Heatmap(
  matriz.escalada.T3.CD4Naive, 
  name = "Z-score", 
  col = colores,
  cluster_rows = TRUE,
  cluster_columns = T,
  show_row_names = TRUE,
  top_annotation = anotacion_superior,
  left_annotation = anotacion_lateral,
  show_column_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 8),
  column_names_gp = grid::gpar(fontsize = 10)
)
dev.off()

# Naive CD4+ T cells fin ------------------------------------------------------------


# Memory CD4+ T cells inicia --------------------------------------------------------------
pseudobulk.CD4Memory <- AggregateExpression(
  object = pbmc.anotated[, pbmc.anotated$celltype3%in%"Memory CD4+ T cells"],
  group.by = c("orig.ident", "celltype3"),
  assays = "RNA",
  return.seurat = FALSE
)

matriz.pseudo.CD4Memory <- pseudobulk.CD4Memory$RNA

genes.CD4Memory <- mk.T3.celltype.sig$"Memory CD4+ T cells"$gene

muestras.T3 <- grep("003", colnames(matriz.pseudo.CD4Memory), value = TRUE) 
matriz.T3.CD4Memory <- matriz.pseudo.CD4Memory[genes.CD4Memory, muestras.T3]

# Normalización matriz T3
matriz.log.T3.CD4Memory <- log2(matriz.T3.CD4Memory + 1)
matriz.escalada.T3.CD4Memory <- t(scale(t(matriz.log.T3.CD4Memory)))

colores <- circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
colores.anot.sup <- list(
  ORR_1 = c("Respondedor" = "goldenrod1", "No-respondedor" = "lightskyblue4")
)
colores.anot.lat <- list(
  foldFC = c("UP" = "#76EE00", "DOWN" = "#A3123A")
)

# preparación anotaciones en gráfico
anotacion_superior <- ComplexHeatmap::HeatmapAnnotation(
  ORR_1 = unique(pbmc.anotated@meta.data[pbmc.anotated$Time%in%"T3", c("orig.ident", "ORR_1")])[, 2],
  col = colores.anot.sup
)
anotacion_lateral <- ComplexHeatmap::rowAnnotation(
  foldFC = ifelse(mk.T3.celltype.sig$"Memory CD4+ T cells"$avg_log2FC>1.5, "UP", "DOWN"),
  col = colores.anot.lat
)

png(filename = file.path(results.dir, paste0("Heatmap-T3-CD4Memory-12-", exp, ".png")),
    width = 10, 
    height = 13, 
    units = "in", 
    res = 300,
    bg = "white")
ComplexHeatmap::Heatmap(
  matriz.escalada.T3.CD4Memory, 
  name = "Z-score", 
  col = colores,
  cluster_rows = TRUE,
  cluster_columns = T,
  show_row_names = TRUE,
  top_annotation = anotacion_superior,
  left_annotation = anotacion_lateral,
  show_column_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 8),
  column_names_gp = grid::gpar(fontsize = 10)
)
dev.off()

# Memory CD4+ T cells fin ------------------------------------------------------------


# CD8+ NKT-like cells inicia --------------------------------------------------------------
pseudobulk.CD8NK <- AggregateExpression(
  object = pbmc.anotated[, pbmc.anotated$celltype3%in%"CD8+ NKT-like cells"],
  group.by = c("orig.ident", "celltype3"),
  assays = "RNA",
  return.seurat = FALSE
)

matriz.pseudo.CD8NK <- pseudobulk.CD8NK$RNA

genes.CD8NK <- mk.T3.celltype.sig$"CD8+ NKT-like cells"$gene

muestras.T3 <- grep("003", colnames(matriz.pseudo.CD8NK), value = TRUE) 
matriz.T3.CD8NK <- matriz.pseudo.CD8NK[genes.CD8NK, muestras.T3]

# Normalización matriz T3
matriz.log.T3.CD8NK <- log2(matriz.T3.CD8NK + 1)
matriz.escalada.T3.CD8NK <- t(scale(t(matriz.log.T3.CD8NK)))

colores <- circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
colores.anot.sup <- list(
  ORR_1 = c("Respondedor" = "goldenrod1", "No-respondedor" = "lightskyblue4")
)
colores.anot.lat <- list(
  foldFC = c("UP" = "#76EE00", "DOWN" = "#A3123A")
)

# preparación anotaciones en gráfico
anotacion_superior <- ComplexHeatmap::HeatmapAnnotation(
  ORR_1 = unique(pbmc.anotated@meta.data[pbmc.anotated$Time%in%"T3", c("orig.ident", "ORR_1")])[, 2],
  col = colores.anot.sup
)
anotacion_lateral <- ComplexHeatmap::rowAnnotation(
  foldFC = ifelse(mk.T3.celltype.sig$"CD8+ NKT-like cells"$avg_log2FC>1.5, "UP", "DOWN"),
  col = colores.anot.lat
)

png(filename = file.path(results.dir, paste0("Heatmap-T3-CD8NK-12-", exp, ".png")),
    width = 10, 
    height = 13, 
    units = "in", 
    res = 300,
    bg = "white")
ComplexHeatmap::Heatmap(
  matriz.escalada.T3.CD8NK, 
  name = "Z-score", 
  col = colores,
  cluster_rows = TRUE,
  cluster_columns = T,
  show_row_names = TRUE,
  top_annotation = anotacion_superior,
  left_annotation = anotacion_lateral,
  show_column_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 8),
  column_names_gp = grid::gpar(fontsize = 10)
)
dev.off()

# CD8+ NKT-like cells fin ------------------------------------------------------------

# Myeloid Dendritic cells inicia --------------------------------------------------------------
pseudobulk.MyeloidD <- AggregateExpression(
  object = pbmc.anotated[, pbmc.anotated$celltype3%in%"Myeloid Dendritic cells"],
  group.by = c("orig.ident", "celltype3"),
  assays = "RNA",
  return.seurat = FALSE
)

matriz.pseudo.MyeloidD <- pseudobulk.MyeloidD$RNA

genes.MyeloidD <- mk.T3.celltype.sig$"Myeloid Dendritic cells"$gene

muestras.T3 <- grep("003", colnames(matriz.pseudo.MyeloidD), value = TRUE) 
matriz.T3.MyeloidD <- matriz.pseudo.MyeloidD[genes.MyeloidD, muestras.T3]

# Normalización matriz T3
matriz.log.T3.MyeloidD <- log2(matriz.T3.MyeloidD + 1)
matriz.escalada.T3.MyeloidD <- t(scale(t(matriz.log.T3.MyeloidD)))

colores <- circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
colores.anot.sup <- list(
  ORR_1 = c("Respondedor" = "goldenrod1", "No-respondedor" = "lightskyblue4")
)
colores.anot.lat <- list(
  foldFC = c("UP" = "#76EE00", "DOWN" = "#A3123A")
)

# preparación anotaciones en gráfico
anotacion_superior <- ComplexHeatmap::HeatmapAnnotation(
  ORR_1 = unique(pbmc.anotated@meta.data[pbmc.anotated$Time%in%"T3", c("orig.ident", "ORR_1")])[, 2],
  col = colores.anot.sup
)
anotacion_lateral <- ComplexHeatmap::rowAnnotation(
  foldFC = ifelse(mk.T3.celltype.sig$"Myeloid Dendritic cells"$avg_log2FC>1.5, "UP", "DOWN"),
  col = colores.anot.lat
)

png(filename = file.path(results.dir, paste0("Heatmap-T3-MyeloidD-12-", exp, ".png")),
    width = 10, 
    height = 13, 
    units = "in", 
    res = 300,
    bg = "white")
ComplexHeatmap::Heatmap(
  matriz.escalada.T3.MyeloidD, 
  name = "Z-score", 
  col = colores,
  cluster_rows = TRUE,
  cluster_columns = T,
  show_row_names = TRUE,
  top_annotation = anotacion_superior,
  left_annotation = anotacion_lateral,
  show_column_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 8),
  column_names_gp = grid::gpar(fontsize = 10)
)
dev.off()

# Myeloid Dendritic cells fin ------------------------------------------------------------

















#preparado datos para visualización (genera una matriz específica para HeatMap)
# calcula la media y la varianza de los genes y los escala (centrándolos en cero).
pbmc.anotated <- ScaleData(pbmc.anotated, assay = "RNA",
                           features = unique(c(rownames(markers.T1.fil), 
                                               rownames(markers.T3.fil), 
                                               mk.T1.celltype.fil$gene, #esto hace falta??
                                               mk.T3.celltype.fil$gene
                           )
                           )
)
pbmc.anotated <- ScaleData(pbmc.anotated, assay = "RNA",
                           features = unique(c(df_total_T1$gene, 
                                               df_total_T3$gene)
                                             )
                           )

# library(Seurat)
# library(tidyverse)
# library(ComplexHeatmap)
# library(circlize)


# filtrar pbmc.anotated por tipo cel

#aggregate de ese tipo cel

pseudobulk <- AggregateExpression(
  object = pbmc.anotated,
  group.by = c("orig.ident", "celltype3"),
  assays = "RNA",
  return.seurat = FALSE
)
matriz.pseudo <- pseudobulk$RNA

#

# Creación matriz T1 PPBP
genes.Neutrophils <- matriz.pseudo[]
muestras.T1 <- grep("001", colnames(matriz.pseudo), value = TRUE) 
matriz.T1.PPBP <- matriz.pseudo[genes.Neutrophils, muestras.T1]

# Normalización matriz T3
matriz.log.T1.PPBP <- log2(matriz.T1.PPBP + 1)
matriz.escalada.T1.PPBP <- t(scale(t(matriz.log.T1.PPBP)))

# #preparación colores
# colores <- circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
# colores.anot.sup <- list(
#   ORR_1 = c("Respondedor" = "goldenrod1", "No-respondedor" = "lightskyblue4")
# )
# colores.anot.lat <- list(
#   foldFC = c("UP" = "#76EE00", "DOWN" = "#A3123A")
# )

# preparación anotaciones en gráfico
anotacion_superior <- ComplexHeatmap::HeatmapAnnotation(
  ORR_1 = unique(pbmc.anotated@meta.data[pbmc.anotated$Time%in%"T1", c("orig.ident", "ORR_1")])[, 2],
  col = colores.anot.sup
)
anotacion_lateral <- ComplexHeatmap::rowAnnotation(
  foldFC = ifelse(markers.T3.10$avg_log2FC>1.5, "UP", "DOWN"),
  col = colores.anot.lat
)

# gráfico HeatMap
png(filename = file.path(results.dir, paste0("Heatmap-T3-10-CelltoCell-", exp, ".png")),
    width = 10, 
    height = 13, 
    units = "in", 
    res = 300,
    bg = "white")

ComplexHeatmap::Heatmap(
  matriz.escalada.T3, 
  name = "Z-score", 
  col = colores,
  cluster_rows = TRUE,
  cluster_columns = T,
  show_row_names = TRUE,
  top_annotation = anotacion_superior,
  left_annotation = anotacion_lateral,
  show_column_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 8),
  column_names_gp = grid::gpar(fontsize = 10)
)
dev.off()





# ScaleData requiere NormalizeData antes
pbmc.anotated <- ScaleData(pbmc.anotated, assay = "RNA", features = unique(c(rownames(markers.T1.fil), rownames(markers.T3.fil))))
DoHeatmap(pbmc.anotated[, pbmc.anotated$Time%in%"T1"], assay = "RNA", group.by = "ORR_1", features = rownames(markers.T1.fil))
DoHeatmap(pbmc.anotated[, pbmc.anotated$Time%in%"T3"], assay = "RNA", group.by = "ORR_1", features = rownames(markers.T3.fil))

genes_Y <- c("RPS4Y1", "ZFY", "DDX3Y", "USP9Y", "UTY", "TMSB4Y", "NLGN4Y", "KDM5D", "EIF1AY", "PRKY")
genes.T1.T3 <- setdiff(intersect(rownames(markers.T1.fil), rownames(markers.T3.fil)), genes_Y);genes.T1.T3

cbind(markers.T1.fil[genes.T1.T3, ], markers.T3.fil[genes.T1.T3, ])


VlnPlot(pbmc.anotated, features = "HSPA1A", group.by = "ORR_1", assay = "RNA")
VlnPlot(pbmc.anotated, features = "MTRNR2L8", group.by = "Response", assay = "RNA")
VlnPlot(pbmc.anotated, features = "CD109", group.by = "Response", assay = "RNA")

Seurat::RidgePlot(pbmc.anotated, features = c('TNFSF10', 'PRF1', 'GZMA', 'CD109'), group.by = c('celltype3'), assay = "RNA", stack = T, fill.by = 'ident')

pbmc.anotated@meta.data$celltype3_response <- paste0(pbmc.anotated$Response, "_", pbmc.anotated$celltype3)
Seurat::RidgePlot(pbmc.anotated[, pbmc.anotated$celltype3%in%c("Naive CD4+ T cells", "CD8+ NKT-like cells")], features = c('DNAJB1', 'PRF1', 'GZMA', 'MTRNR2L8'), group.by = c('celltype3_response'), assay = "RNA", stack = T, fill.by = 'ident')











#-------------------------------------------------------------------------------
# 13) clusterprofiler
#-------------------------------------------------------------------------------
# https://bioinformatics.ccr.cancer.gov/docs/btep-coding-club/CC2023/FunctionalEnrich_clusterProfiler/

# Instalar paquetes necesarios si no los tienes
library(clusterProfiler)  
library(org.Hs.eg.db)
library(tidyverse)
library(DOSE)
library(ReactomePA)
library(enrichplot)


# carga de datos
dexp.T1 <- read_excel(here("resultados", "2026-07-23exp41-ExprDif-sctype-", "markers-T1-CelltoCell.xlsx"))

# enrichGO
#-------------------------------------------------------------------------------
#creación columna
colnames(dexp.T1)[1]<-"Ensembl"

#creación de lista de genes
# Extract all significant results for ORA
sigDEGs.T1 <- dplyr::filter(dexp.T1, p_val_adj < 0.05)
# limiting results by log2FoldChange; may want to use log2FoldChange<0
sig_down.T1<- dplyr::filter(dexp.T1, p_val_adj < 0.05 & avg_log2FC < -1)
# limiting results by log2FoldChange; may want to use log2FoldChange>0
sig_up.T1<- dplyr::filter(dexp.T1, p_val_adj < 0.05 & avg_log2FC > 1)

# Rank results for GSEA; put in decreasing order.
GSEA_data<-dexp.T1 %>% filter(!is.na(p_val_adj)) %>%
  arrange(desc(avg_log2FC)) %>% 
  # create a named vector with log fold changes
  pull(avg_log2FC,name=gene)

#get keytype info
keytypes(org.Hs.eg.db) 

# #need entrez IDs?
ids.T1<-bitr(sigDEGs.T1$gene, fromType="SYMBOL",
          toType="ENTREZID",
          OrgDb="org.Hs.eg.db") #NA values drop by default

#Bucle para cada ontología
ontologias <- c("CC", "BP", "MF")
nombres_ont <- c("Celullar Component", "Biological Process", "Molecular Function")

# Bucle para recorrer cada ontología
for (i in seq_along(ontologias)) {
  
  ont_actual <- ontologias[i]
  nombre_actual <- nombres_ont[i]
  
  # 1. Análisis de enriquecimiento GO
  ego_obj <- enrichGO(
    gene      = sig_up.T1$gene,
    OrgDb     = org.Hs.eg.db,
    keyType   = "SYMBOL",
    ont       = ont_actual
    # universe = dexp$gene
  )
  
  # 2. Guardar la gráfica en PNG
  png(
    filename = file.path(results.dir, paste0("enrichGO-", ont_actual, "-T1-CelltoCell-", exp, ".png")),
    width    = 10,  
    height   = 13,  
    units    = "in",  
    res      = 300,
    bg       = "white"
  )
  
  # 3. Generar y mostrar el dotplot (comprobando si hay resultados para evitar errores gráficos)
  p <- dotplot(ego_obj, showCategory = 20, font.size = 10, label_format = 70) +
    scale_size_continuous(range = c(1, 7)) +
    theme_minimal() +
    ggtitle(paste("GO Enrichment of up-regulated genes -", nombre_actual))
  
  print(p)
  
  # Cerrar el dispositivo gráfico
  dev.off()
}






dexp.T3 <- read_excel(here("resultados", "2026-07-23exp41-ExprDif-sctype-", "markers-T3-CelltoCell.xlsx"))
#creación columna
colnames(dexp.T3)[1]<-"Ensembl"

#creación de lista de genes
# Extract all significant results for ORA
sigDEGs.T3 <- dplyr::filter(dexp.T3, p_val_adj < 0.05)
# limiting results by log2FoldChange; may want to use log2FoldChange<0
sig_down.T3 <- dplyr::filter(dexp.T3, p_val_adj < 0.05 & avg_log2FC < -1)
# limiting results by log2FoldChange; may want to use log2FoldChange>0
sig_up.T3 <- dplyr::filter(dexp.T3, p_val_adj < 0.05 & avg_log2FC > 1)

# Rank results for GSEA; put in decreasing order.
GSEA_data<-dexp.T3 %>% filter(!is.na(p_val_adj)) %>%
  arrange(desc(avg_log2FC)) %>% 
  # create a named vector with log fold changes
  pull(avg_log2FC,name=gene)

#get keytype info
keytypes(org.Hs.eg.db) 

# #need entrez IDs?
ids.T3<-bitr(sigDEGs.T3$gene, fromType="SYMBOL",
          toType="ENTREZID",
          OrgDb="org.Hs.eg.db") #NA values drop by default

#Bucle para cada ontología
ontologias <- c("CC", "BP", "MF")
nombres_ont <- c("Celullar Component", "Biological Process", "Molecular Function")

# Bucle para recorrer cada ontología
for (i in seq_along(ontologias)) {
  
  ont_actual <- ontologias[i]
  nombre_actual <- nombres_ont[i]
  
  # 1. Análisis de enriquecimiento GO
  ego_obj <- enrichGO(
    gene      = sig_up.T3$gene,
    OrgDb     = org.Hs.eg.db,
    keyType   = "SYMBOL",
    ont       = ont_actual
    # universe = dexp$gene
  )
  
  # 2. Guardar la gráfica en PNG
  png(
    filename = file.path(results.dir, paste0("enrichGO-", ont_actual, "-T3-CelltoCell-", exp, ".png")),
    width    = 10,  
    height   = 13,  
    units    = "in",  
    res      = 300,
    bg       = "white"
  )
  
  # 3. Generar y mostrar el dotplot (comprobando si hay resultados para evitar errores gráficos)
  p <- dotplot(ego_obj, showCategory = 20, font.size = 10, label_format = 70) +
    scale_size_continuous(range = c(1, 7)) +
    theme_minimal() +
    ggtitle(paste("GO Enrichment of up-regulated genes -", nombre_actual))
  
  print(p)
  
  # Cerrar el dispositivo gráfico
  dev.off()
}

# enrichKEGG
#-------------------------------------------------------------------------------
ekg.T1 <- enrichKEGG(gene = ids.T1$ENTREZID,
                  organism = 'hsa',   # 'hsa' para humano, 'mmu' para ratón
                  pvalueCutoff = 0.05)

# Opcional: Si los IDs dados por enrichKEGG necesitan mapeo de símbolos legible
# analisis_kegg <- setReadable(analisis_kegg, OrgDb = org.Hs.eg.db, keyType="ENTREZID")

png(
  filename = file.path(results.dir, paste0("enrichKEGG-T1-CelltoCell-", exp, ".png")),
  width    = 10,  
  height   = 13,  
  units    = "in",  
  res      = 300,
  bg       = "white"
)
dotplot(ekg.T1, showCategory = 10) + ggtitle("Enriquecimiento de Rutas KEGG - T1")
dev.off()


ekg.T3 <- enrichKEGG(gene = ids.T3$ENTREZID,
                  organism = 'hsa',   # 'hsa' para humano, 'mmu' para ratón
                  pvalueCutoff = 0.05)
png(
  filename = file.path(results.dir, paste0("enrichKEGG-T3-CelltoCell-", exp, ".png")),
  width    = 10,  
  height   = 13,  
  units    = "in",  
  res      = 300,
  bg       = "white"
)
dotplot(ekg.T3, showCategory = 10) + ggtitle("Enriquecimiento de Rutas KEGG")
dev.off()


##
# Células B de memoria en T1

dexp.T1.BCellsMemory <- read_excel(here("resultados", "2026-08-13-exp43-", "Genes-DE-CelBMemoria-T1.xlsx"))
#creación columna
colnames(dexp.T1.BCellsMemory)[1]<-"Ensembl"

#creación de lista de genes
# Extract all significant results for ORA
sigDEGs.T1.BCellsMemory <- dplyr::filter(dexp.T1.BCellsMemory, p_val_adj < 0.05)
# limiting results by log2FoldChange; may want to use log2FoldChange<0
sig_down.T1.BCellsMemory <- dplyr::filter(dexp.T1.BCellsMemory, p_val_adj < 0.05 & avg_log2FC < -1)
# limiting results by log2FoldChange; may want to use log2FoldChange>0
sig_up.T1.BCellsMemory <- dplyr::filter(dexp.T1.BCellsMemory, p_val_adj < 0.05 & avg_log2FC > 1)

# Rank results for GSEA; put in decreasing order.
GSEA_data<-dexp.T1.BCellsMemory %>% filter(!is.na(p_val_adj)) %>%
  arrange(desc(avg_log2FC)) %>% 
  # create a named vector with log fold changes
  pull(avg_log2FC,name=gene)

#get keytype info
keytypes(org.Hs.eg.db) 

# #need entrez IDs?
ids.T1.BCellsMemory<-bitr(sigDEGs.T1.BCellsMemory$gene, fromType="SYMBOL",
             toType="ENTREZID",
             OrgDb="org.Hs.eg.db") #NA values drop by default




# KEG -----------------
ekg.T1.BCellsMemory <- enrichKEGG(gene = ids.T1.BCellsMemory$ENTREZID,
                     organism = 'hsa',   # 'hsa' para humano, 'mmu' para ratón
                     pvalueCutoff = 0.05)

# Opcional: Si los IDs dados por enrichKEGG necesitan mapeo de símbolos legible
# analisis_kegg <- setReadable(analisis_kegg, OrgDb = org.Hs.eg.db, keyType="ENTREZID")

png(
  filename = file.path(results.dir, paste0("enrichKEGG-T1-BCellMemory-", exp, ".png")),
  width    = 10,  
  height   = 13,  
  units    = "in",  
  res      = 800,
  bg       = "white"
)
dotplot(ekg.T1.BCellsMemory, showCategory = 10) + ggtitle("Celulas B memoria - T1")
dev.off()
# enrichGO------------------------
#Bucle para cada ontología
ontologias <- c("CC", "BP", "MF")
nombres_ont <- c("Celullar Component", "Biological Process", "Molecular Function")

# Bucle para recorrer cada ontología
for (i in seq_along(ontologias)) {
  
  ont_actual <- ontologias[i]
  nombre_actual <- nombres_ont[i]
  
  # 1. Análisis de enriquecimiento GO
  ego_obj <- enrichGO(
    gene      = sig_up.T1.BCellsMemory$gene,
    OrgDb     = org.Hs.eg.db,
    keyType   = "SYMBOL",
    ont       = ont_actual
    # universe = dexp$gene
  )
  
  # 2. Guardar la gráfica en PNG
  png(
    filename = file.path(results.dir, paste0("enrichGO-", ont_actual, "-T1-BCellMemory-", exp, ".png")),
    width    = 10,  
    height   = 13,  
    units    = "in",  
    res      = 800,
    bg       = "white"
  )
  
  # 3. Generar y mostrar el dotplot (comprobando si hay resultados para evitar errores gráficos)
  p <- dotplot(ego_obj, showCategory = 20, font.size = 10, label_format = 70) +
    scale_size_continuous(range = c(1, 7)) +
    theme_minimal() +
    ggtitle(paste("Celulas B memoria - T1 -", nombre_actual))
  
  print(p)
  
  # Cerrar el dispositivo gráfico
  dev.off()
}







# Cargar librerías
library(clusterProfiler)
library(org.Hs.eg.db) # Cambiar a org.Mm.eg.db si trabajas con ratón
library(ggplot2)

# Ejemplo de tu lista de genes (símbolos)
genes.T1 <- subset(df_total_T1, )
  
genes.T3 <- readLines("genes-DE-T3-11-Pseudobulk.txt")

# 1. Convertir Símbolos a Entrez IDs
genes_entrez <- bitr(genes.T1, 
                     fromType = "SYMBOL", 
                     toType = "ENTREZID", 
                     OrgDb = org.Hs.eg.db)

# Extraer solo el vector de IDs Entrez válidos
lista_ids <- genes_entrez$ENTREZID

##
# Ejecutar el análisis GO
analisis_go <- enrichGO(gene = lista_ids,
                        OrgDb = org.Hs.eg.db,
                        keyType = "ENTREZID",
                        ont = "BP",         # Opciones: "BP", "MF", "CC", o "ALL"
                        pAdjustMethod = "BH",
                        pvalueCutoff = 0.05,
                        qvalueCutoff = 0.05)

# Visualizar resultados básicos (Dotplot)

png(filename = here("resultados", "2026-07-23-exp41-ExprDif-sctype-", "Dotplot-enrchBP-T1-exp41.png"),
    width = 16, 
    height = 11, 
    units = "in", 
    res = 300,
    bg = "white")
dotplot(analisis_go, showCategory = 10) + ggtitle("Enriquecimiento GO (Biological Process)")
dev.off()
##
# Ejecutar el análisis KEGG
analisis_kegg <- enrichKEGG(gene = lista_ids,
                            organism = 'hsa',   # 'hsa' para humano, 'mmu' para ratón
                            pvalueCutoff = 0.05)

# Opcional: Si los IDs dados por enrichKEGG necesitan mapeo de símbolos legible
# analisis_kegg <- setReadable(analisis_kegg, OrgDb = org.Hs.eg.db, keyType="ENTREZID")

# Visualizar resultados básicos (Dotplot)
dotplot(analisis_kegg, showCategory = 10) + ggtitle("Enriquecimiento de Rutas KEGG")

























