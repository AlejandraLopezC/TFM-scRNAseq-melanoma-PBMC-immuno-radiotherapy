# TFM
#===============================================================================
# BLOQUE 1 - PREPROCESAMIENTO
#===============================================================================
# CONTENIDO
# 1) CREAR OBJETO SEURAT
# 2) FILTROS
# 3) NORMALIZACIÓN   
# 4) REDUCCIÓN DE LA DIMENSIONALIDAD
#   4.1) PCA
#   4.2) ELIMINAR EFECTO BATCH
#===============================================================================
# # Entrada: datos-raw
# Salida: objeto preprocesado (objeto-seurat-harm-before-resolution-exp18.rds)
#===============================================================================
# INFORMACIÓN
# Protocolo Seurat Satijalab
# Normalization: SCT transform
# Un único objeto con diferentes capas (layers) or muestra
# Remove Doublets: scDblFinder 
# Correct Batch: Harmony()
#-----------------------------------------------

# LIBRERÍAS
#-------------------------------------------------------------------------------
library(here)
library(dplyr)
library(Seurat)
library(ggplot2)
library(readxl)
library(harmony) 
library(Matrix)
library(SingleCellExperiment)
library(scDblFinder)
library(BiocParallel)

# CREACIÓN DE CARPETA RESULTADOS Y ARCHIVO LOG
#-------------------------------------------------------------------------------
#rm(list = ls())
# rm(list = setdiff(ls(), c("exp.hoy", "exp", "dir", "runlog", "results.dir")))

exp <- "exp18" 
fecha <- "2026-05-18"
exp.hoy <- paste0(fecha, "-", exp, r"(-all-SCT-layers\)")  

# here() para construir la ruta relativa desde la raíz del proyecto
results.dir <- here("resultados", exp.hoy) 
dir.create(results.dir, recursive = TRUE, showWarnings = FALSE)
runlog <- file.path(results.dir, paste0("runlog-", exp, ".txt")) 
file.create(runlog)

#-------------------------------------------------------------------------------
# 1) CREAR OBJETO SEURAT
#-------------------------------------------------------------------------------
# Extración del metadata
excel.metadata <- as.data.frame(read_excel(here("datos-raw", "BBDD-scRNAseq.xlsx")))
# Seleccion filas de interés
allsamples <- excel.metadata[c(-7,-12,-16,-17), 1] #filas que no quiero(dame el resto) ,de la co1 1
write.table(allsamples, "ID-allsamples.txt", row.names = FALSE, col.names = FALSE, quote = FALSE)
  # quote=FALSE evita que escriba con comillas

# guardado del path en una variable
data.path <- here("datos-raw", "All_filtered_matrix)")


# Read10X() - cargar y leer datos de expresión 
data.list <- lapply(allsamples, function(s) {
  path <- file.path(data.path, s) #pega el ID al final de la ruta base (data.path) creando así la ruta específica a los datos de la muestra concreta
  message("Cargando muestra: ", s)
  return(Read10X(path)) #aplica la función Read10X al path que acaba de crear
})
# actualizar los nombres
names(data.list) <- allsamples

# CreateSeuratObject() - crear un objeto para cada muestra
obj.list <- lapply(names(data.list), function(s){
  message("Creando objeto muestra: ",s)
  return(CreateSeuratObject(counts = data.list[[s]], project = s))
})
names(obj.list) <- names(data.list)

# 1.1) Combinar matrices ab
#-------------------------------------------------------------------------------
# 1.Extraer objetos
obj.160_001a = obj.list$SC160ABS_001a
obj.160_001b = obj.list$SC160ABS_001b
obj.169_003a = obj.list$SC169ABS_003a
obj.169_003b = obj.list$SC169ABS_003b

# 2.Extraer matrices  
m.160_001a = obj.160_001a@assays$RNA$counts
m.160_001b = obj.160_001b@assays$RNA$counts
m.169_003a = obj.169_003a@assays$RNA$counts
m.169_003b = obj.169_003b@assays$RNA$counts

# Guardao objetos
saveRDS(obj.160_001a, file = file.path(results.dir, paste0("obj.160_001a-", exp,".rds")))
saveRDS(obj.160_001b, file = file.path(results.dir, paste0("obj.160_001b-", exp,".rds")))
saveRDS(obj.169_003a, file = file.path(results.dir, paste0("obj.169_003a-", exp,".rds")))
saveRDS(obj.169_003b, file = file.path(results.dir, paste0("obj.169_003b-", exp,".rds")))
  # están en el exp15
#---------------------------
# para SC160_001 - juntar ab
#---------------------------
# Extraer las matrices de counts 
m.160_001a <- obj.160_001a@assays$RNA$counts
m.160_001b <- obj.160_001b@assays$RNA$counts

# Identificar genes
genes_a <- rownames(m.160_001a)
genes_b <- rownames(m.160_001b)
todos_los_genes <- union(genes_a, genes_b)
genes_faltantes <- setdiff(genes_a,genes_b) 

length(intersect(genes_a, genes_b)) #[1] 36601
length(genes_a) #[1] 36601
length(genes_b) #[1] 36601
length(todos_los_genes) #[1] 36601
length(genes_faltantes) #[1] 0
  # tienen el mismo número de genes

# Identificación células (barcodes)
barcodes_160a <- colnames(m.160_001a)
barcodes_160b <- colnames(m.160_001b)
todas_las_celulas <- union(barcodes_160a, barcodes_160b)
comunes <- intersect(barcodes_160a, barcodes_160b)
solo_en_b <- setdiff(barcodes_160b, barcodes_160a)
solo_en_a <- setdiff(barcodes_160a, barcodes_160b)

length(todas_las_celulas) # [1] 11038
length(comunes) # [1] 10367
length(solo_en_b) # [1] 1
length(solo_en_a) #[1] 670

  # como solo hay una célula distinta, la vamos a obviar
  # nos quedamos con la estructura de la matriz a

# Crear matriz combinada (sumar UMIs a las células que ya existen en A)
m.160_001 <- m.160_001a[, comunes] + m.160_001b[, comunes]


#comprobar si son distintas
identical(m.160_001,m.160_001a) #[1] FALSE

dim(m.160_001a) #[1] 36601 11037
dim(m.160_001) #[1] 36601 10367


# Concatenar las células nuevas de B al final de la matriz A
#matriz_final <- cbind(m.160_001a, m.160_001b[, solo_en_b])
#como es solo 1 célula, la obviamos

# Crear el nuevo objeto Seurat
obj.160_001 <- obj.160_001a #creo una copia para guardar el combined

obj.160_001@assays$RNA$counts <- m.160_001
#Aviso: Different cells in new layer data than already exists for counts

identical(obj.160_001@assays$RNA$counts, obj.160_001a@assays$RNA$counts)
# [1] FALSE

saveRDS(obj.160_001, file = file.path(results.dir, paste0("obj.160_001-combined-", exp,".rds")))

#---------------------
# para SC169_003 ab
#---------------------
# 1. Extraer las matrices de counts 
m.169_003a <- obj.169_003a@assays$RNA$counts
m.169_003b <- obj.169_003b@assays$RNA$counts

# Identificar genes (features)
genes_a_169 <- rownames(m.169_003a)
genes_b_169 <- rownames(m.169_003b)
todos_los_genes_169 <- union(genes_a_169, genes_b_169)
genes_faltantes_169 <- setdiff(genes_a_169, genes_b_169) 

length(intersect(genes_a_169, genes_b_169)) #[1] 36601
length(genes_a_169) #[1] 36601
length(genes_b_169) #[1] 36601
length(todos_los_genes_169) #[1] 36601
length(genes_faltantes_169) #[1] 0
#los genes son los mismos 

# 2. Identificar barcodes (células)
barcodes_169a <- colnames(m.169_003a)
barcodes_169b <- colnames(m.169_003b)
todas_las_celulas <- union(barcodes_169a, barcodes_169b)
comunes <- intersect(barcodes_169a, barcodes_169b)
solo_en_b <- setdiff(barcodes_169b, barcodes_169a)
solo_en_a <- setdiff(barcodes_169a, barcodes_169b)

length(todas_las_celulas ) # [1] 4807
length(comunes) # [1] 4723
length(solo_en_b) # [1] 3
length(solo_en_a) #[1] 81

#como solo hay 3 células distintas en b, las vamos a obviar
#nos quedamos con la estructura de la matriz a

# 3. Sumar UMIs a las células que ya existen en A (crear matriz combinada)
m.169_003 <- m.169_003a[, comunes] + m.169_003b[, comunes]
# estoy sumando conteos, lo estamos exagerando no??

#comprobar si son distintas
identical(m.169_003,m.169_003a) #[1] FALSE

dim(m.169_003a) #[1] 36601  4804
dim(m.169_003) #[1] 36601  4804


# 4. Concatenar las células nuevas de B al final de la matriz A
#matriz_final <- cbind(m.160_001a, m.160_001b[, solo_en_b])
#como es solo 1 célula, la obviamos

# 5. Crear el nuevo objeto Seurat
# Al ser los mismos genes, no hay pérdida de información
obj.169_003 <- obj.169_003a #creo una copia para guardar el combined

obj.169_003@assays$RNA$counts <- m.169_003
#Aviso: Different cells in new layer data than already exists for counts

identical(obj.169_003@assays$RNA$counts, obj.169_003a@assays$RNA$counts)
# [1] FALSE

saveRDS(obj.169_003, file = file.path(results.dir, paste0("obj.169_003-combined-", exp,".rds")))


# 1.2) Actualizar la lista
#-------------------------------------------------------------------------------
obj.list$SC160ABS_001a
obj.list$SC160ABS_001b
obj.list$SC169ABS_003a
obj.list$SC169ABS_003b

length(obj.list) #[1] 16
names(obj.list)
#añado los objetos nuevos
obj.list[["SC160ABS_001"]] <-obj.160_001
obj.list[["SC169ABS_003"]] <- obj.169_003
length(obj.list) #[1] 18
names(obj.list)

#elimino los objetos antiguos ab
obj.list$SC160ABS_001a <- NULL
obj.list$SC160ABS_001b <- NULL
obj.list$SC169ABS_003a <- NULL
obj.list$SC169ABS_003b <- NULL
length(obj.list) #[1] 14

#-------------------------------------------------------------------------------
# 2) OBJETO UNICO (merge)
#------------------------
#actualizar allsamples
allsamples.clean <- names(obj.list)

# Seurat v5 mantiene las capas (layers) de conteos separadas por defecto 
pbmc <- merge(
  x = obj.list[[1]], 
  y = obj.list[2:length(obj.list)], 
  add.cell.ids = allsamples.clean
)
# Verificación del objeto resultante
pbmc
# Añadir %mitocondrial
pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = "^MT-")
# The [[ operator can add columns to object metadata. This is a great place to stash QC stats

# Show QC metrics for the first 5 cells
head(pbmc@meta.data, 5)
#Add METADATA excel
indices <- match(pbmc$orig.ident, excel.metadata$ID)
columnas_interes <- colnames(excel.metadata)[2:ncol(excel.metadata)]
for(col in columnas_interes) {
  pbmc[[col]] <- excel.metadata[indices, col]
}
head(pbmc@meta.data, 5)



# OBJETO LISTO PARA EMPEZAR A TRABAJAR
#-------------------------------------------------------------------------------
saveRDS(pbmc, file = file.path(results.dir, paste0("objeto-seurat-readytowork-", exp,".rds")))
#exp18


#-------------------------------------------------------------------------------
# 2) FILTROS
#-------------------------------------------------------------------------------
# Visualización previa
#---------------------
vlnplot <- VlnPlot(pbmc, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
ggsave(filename = file.path(results.dir, paste0("Vlnplot-puntos-", exp,".jpg")), 
       plot = vlnplot, 
       width = 16, 
       height = 6, 
       dpi = 500, 
       units = "in")
vlnplot_pt_null <- VlnPlot(pbmc, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),pt.size = 0, ncol = 3)
ggsave(filename = file.path(results.dir, paste0("vlnplot-SINpuntos-", exp,".png")), 
       plot = vlnplot_pt_null, 
       width = 16, 
       height = 6, 
       dpi = 500, 
       units = "in")


# UMI COUNTS < 500 & %MT<25 & n_feature >200
#-------------------------------------------------------------------------------
na = ncol(pbmc) #cells before  
pbmc.flt <- subset(pbmc, subset = nFeature_RNA > 200 & nCount_RNA < 30000 & percent.mt < 25)
nb = ncol(pbmc.flt) #cells afer 
cat("Se han eliminado:", na - nb, "células") # Se han eliminado: 5087 células
#------------------------
# 4.2) REMOVE DOUBLETS
#------------------------
pbmc.flt.join <- JoinLayers(pbmc.flt)

counts_matrix <- pbmc.flt.join[["RNA"]]$counts

sample_ids <- as.character(pbmc.flt.join$orig.ident)

bp_param <- SnowParam(workers = 10, type = "SOCK")
pbmc.rdb <- scDblFinder( #TARDA
  sce = counts_matrix, 
  samples = sample_ids, #al indicarle esto las analiza como separadas aunque esten en la misma matriz
  clusters = FALSE, 
  BPPARAM = bp_param# MulticoreParam(10) es para Linux
)

# Incorporar los resultados en el objeto 
pbmc.flt$scDblFinder.score <- pbmc.rdb$scDblFinder.score
pbmc.flt$scDblFinder.class <- pbmc.rdb$scDblFinder.class

n1 = ncol(pbmc.flt) #before
pbmc.subset <- subset(pbmc.flt, scDblFinder.class == "singlet")
n2= ncol(pbmc.subset) #after
cat("Se han eliminado:", n1 - n2, "dobletes") #Se han eliminado: 5941 dobletes

# save the object for future analysis 
saveRDS(pbmc.subset, file = file.path(results.dir, paste0("objeto-seurat-subset-", exp,".rds")))
#exp18

# Visualización posterior 
#--------------------------------------------------
vlnplot2 <- VlnPlot(pbmc.subset, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
ggsave(filename = file.path(results.dir, paste0("Vlnplot2-puntos-", exp,".jpg")), 
       plot = vlnplot2, 
       width = 16, 
       height = 6, 
       dpi = 800, 
       units = "in")
vlnplot_pt_null2 <- VlnPlot(pbmc.subset, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),pt.size = 0, ncol = 3)
ggsave(filename = file.path(results.dir, paste0("vlnplot2-SINpuntos-", exp,".png")), 
       plot = vlnplot_pt_null2, 
       width = 16, 
       height = 6, 
       dpi = 800, 
       units = "in")

#-------------------------------------------------------------------------------
# 3) NORMALIZACIÓN SCTRANSFORM  
#------------------------------
system.time({
  # run sctransform 
  #(necestio más ram => amplio y luego vuelvo a como estaba)
    # 1.Guardar configuración actual y subir a 2 GB (2.0 * 1e9 bytes)
  oopts <- options(future.globals.maxSize = 2.0 * 1e9) 
  
    # 2. Ejecutar el comando de Seurat (tarda)
  pbmc.subset.sct <- SCTransform(pbmc.subset, vars.to.regress = "percent.mt", verbose = FALSE,
  )
    # 3. Restaurar el límite original al terminar
  options(oopts)
})

# Guardado del objeto
saveRDS(pbmc.subset.sct, file = file.path(results.dir, paste0("objeto-seurat-subset-sct-", exp,".rds")))
  #exp18

#-------------------------------------------------------------------------------
# 4) REDUCCIÓN DE LA DIMENSIONALIDAD
#-----------------------------------
# 4.1) PCA
#------------
pbmc <- RunPCA(pbmc.subset.sct, verbose = FALSE) #it takes a little bit of time

# plot_nFeature <- FeaturePlot(pbmc, features = "nFeature_RNA", reduction = "pca")
# plot_nCount   <- FeaturePlot(pbmc, features = "nCount_RNA", reduction = "pca")
# plot_mt       <- FeaturePlot(pbmc, features = "percent.mt", reduction = "pca")

# # Gráficos PCA coloreados por metadata
# cols.metadata<- c("orig.ident", "ORR_1", "Batch")
# for (meta in cols.metadata) { 
#   DimplotPCA <- DimPlot(pbmc, label = TRUE, reduction = "pca", group.by = meta) + 
#     ggtitle(paste("PCA-", meta))
#   file_name <- paste0("DimplotPCA-", meta,"-", exp,".png")
#   ggsave(filename = file.path(results.dir, file_name), 
#          plot = DimplotPCA, 
#          width = 8, 
#          height = 6, 
#          dpi = 300, 
#          units = "in")
# }


# Elbow plot
Elbow <- ElbowPlot(pbmc) +  theme_classic() 
#defautl: reduction="pca", plot_type = "stdev"
ggsave(filename = file.path(results.dir, paste0("Elbow-",exp,".png")), 
       plot = Elbow, 
       width = 5, 
       height = 5, 
       dpi = 800, 
       units = "in")

dimHeat <- DimHeatmap(pbmc, dims = 1:15, cells = 500, balanced = TRUE)  +  theme_classic()
ggsave(filename = file.path(results.dir, paste0("Heatmap-Dims-PCA-",exp,".png")), 
       plot = dimHeat, 
       width = 8, 
       height = 10, 
       dpi = 800, 
       units = "in")

# Nos quedamos con 9 dimensiones
dim.pca <- 9

saveRDS(pbmc, file = file.path(results.dir, paste0("objeto-seurat-PCA-", exp,".rds")))
  #exp18

#-------------------------------------------------------------------------------
# 7.2) ELIMINACIÓN EFECTO BATCH
#------------------------------
# Gráfico antes
pbmc <- RunUMAP(pbmc,dims = 1:dim.pca, reduction = "pca", verbose = TRUE, reduction.name = "umapbefore")

DimplotUMAP <- DimPlot(
  pbmc, 
  reduction = "umapbefore",
  group.by = "Batch", 
  label = FALSE, 
  repel = TRUE, 
  pt.size = .1
) + ggtitle(paste("Antes"))

ggsave(filename="UMAP-antes.png", 
       plot = DimplotUMAP, 
       width = 12, 
       height = 8, 
       dpi = 800, 
       units = "in")

plotly::ggplotly(DimplotUMAP) #para gráfico interactivo

# eliminación del batch
pbmc.harm <- RunHarmony(pbmc,
                        group.by.vars = "Batch",
                        project.dim = TRUE,
                        reduction.save = "harmony",
                        plot_convergence = TRUE,
                        reduction.use = "pca",
                        nclust = 50,
                        max_iter = 10,
                        early_stop = T)


Reductions(pbmc.harm) 
harmony.embeddings <- Embeddings(pbmc.harm, reduction = "harmony")


# Gráfico después
pbmc.harm <- RunUMAP(pbmc.harm,dims = 1:dim.pca, reduction = "harmony", verbose = TRUE, reduction.name = "umapharmony")
DimplotUMAP.despues <- DimPlot(object = pbmc.harm, 
                               reduction = "umapharmony",
                               group.by = "Batch",
                               label = FALSE, 
                               repel = TRUE,
                               pt.size = .1) + ggtitle(paste("Después"))
ggsave(filename ="UMAP-despues.png", 
       plot = DimplotUMAP.despues, 
       width = 12, 
       height = 8, 
       dpi = 800, 
       units = "in") 

plotly::ggplotly(DimplotUMAP.despues) # grafico interactivo

# Representación por muestra y por tipo de respuesta
DimplotUMAP.muestra <- DimPlot(object = pbmc.harm, 
                               reduction = "umapharmony",
                               group.by = "orig.ident",
                               label = FALSE, 
                               repel = TRUE,
                               pt.size = .1)
DimplotUMAP.respuesta <- DimPlot(object = pbmc.harm, 
                               reduction = "umapharmony",
                               group.by = "ORR_1",
                               label = FALSE, 
                               repel = TRUE,
                               pt.size = .1)
ggsave(filename ="UMAP-muestra.png", 
       plot = DimplotUMAP.despues, 
       width = 12, 
       height = 8, 
       dpi = 800, 
       units = "in")
ggsave(filename ="UMAP-respuesta.png", 
       plot = DimplotUMAP.despues, 
       width = 12, 
       height = 8, 
       dpi = 800, 
       units = "in")

plotly::ggplotly(DimplotUMAP.muestra) # grafico interactivo


saveRDS(pbmc.harm, file = file.path(results.dir, paste0("objeto-seurat-harm-before-resolution-", exp,".rds")))
#exp18
