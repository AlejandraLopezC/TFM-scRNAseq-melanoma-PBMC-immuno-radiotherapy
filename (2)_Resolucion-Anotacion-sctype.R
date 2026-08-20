# TFM
#===============================================================================
# BLOQUE 2 - RESOLUCION Y ANOTACIÓN
#===============================================================================
# CONTENIDO
# 1) CLUSTERIZACIÓN Y ANOTACIÓN DEL OBJETO COMPLETO
# 2) RECLUSTERIZACIÓN Y ANOTACIÓN DEL SUBSET
# 3) ANOTACIÓN FINAL
#===============================================================================
# Entrada: objeto preprocesado (objeto-seurat-harm-before-resolution-exp18.rds)
# Salida: objeto anotado (objeto-seurat-Anotación-combinada-sinEritrocitos-exp32.rds)
#===============================================================================
# INFORMACIÓN
# Elección resolución 0.3 global y 0.2 subset
# Anotación: sctype 
 
# LIBRERÍAS
#-------------------------------------------------------------------------------
library(here)
library(dplyr)
library(ggplot2)      
library(HGNChelper)   
library(openxlsx) 
library(readxl)

# CREACIÓN DE CARPETA RESULTADOS Y ARCHIVO LOG
#-------------------------------------------------------------------------------
#rm(list = ls())
# rm(list = setdiff(ls(), c("exp.hoy", "exp", "dir", "runlog", "results.dir")))

exp <- "exp32" 
fecha <- "2026-06-26"
exp.hoy <- paste0(fecha, "-", exp, r"(-Resolution\)")
                  


# here() para construir la ruta relativa desde la raíz del proyecto
results.dir <- here("resultados", exp.hoy) 
dir.create(results.dir, recursive = TRUE, showWarnings = FALSE)
runlog <- file.path(results.dir, paste0("runlog-", exp, ".txt")) 
file.create(runlog)

#-------------------------------------------------------------------------------
# 1) CLUSTERIZACIÓN Y ANOTACIÓN DEL OBJETO COMPLETO
#--------------------------------------------------
# RESOLUCIÓN
#------------
dim.pca <- 9
#resolutions <- c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6,0.7,0.8)
#resolutions <- c(0.1, 0.2, 0.3)
resolutions <- c(0.3)
cols.metadata <- c("orig.ident", "ORR_1", "Batch", "seurat_clusters")

# FindNeighbors independientes de la resolución
pbmc <- FindNeighbors(pbmc.harm, reduction = "harmony", dims = 1:dim.pca, verbose = TRUE) 

saveRDS(pbmc, file = file.path(results.dir, paste0("objeto-seurat-UMAPharmony-", exp,".rds")))
#exp30


# Bucle principal para probar resoluciones
#finalmente nos quedamos con 0.3
for (res in resolutions) { 
  
  message(paste("--- Procesando resolución:", res, "---"))
  
  # Calcular clústeres para la resolución actual (actualiza 'seurat_clusters')
  pbmc <- FindClusters(pbmc, resolution = res, verbose = TRUE)
  
  # Pruebas gráficas 
  #----------------------------------
  # Guardar los UMAP plots
  for (meta in cols.metadata) { 
    
    # Generar el DimPlot
    DimplotUMAP <- DimPlot(
      pbmc, 
      reduction = "umapharmony",
      group.by = meta, 
      label = FALSE, 
      repel = TRUE, 
      pt.size = .05
    ) + 
      ggtitle(paste("DimPlot_harmony", meta, "(Res", res, ")-", exp))
    
    # Definir el nombre del archivo de forma dinámica
    file_name <- paste0("DimPlot_harmony-", meta, "-Res", res, "-", exp, ".png")
    
    # Guardar en la carpeta de resultados
    ggsave(filename = file.path(results.dir, file_name), 
           plot = DimplotUMAP, 
           width = 12, 
           height = 8, 
           dpi = 800, 
           units = "in")
  }
  
  message("Bucle finalizado con éxito - Gráficos guardados en: ", results.dir)
  
}

# ANOTACIÓN de todo el objeto 
#-----------------------------------
#librerías
# # Asegúrate de tener instalado openxlsx para leer la base de datos
# if (!requireNamespace("openxlsx", quietly = TRUE)) install.packages("openxlsx")
# if (!requireNamespace("HGNChelper", quietly = TRUE)) install.packages("HGNChelper")
lapply(c("dplyr","Seurat","HGNChelper","openxlsx"), library, character.only = T)

source("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/gene_sets_prepare.R"); 
source("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/sctype_score_.R")


# get cell-type-specific gene sets from our in-built database (DB)
gs_list <- gene_sets_prepare("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/ScTypeDB_short.xlsx", "Immune system") # e.g. Immune system, Liver, Pancreas, Kidney, Eye, Brain

# #In addition, provide a tissue type your data belongs to:
# # DB file
# db_ <- "https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/ScTypeDB_full.xlsx";
# tissue <- "Immune system" # e.g. Immune system,Pancreas,Liver,Eye,Kidney,Brain,Lung,Adrenal,Heart,Intestine,Muscle,Placenta,Spleen,Stomach,Thymus 
# # prepare gene sets
# gs_list <- gene_sets_prepare(db_, tissue)

# Extraer la matriz escalada de SCTransform de forma segura (compatible con v4 y v5)
scRNAseqData_scaled <- as.matrix(GetAssayData(pbmc, assay = "SCT", layer = "scale.data"))

# Ejecutar ScType directamente con esa matriz
es.max <- sctype_score( #evalua para cada celula la abundancia marcadores positivos y penaliza los negtivos
  scRNAseqData = scRNAseqData_scaled, 
  scaled = TRUE, #porque le hemos metido los datos normalizados
  gs = gs_list$gs_positive, 
  gs2 = gs_list$gs_negative
)
#resultado: es.max matriz: filas->tipos celulares posibles, columnas->mis células, contenido->score

# NOTE: scRNAseqData parameter should correspond to your input scRNA-seq matrix. For raw (unscaled) count matrix set scaled = FALSE
# When using Seurat, we use "RNA" slot with 'scale.data' by default. Please change "RNA" to "SCT" for sctransform-normalized data,
# or to "integrated" for joint dataset analysis. To apply sctype with unscaled data, use e.g. pbmc[["RNA"]]$counts or pbmc[["RNA"]]@counts, with scaled set to FALSE.


# asignación colores para cada tipo celular
paleta.cells <- c(
  "Neutrophils" = "#E7B5F5",
  "CD8+ NKT-like cells"  = "#F09574",
  "Naive CD4+ T cells"   = "#008698",
  "Memory CD4+ T cells"  = "#5CDCAE",
  "Memory B cells"  = "#BB253E",
  "Naive B cells" = "#26B300",
  "Myeloid Dendritic cells"= "#ED567D",
  "Classical Monocytes"  = "#00ACAC", 
  "Non-classical monocytes"  = "#F7A72B",
  "Platelets"   = "#AADB41",
  "Erythroid-like and erythroid precursor cells"  = "#F5191C"
)

# bucle para probar anotación según resolución
# finalmente se oeligió 0.3
for (res in resolutions) {
  
  message(paste("--- Anotando resolución:", res, "---------------"))
  
  # Construimos el nombre exacto de la columna a consultar
  columna_res <- paste0("SCT_snn_res.", res)
  
  # Mapeo dinámico usando la columna histórica 'columna_res'
  cL_resutls <- do.call("rbind", lapply(unique(pbmc@meta.data[[columna_res]]), function(cl){
    celulas_del_cluster <- rownames(pbmc@meta.data[pbmc@meta.data[[columna_res]] == cl, ])
    es.max.cl = sort(rowSums(es.max[ , celulas_del_cluster, drop = FALSE]), decreasing = !0)
    head(data.frame(cluster = cl, type = names(es.max.cl), scores = es.max.cl, ncells = length(celulas_del_cluster)), 10)
  }))
  
  # Nos quedamos con el tipo celular de score más alto
  sctype_scores <- cL_resutls %>% group_by(cluster) %>% top_n(n = 1, wt = scores)  
  
  # Filtro de confianza de ScType (Unknowns)
  sctype_scores$type[as.numeric(as.character(sctype_scores$scores)) < sctype_scores$ncells/4] <- "Unknown"
  
  # Crear un nombre de columna único en los metadatos para guardar esta clasificación concreta
  columna_clasificacion <- paste0("celltype1-R", res)
  pbmc@meta.data[[columna_clasificacion]] <- ""
  
  # Asignar las etiquetas célula a célula basándonos en la columna de resolución correspondiente
  for(j in unique(sctype_scores$cluster)){
    cl_type = sctype_scores[sctype_scores$cluster == j, ]; 
    células_target <- pbmc@meta.data[[columna_res]] == j
    pbmc@meta.data[[columna_clasificacion]][células_target] <- as.character(cl_type$type[1])
  }
  
  # 1. Forzamos a Seurat a activar la estructura de clústeres de ESTA resolución
  Idents(pbmc) <- columna_res
  
  # 2. Renombramos los clústeres numéricos (0,1,2...) por sus nombres biológicos calculados
  # Creamos un vector nombrado para hacer la sustitución quirúrgica
  nuevos_nombres <- sctype_scores$type
  names(nuevos_nombres) <- sctype_scores$cluster
  
  # 3. Aplicamos el cambio de nombre a las identidades activas temporales del plot
  pbmc <- RenameIdents(pbmc, nuevos_nombres)
  
  # 4. Ahora DimPlot sabe exactamente dónde está el centro de cada tipo celular
  # porque lo lee desde las identidades oficiales (Idents) que acabamos de renombrar
  DimpPlot.sctype <- DimPlot(
    pbmc, 
    reduction = "umapharmony", 
    label = TRUE, 
    repel = TRUE,
    pt.size = .01
  ) + ggtitle(paste("ScType-Annotation-Resolution", res)) + 
    scale_color_manual(values = paleta.cells)
  
  # Guardar el archivo indicando la resolución en el nombre
  file_name <- paste0("UMAP-Anotacion-Res", res, "-", exp, ".png")
  ggsave(filename = file.path(results.dir, file_name), 
         plot = DimpPlot.sctype, 
         width = 14, 
         height = 8, 
         dpi = 800, 
         units = "in") 
}

message("Proceso completado. Resultados en:", results.dir)

saveRDS(pbmc, file = file.path(results.dir, paste0("objeto-seurat-ANOTADO-R03-", exp,".rds")))
#exp32


#-------------------------------------------------------------------------------
# 2) RECLUSTERIZACIÓN Y ANOTACIÓN DEL SUBSET IZQUIERDO 
#-------------------------------------------------------------------------------
DimplotUMAP <- DimPlot(
  pbmc, 
  reduction = "umapharmony",
  group.by = "seurat_clusters", 
  label = FALSE, 
  repel = TRUE, 
  pt.size = .05 )
plotly::ggplotly(DimplotUMAP) #para gráfico interactivo

pbmc.subset <- subset(pbmc, seurat_clusters %in% c(0, 4, 8, 9, 14, 15))

pbmc.subset.NC <- pbmc.subset %>%
  FindNeighbors(reduction = "harmony", dims = 1:dim.pca, verbose = TRUE) %>%
  FindClusters(resolution = 0.2, verbose = TRUE)
# se eligió resolución 0.2

for (meta in cols.metadata) { 
  Dimplot.subset <- DimPlot(
    pbmc.subset.NC, 
    reduction = "umapharmony", 
    group.by = meta, 
    label = TRUE, 
    repel = TRUE, 
    pt.size = .1
  ) + ggtitle(paste0("DimPlot-harmony-subset", meta, "(R", res, ")-", exp)) 
  
  file_name <- paste0("DimPlot-harmony-", meta, "-R", res, "-", exp, ".png")
  
  # Guardar en la carpeta de resultados
  ggsave(filename = file.path(results.dir, file_name), 
         plot = Dimplot.subset, 
         width = 14, 
         height = 8, 
         dpi = 800, 
         units = "in")
}


# ANOTACIÓN del subset 
#-------------------------------------------
#librerías
# # Asegúrate de tener instalado openxlsx para leer la base de datos
# if (!requireNamespace("openxlsx", quietly = TRUE)) install.packages("openxlsx")
# if (!requireNamespace("HGNChelper", quietly = TRUE)) install.packages("HGNChelper")
lapply(c("dplyr","Seurat","HGNChelper","openxlsx"), library, character.only = T)

source("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/gene_sets_prepare.R"); 
source("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/sctype_score_.R")


# get cell-type-specific gene sets from our in-built database (DB)
gs_list <- gene_sets_prepare("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/ScTypeDB_short.xlsx", "Immune system") # e.g. Immune system, Liver, Pancreas, Kidney, Eye, Brain

# #In addition, provide a tissue type your data belongs to:
# # DB file
# db_ <- "https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/ScTypeDB_full.xlsx";
# tissue <- "Immune system" # e.g. Immune system,Pancreas,Liver,Eye,Kidney,Brain,Lung,Adrenal,Heart,Intestine,Muscle,Placenta,Spleen,Stomach,Thymus 
# # prepare gene sets
# gs_list <- gene_sets_prepare(db_, tissue)

# Extrae la matriz escalada de SCTransform de forma segura (compatible con v4 y v5)
scRNAseqData_scaled <- as.matrix(GetAssayData(pbmc.subset.NC, assay = "SCT", layer = "scale.data"))

# Ejecutas ScType directamente con esa matriz
es.max <- sctype_score( #evalua para cada celula la abundancia marcadores positivos y penaliza los negtivos
  scRNAseqData = scRNAseqData_scaled, 
  scaled = TRUE, #porque le hemos metido los datos normalizados
  gs = gs_list$gs_positive, 
  gs2 = gs_list$gs_negative
)
#resultado: es.max matriz: filas->tipos celulares posibles, columnas->mis células, contenido->score

# NOTE: scRNAseqData parameter should correspond to your input scRNA-seq matrix. For raw (unscaled) count matrix set scaled = FALSE
# When using Seurat, we use "RNA" slot with 'scale.data' by default. Please change "RNA" to "SCT" for sctransform-normalized data,
# or to "integrated" for joint dataset analysis. To apply sctype with unscaled data, use e.g. pbmc[["RNA"]]$counts or pbmc[["RNA"]]@counts, with scaled set to FALSE.

resolution <- 0.2
for (res in resolution) {
  
  message(paste("--- Anotando resolución:", res, "---------------"))
  
  # Construimos el nombre exacto de la columna a consultar
  columna_res <- paste0("SCT_snn_res.", res)
  
  # Mapeo dinámico usando la columna histórica 'columna_res'
  cL_resutls <- do.call("rbind", lapply(unique(pbmc.subset.NC@meta.data[[columna_res]]), function(cl){
    celulas_del_cluster <- rownames(pbmc.subset.NC@meta.data[pbmc.subset.NC@meta.data[[columna_res]] == cl, ])
    es.max.cl = sort(rowSums(es.max[ , celulas_del_cluster, drop = FALSE]), decreasing = !0)
    head(data.frame(cluster = cl, type = names(es.max.cl), scores = es.max.cl, ncells = length(celulas_del_cluster)), 10)
  }))
  
  # Nos quedamos con el tipo celular de score más alto
  sctype_scores <- cL_resutls %>% group_by(cluster) %>% top_n(n = 1, wt = scores)  
  
  # Filtro de confianza de ScType (Unknowns)
  sctype_scores$type[as.numeric(as.character(sctype_scores$scores)) < sctype_scores$ncells/4] <- "Unknown"
  
  # Crear un nombre de columna único en los metadatos para guardar esta clasificación concreta
  columna_clasificacion <- paste0("celltype2-R", res)
  pbmc.subset.NC@meta.data[[columna_clasificacion]] <- ""
  
  # Asignar las etiquetas célula a célula basándonos en la columna de resolución correspondiente
  for(j in unique(sctype_scores$cluster)){
    cl_type = sctype_scores[sctype_scores$cluster == j, ]; 
    células_target <- pbmc.subset.NC@meta.data[[columna_res]] == j
    pbmc.subset.NC@meta.data[[columna_clasificacion]][células_target] <- as.character(cl_type$type[1])
  }
  
  # 1. Forzamos a Seurat a activar la estructura de clústeres de ESTA resolución
  Idents(pbmc.subset.NC) <- columna_res
  
  # 2. Renombramos los clústeres numéricos (0,1,2...) por sus nombres biológicos calculados
  # Creamos un vector nombrado para hacer la sustitución quirúrgica
  nuevos_nombres <- sctype_scores$type
  names(nuevos_nombres) <- sctype_scores$cluster
  
  # 3. Aplicamos el cambio de nombre a las identidades activas temporales del plot
  pbmc.subset.NC <- RenameIdents(pbmc.subset.NC, nuevos_nombres)
  
  # 4. Ahora DimPlot sabe exactamente dónde está el centro de cada tipo celular
  # porque lo lee desde las identidades oficiales (Idents) que acabamos de renombrar
  DimpPlot.sctype <- DimPlot(
    pbmc.subset.NC, 
    reduction = "umapharmony", 
    label = TRUE, 
    repel = TRUE,
    pt.size = .1
  ) + ggtitle(paste("Subset-ScType-Annotation-Resolution", res)) + 
    scale_color_manual(values = paleta.cells)
  
  # Guardar el archivo indicando la resolución en el nombre
  file_name <- paste0("Subset-UMAP-Anotacion-Res", res, "-", exp, ".png")
  ggsave(filename = file.path(results.dir, file_name), 
         plot = DimpPlot.sctype, 
         width = 14, 
         height = 8, 
         dpi = 800, 
         units = "in") 
}

saveRDS(pbmc.subset.NC, file = file.path(results.dir, paste0("objeto-seurat-subset-ANOTADO", exp,".rds")))
#exp32

#-------------------------------------------------------------------------------
# 3) ANOTACIÓN FINAL COMBINADA
# ------------------------------------------------------------------------------
# Creación columna con la nueva anotación del grupo de la izq
colnames(pbmc.subset.NC@meta.data)[colnames(pbmc.subset.NC@meta.data) == "celltype20.2"] <- "celltype2-R0.2"

colnames(pbmc@meta.data)[colnames(pbmc@meta.data) == "celltype10.3"] <- "celltype1-R0.3"

# 1. Asegúrate de tener los vectores de anotación
# Supongamos que la columna se llama "annotation" en ambos objetos
# 'obj_global' es el objeto 1, 'obj_subset' es el objeto 2

# Obtenemos la anotación actual de ambos
global_meta <- pbmc@meta.data
subset_meta <- pbmc.subset.NC@meta.data

# 2. Creamos una nueva columna (o usamos la existente) en el objeto global
# Inicializamos la nueva columna con la anotación global por defecto
pbmc$celltype3 <- pbmc$"celltype1-R0.3"

# 3. Identificamos las células que están en el subset y actualizamos su valor
# Usamos el nombre de las células (rownames del metadata) para hacer el match
cells_in_subset <- rownames(subset_meta)

# Asignamos los valores del subset a esas células específicas en el objeto global
pbmc$celltype3[cells_in_subset] <- subset_meta$"celltype-R0.2"

# 4. Verificación (opcional pero recomendada)
# Comprobamos que el número de niveles o la distribución tenga sentido
table(pbmc$celltype3)


saveRDS(pbmc, file = file.path(results.dir, paste0("objeto-seurat-Anotación-combinada-", exp,".rds")))

# Quitar los eritrocitos
unique(pbmc.subset.NC$"celltype-R0.2")
  #"Erythroid-like and erythroid precursor cells"
pbmc.anotated <- subset(pbmc, subset = celltype3 != "Erythroid-like and erythroid precursor cells")
unique(pbmc.anotated$celltype3)

saveRDS(pbmc.anotated, file = file.path(results.dir, paste0("objeto-seurat-Anotación-combinada-sinEritrocitos-", exp,".rds")))


#comprobación en grafico
Dimplot.definitivo <- DimPlot(pbmc.anotated, 
        reduction = "umapharmony", 
        group.by = "celltype3",  
        label = TRUE, 
        repel = TRUE)  + 
  scale_color_manual(values = paleta.cells)


file_name <- paste0("Anotacion-combinada-definitiva", exp, ".png")
ggsave(filename = file.path(results.dir, file_name), 
       plot = Dimplot.definitivo, 
       width = 14, 
       height = 8, 
       dpi = 800, 
       units = "in") 


# número de células en cada tipo celular
ncells_df <- as.data.frame(table(pbmc.anotated$celltype3))
colnames(ncells_df) <- c("Tipo celular", "nº celulas")
ncells_df <- ncells_df[order(-ncells_df$"nº celulas"), ]

ncells_df$Porcentaje <- (ncells_df$"nº celulas" / sum(ncells_df$"nº celulas")) * 100
ncells_df$Porcentaje <- round(ncells_df$Porcentaje, 2)
write.xlsx(ncells_df, file = "Tabla-numCells-perCelltype.xlsx")


#tabla metadata
excel.metadata <- as.data.frame(read_excel(here("datos-raw", "BBDD-scRNAseq.xlsx")))
excel.metadata$Sexo <- NA #se incorporaron manualmente estos datos
write.xlsx(excel.metadata, file = "Metadata.xlsx")





