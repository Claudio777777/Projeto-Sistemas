# Análise de scRNA-seq com Seurat — GSE117570
# Cancro do pulmão: Tumor vs Normal (4 pacientes)

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(cowplot)
})


#1. Carregar dados

p1_tumor.data  <- as.sparse(read.table("GSM3304007_P1_Tumor_processed_data.txt.gz",  sep = "\t"))
p1_normal.data <- as.sparse(read.table("GSM3304008_P1_Normal_processed_data.txt.gz", sep = "\t"))
p2_tumor.data  <- as.sparse(read.table("GSM3304009_P2_Tumor_processed_data.txt.gz",  sep = "\t"))
p2_normal.data <- as.sparse(read.table("GSM3304010_P2_Normal_processed_data.txt.gz", sep = "\t"))
p3_tumor.data  <- as.sparse(read.table("GSM3304011_P3_Tumor_processed_data.txt.gz",  sep = "\t"))
p3_normal.data <- as.sparse(read.table("GSM3304012_P3_Normal_processed_data.txt.gz", sep = "\t"))
p4_tumor.data  <- as.sparse(read.table("GSM3304013_P4_Tumor_processed_data.txt.gz",  sep = "\t"))
p4_normal.data <- as.sparse(read.table("GSM3304014_P4_Normal_processed_data.txt.gz", sep = "\t"))

#2. Criar objetos Seurat

p1_tumor  <- CreateSeuratObject(counts = p1_tumor.data,  project = "P1_Tumor",  min.cells = 5)
p1_normal <- CreateSeuratObject(counts = p1_normal.data, project = "P1_Normal", min.cells = 5)
p2_tumor  <- CreateSeuratObject(counts = p2_tumor.data,  project = "P2_Tumor",  min.cells = 5)
p2_normal <- CreateSeuratObject(counts = p2_normal.data, project = "P2_Normal", min.cells = 5)
p3_tumor  <- CreateSeuratObject(counts = p3_tumor.data,  project = "P3_Tumor",  min.cells = 5)
p3_normal <- CreateSeuratObject(counts = p3_normal.data, project = "P3_Normal", min.cells = 5)
p4_tumor  <- CreateSeuratObject(counts = p4_tumor.data,  project = "P4_Tumor",  min.cells = 5)
p4_normal <- CreateSeuratObject(counts = p4_normal.data, project = "P4_Normal", min.cells = 5)

#3. Adicionar metadados

p1_tumor$patient  <- "P1"; p1_tumor$condition  <- "Tumor"
p1_normal$patient <- "P1"; p1_normal$condition <- "Normal"
p2_tumor$patient  <- "P2"; p2_tumor$condition  <- "Tumor"
p2_normal$patient <- "P2"; p2_normal$condition <- "Normal"
p3_tumor$patient  <- "P3"; p3_tumor$condition  <- "Tumor"
p3_normal$patient <- "P3"; p3_normal$condition <- "Normal"
p4_tumor$patient  <- "P4"; p4_tumor$condition  <- "Tumor"
p4_normal$patient <- "P4"; p4_normal$condition <- "Normal"

#4. Juntar todos os objetos num único objeto Seurat 
# merge() combina os objetos, adicionando prefixos às células para evitar nomes duplicados

lung <- merge(
  p1_tumor,
  y = list(p1_normal, p2_tumor, p2_normal, p3_tumor, p3_normal, p4_tumor, p4_normal),
  add.cell.ids = c("P1T", "P1N", "P2T", "P2N", "P3T", "P3N", "P4T", "P4N"),
  project = "LungCancer"
)

lung

# 10147 features across 11485 samples within 1 assay

head(lung@meta.data, 5)

# 5. QC
# Genes MT- são indicadores de células stressadas ou de baixa qualidade

lung[["percent.mt"]] <- PercentageFeatureSet(lung, pattern = "^MT-")
head(lung@meta.data, 5)

# Visualizar métricas de QC

VlnPlot(lung, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0)

p1 <- FeatureScatter(lung, feature1 = "nCount_RNA", feature2 = "percent.mt")
p2 <- FeatureScatter(lung, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
p1 + p2

#6. Filtrar células de baixa qualidade
# nFeature_RNA > 500: remover células com muito poucos genes (debris)
# nFeature_RNA < 5000: remover possíveis duplets (células coladas)
# percent.mt < 20: remover células com elevada expressão mitocondrial
# (limiares ajustados para dados de tumor — tipicamente mais variáveis que PBMC - base usada na primeira aula)

lung <- subset(lung, subset = nFeature_RNA > 500 & nFeature_RNA < 5000 & percent.mt < 20)
lung

# 10147 features across 10994 (-491) samples within 1 assay 
# Active assay: RNA (10147 features, 0 variable features)
# 8 layers present: counts.P1_Tumor, counts.P1_Normal, counts.P2_Tumor, counts.P2_Normal, counts.P3_Tumor, counts.P3_Normal, counts.P4_Tumor, counts.P4_Normal

#7. Normalização

lung <- NormalizeData(lung, normalization.method = "LogNormalize", scale.factor = 1e4)

#8. Genes Variáveis

lung <- FindVariableFeatures(lung, selection.method = "vst", nfeatures = 2000)

top10 <- head(VariableFeatures(lung), 10)
p1 <- VariableFeaturePlot(lung)
p2 <- LabelPoints(plot = p1, points = top10, repel = TRUE)
p1 + p2
top10

# top10
# "SFTPA2" "APOC1"  "SFTPB"  "SLPI"   "CCL3"   "CCL20"  "SPP1"   "WFDC2"  "S100A8" "LYZ" 

#9. Escalar dados 

all.genes <- rownames(lung)
lung <- ScaleData(lung, features = all.genes)

#10. PCA

lung <- RunPCA(lung, features = VariableFeatures(lung))

print(lung[["pca"]], dims = 1:5, nfeatures = 5)
VizDimLoadings(lung, dims = 1:2, reduction = "pca")
DimPlot(lung, reduction = "pca", group.by = "condition", pt.size = 1)
DimHeatmap(lung, dims = 1, cells = 500, balanced = TRUE)

ElbowPlot(lung)

# ou

lung = JackStraw(lung, num.replicate = 50)
lung = ScoreJackStraw(lung, dims = 1:20)
JackStrawPlot(lung, dims = 1:20)

#11. Clustering
# Usar os primeiros 15 PCs (ajustar conforme ElbowPlot)

lung <- FindNeighbors(lung, dims = 1:15)
lung <- FindClusters(lung, resolution = 0.5)
head(Idents(lung), 10)

#12. UMAP

lung <- RunUMAP(lung, dims = 1:15)

# UMAP por cluster
DimPlot(lung, reduction = "umap", label = TRUE, repel = TRUE, pt.size = 1) + NoLegend()

# UMAP por condição (Tumor vs Normal)
DimPlot(lung, reduction = "umap", group.by = "condition", pt.size = 1)

# UMAP por paciente
DimPlot(lung, reduction = "umap", group.by = "patient", pt.size = 1)

# UMAP separado por condição
DimPlot(lung, reduction = "umap", split.by = "condition", label = TRUE, pt.size = 1)

##saveRDS(lung, file = "lung_clustered.rds")

#13. Marcadores de cada cluster

DefaultAssay(lung) <- "RNA"
lung[["RNA"]] <- JoinLayers(lung[["RNA"]])

Layers(lung[["RNA"]])

#Normalizar novamente após JoinLayers 

lung <- NormalizeData(lung, verbose = FALSE)

#Garantir que os Idents estão definidos como clusters 

Idents(lung) <- "seurat_clusters"

lung.markers <- FindAllMarkers(
  lung,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

head(lung.markers, n = 5)

lung.markers %>%
  group_by(cluster) %>%
  slice_max(n = 2, order_by = avg_log2FC)

# Top 3 por cluster para heatmap

top3_markers <- lung.markers %>%
  group_by(cluster) %>%
  slice_max(n = 3, order_by = avg_log2FC) %>%
  ungroup()
print(top3_markers, n=70)

#14. Visualização

#Visualizar top 3 por cluster

n_genes = length(unique(top3_markers$gene))
separators <- seq(3, n_genes - 1, by = 3) + 0.5
DoHeatmap(lung, features = unique(top3_markers$gene)) + NoLegend() + geom_hline(yintercept = separators, color = "white", linewidth = 1.5)
DotPlot(lung, features = unique(top3_markers$gene)) + RotatedAxis()

# Visualizar cluster 4 (99% cancro)

cluster4_markers <- lung.markers %>%
  filter(cluster == 4) %>%
  slice_max(n = 5, order_by = avg_log2FC)

FeaturePlot(
  lung,
  features = cluster4_markers$gene,
  ncol = 3
)

VlnPlot(
  lung,
  features = cluster4_markers$gene,
  pt.size = 1
)

# Visualizar genes conhecidos de cancro do pulmão
# Marcadores de tipos celulares pulmonares e imunitários relevantes

FeaturePlot(lung,
            features = c("EPCAM",   # células epiteliais / possivelmente tumorais
                         "CD3D",    # células T
                         "CD14",    # monócitos/macrófagos
                         "CD79A",   # células B (CD20)
                         "NKG7",    # NK cells
                         "PECAM1"), # células endoteliais
            ncol = 3)

DotPlot(lung,
        features = c("EPCAM", "KRT19", "KRT7",   # células tumorais (adenocarcinoma)
                     "CD3D", "CD3E", "CD8A",     # células T citotóxicas
                     "CD4", "IL7R",              # células T helper
                     "CD14", "LYZ",              # macrófagos/monócitos
                     "MS4A1", "CD79A",           # células B
                     "NKG7", "GNLY",             # NK cells
                     "PECAM1", "VWF")) +         # endotélio
  RotatedAxis()

#15. Anotar clusters (ajustar após interpretar o DotPlot)

new.cluster.ids <- c(
  
  
  "0"  = "0 NK/T citotóxicas",
  "1"  = "1 Monócitos/macrófagos",
  "2"  = "2 Células T",
  "3"  = "3 Monócitos/macrófagos",
  "4"  = "4 Epiteliais/possível tumoral",
  "5"  = "5 Epiteliais",
  "6"  = "6 Monócitos/macrófagos",
  "7"  = "7 Epiteliais",
  "8"  = "8 Epiteliais",
  "9"  = "9 Monócitos/macrófagos",
  "10" = "10 Indefinido",
  "11" = "11 Epiteliais",
  "12" = "12 Endoteliais",
  "13" = "13 Células B"
)

# Renomear apenas os clusters presentes no objeto

present.clusters    <- intersect(names(new.cluster.ids), levels(Idents(lung)))
present.annotations <- as.list(new.cluster.ids[present.clusters])
lung <- do.call(RenameIdents, c(list(object = lung), present.annotations))
lung$celltype <- as.character(Idents(lung))

# UMAP com anotações
DimPlot(lung, reduction = "umap", label = TRUE, repel = TRUE, pt.size = 1) + NoLegend()

# UMAP separado por condição (Tumor vs Normal)
DimPlot(lung, reduction = "umap", 
        split.by = "condition", 
        label = TRUE, 
        repel = TRUE, pt.size = 1) + NoLegend()

# UMAP colorido por tipo celular e separado por paciente
DimPlot(lung, reduction = "umap", 
        group.by = "celltype",
        split.by = "patient",
        label = FALSE)

saveRDS(lung, file = "lung_aula1_clustered_annotated_v5.rds")
#lung = readRDS("lung_aula1_clustered_annotated.rds")

# Integração e Análise Diferencial Tumor vs Normal

# 16. Integração por paciente (corrigir efeito de batch) 
# Cada amostra é pré-processada individualmente antes da integração


# Separar por amostra para integração

DefaultAssay(lung) <- "RNA"
Idents(lung) <- "seurat_clusters"

all.objects <- list(p1_tumor, p1_normal, 
                    p2_tumor, p2_normal,
                    p3_tumor, p3_normal, 
                    p4_tumor, p4_normal)

# Recriar os objetos originais limpos
#all.objects <- list(p1_tumor, p1_normal, 
                    #p2_tumor, p2_normal,
                    #p3_tumor, p3_normal, 
                    #p4_tumor, p4_normal)

# Pré-processar cada objeto individualmente
all.objects <- lapply(all.objects, function(obj) {
  obj <- NormalizeData(obj, verbose = FALSE)
  obj <- FindVariableFeatures(obj, 
                              selection.method = "vst", 
                              nfeatures = 2000, 
                              verbose = FALSE)
  obj
})


sapply(all.objects, function(obj) head(colnames(obj), 2))

# Encontrar âncoras de integração

lung.anchors <- FindIntegrationAnchors(object.list = all.objects, dims = 1:20,verbose = FALSE)

# Integrar

lung.integrated <- IntegrateData(anchorset = lung.anchors, dims = 1:20,verbose = FALSE)

# Confirmar que não há células duplicadas

sum(duplicated(colnames(lung.integrated)))

DefaultAssay(lung.integrated) <- "integrated"
lung.integrated
Assays(lung.integrated)

lung.integrated <- ScaleData(lung.integrated, verbose = FALSE)
lung.integrated <- RunPCA(lung.integrated, npcs = 30, verbose = FALSE)
ElbowPlot(lung.integrated)
lung.integrated <- RunUMAP(lung.integrated, reduction = "pca", dims = 1:20)
lung.integrated <- FindNeighbors(lung.integrated, reduction = "pca", dims = 1:20)
lung.integrated <- FindClusters(lung.integrated, resolution = 0.5)

# Visualizar
p1 <- DimPlot(lung.integrated, reduction = "umap", 
              group.by = "patient", pt.size = 1) + ggtitle("Por Paciente")
p2 <- DimPlot(lung.integrated, reduction = "umap", 
              group.by = "condition", pt.size = 1) + ggtitle("Por Condição")

p1 + p2


DimPlot(lung.integrated, reduction = "umap", 
        split.by = "condition", label = TRUE, pt.size = 1)

#17. Expressão diferencial Tumor vs Normal por tipo celular

DefaultAssay(lung.integrated) <- "RNA"

# Juntar layers
if (inherits(lung.integrated[["RNA"]], "Assay5")) {
  lung.integrated[["RNA"]] <- JoinLayers(lung.integrated[["RNA"]])
}

lung.integrated <- NormalizeData(lung.integrated, assay = "RNA", verbose = FALSE)


Idents(lung.integrated) <- "seurat_clusters"

# Marcadores conservados para cluster de interesse

conserved.markers <- FindConservedMarkers(
  lung.integrated,
  ident.1      = "0",
  grouping.var = "condition",
  assay        = "RNA",
  verbose      = FALSE
)

head(conserved.markers)

#18. Expressão diferencial entre Tumor e Normal para um tipo celular
# Criar identidade : tipo celular + condição

lung.integrated$celltype.condition <- paste(
  lung.integrated$seurat_clusters,
  lung.integrated$condition,
  sep = "_"
)
Idents(lung.integrated) <- "celltype.condition"

# Exemplo: cluster 0 Tumor vs Normal
deg.cluster0 <- FindMarkers(
  lung.integrated,
  ident.1  = "0_Tumor",
  ident.2  = "0_Normal",
  assay    = "RNA",
  verbose  = FALSE
)
head(deg.cluster0, 13)

#19. Visualizações comparativas Tumor vs Normal 

DefaultAssay(lung.integrated) <- "RNA"

# Genes de interesse em cancro do pulmão
FeaturePlot(lung.integrated,
            features  = c("EPCAM", "CD3D", "NKG7"),
            split.by  = "condition",
            max.cutoff = 3,
            cols      = c("grey", "red"),
            reduction = "umap", pt.size = 1)

# VlnPlot comparativo
Idents(lung.integrated) <- "seurat_clusters"
plots <- VlnPlot(
  lung.integrated,
  features = c("EPCAM", "CD3D", "NKG7"),
  split.by = "condition",
  pt.size  = 0,
  combine  = FALSE
)
wrap_plots(plots = plots, ncol = 1)

# Scatter plot: expressão agregada por tipo celular e condição
aggregate.lung <- AggregateExpression(
  lung.integrated,
  assays     = "RNA",
  group.by   = c("seurat_clusters", "condition"),
  return.seurat = TRUE,
  verbose    = FALSE
)

# Genes de resposta ao microambiente tumoral
genes.highlight <- c("EPCAM", "KRT19", "CD3D", "CD8A", "NKG7", "CD14", "MS4A1")

colnames(aggregate.lung)

# Exemplo com cluster 0
p1 <- CellScatter(aggregate.lung,
                  cell1     = "g0_Normal",
                  cell2     = "g0_Tumor",
                  highlight = genes.highlight) +
  ggtitle("Cluster 0: Normal vs Tumor")
p1 <- LabelPoints(plot = p1, points = genes.highlight, repel = TRUE)
p1

p2 <- CellScatter(aggregate.lung,
                  cell1     = "g4_Normal",
                  cell2     = "g4_Tumor",
                  highlight = genes.highlight) +
  ggtitle("Cluster 4: Normal vs Tumor")
p2 <- LabelPoints(plot = p2, points = genes.highlight, repel = TRUE)
p2

saveRDS(lung.integrated, file = "lung_integrated_v5.rds")


# Enriquecimento funcional (GO + KEGG)

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(enrichplot)
  library(org.Hs.eg.db)  # organismo humano (Homo sapiens)
  library(ggplot2)
})

#20. Lista de genes DEG para enriquecimento
# Usar os DEGs do cluster 0 (Tumor vs Normal)

# Criar ranked gene list (log2FC) para GSEA
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("org.Hs.eg.db")
library(org.Hs.eg.db)

gene_list <- deg.cluster0$avg_log2FC
names(gene_list) <- rownames(deg.cluster0)
gene_list <- na.omit(gene_list)
gene_list <- sort(gene_list, decreasing = TRUE)
head(gene_list)


#21. GSEA com GO (Gene Ontology)

gse <- gseGO(
  geneList      = gene_list,
  ont           = "ALL",
  keyType       = "SYMBOL",
  minGSSize     = 10,
  maxGSSize     = 800,
  pvalueCutoff  = 0.05,
  verbose       = TRUE,
  OrgDb         = org.Hs.eg.db,
  pAdjustMethod = "BH"
)

head(gse)

dotplot(gse, showCategory = 10, split = ".sign") + facet_grid(. ~ .sign)

x <- pairwise_termsim(gse)
emapplot(x, showCategory = 10)

ridgeplot(gse) + labs(x = "enrichment distribution")

gseaplot(gse, by = "all", title = gse$Description[1], geneSetID = 1)

# 22. ORA — Over-Representation Analysis com GO
# Usar apenas genes significativos (|log2FC| > 1, padj < 0.05)

sig_genes_df <- deg.cluster0[deg.cluster0$p_val_adj < 0.05 & abs(deg.cluster0$avg_log2FC) > 1, ]
sig_genes    <- rownames(sig_genes_df)

go_enrich <- enrichGO(
  gene          = sig_genes,
  universe      = rownames(deg.cluster0),
  OrgDb         = org.Hs.eg.db,
  keyType       = "SYMBOL",
  readable      = TRUE,
  ont           = "BP",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.10
)

head(go_enrich)

barplot(go_enrich, showCategory = 10, title = "GO Biological Pathways", font.size = 8)
dotplot(go_enrich)

y <- pairwise_termsim(go_enrich)
emapplot(y)

cnetplot(go_enrich, foldChange = gene_list)

# 23. GSEA KEGG
# Converter SYMBOL -> ENTREZID para KEGG

ids <- bitr(names(gene_list),
            fromType = "SYMBOL",
            toType   = "ENTREZID",
            OrgDb    = org.Hs.eg.db)

ids <- ids[!duplicated(ids$SYMBOL), ]

# Manter apenas genes ENTREZID
kegg_gene_list <- gene_list[names(gene_list) %in% ids$SYMBOL]
names(kegg_gene_list) <- ids$ENTREZID[match(names(kegg_gene_list), ids$SYMBOL)]
kegg_gene_list <- na.omit(kegg_gene_list)
kegg_gene_list <- sort(kegg_gene_list, decreasing = TRUE)

set.seed(123)

kk2 <- gseKEGG(
  geneList      = kegg_gene_list,
  organism      = "hsa",           # Homo sapiens
  minGSSize     = 10,
  maxGSSize     = 800,
  pvalueCutoff  = 0.25,            #mais permissomo 0.05 deu erro
  pAdjustMethod = "none" ,         #sem correlação
  keyType       = "ncbi-geneid"
)

head(kk2, 10)

nrow(kk2) 
sum(is.na(names(kegg_gene_list)))
head(names(kegg_gene_list))
head(names(kegg_gene_list))
dotplot(kk2, showCategory = 10, title = "Enriched KEGG Pathways", split = ".sign") +
  facet_grid(. ~ .sign)

x2 <- pairwise_termsim(kk2)
emapplot(x2)

ridgeplot(kk2) + labs(x = "enrichment distribution")

gseaplot(kk2, by = "all", title = kk2$Description[1], geneSetID = 1)

#24. ORA KEGG

kegg_sig <- sig_genes[sig_genes %in% ids$SYMBOL]
kegg_sig_entrez <- ids$ENTREZID[match(kegg_sig, ids$SYMBOL)]

kk <- enrichKEGG(
  gene         = kegg_sig_entrez,
  universe     = names(kegg_gene_list),
  organism     = "hsa",
  pvalueCutoff = 0.05,
  keyType      = "ncbi-geneid"
)

head(kk)

barplot(kk, showCategory = 10, title = "Enriched KEGG Pathways", font.size = 8)
dotplot(kk, showCategory = 10, title = "Enriched KEGG Pathways")
cnetplot(kk, foldChange = gene_list)

#25. Pathview — visualizar pathway específico
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("pathview")
library(pathview)

# Exemplo: hsa05223 = Non-small cell lung cancer pathway
pathview(gene.data  = kegg_gene_list,
         pathway.id = "hsa05223",
         species    = "hsa")

# Outro pathway relevante: hsa04110 = Cell cycle
pathview(gene.data  = kegg_gene_list,
         pathway.id = "hsa04110",
         species    = "hsa")
saveRDS(lung.integrated, file = "lung_final_v5.rds")



# Enriquecimento funcional (GO + KEGG) — CLUSTER 4

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(enrichplot)
  library(org.Hs.eg.db)
  library(ggplot2)
  library(pathview)
})


# 17b. Calcular DEGs para o cluster 4

DefaultAssay(lung.integrated) <- "RNA"

lung.integrated$celltype.condition <- paste(
  lung.integrated$seurat_clusters,
  lung.integrated$condition,
  sep = "_"
)
Idents(lung.integrated) <- "celltype.condition"

deg.cluster4 <- FindMarkers(
  lung.integrated,
  ident.1 = "4_Tumor",
  ident.2 = "4_Normal",
  assay   = "RNA",
  verbose = FALSE
)
head(deg.cluster4, 10)


# 20. Lista ranqueada de genes (log2FC) — cluster 4

gene_list <- deg.cluster4$avg_log2FC      
names(gene_list) <- rownames(deg.cluster4)  
gene_list <- na.omit(gene_list)
gene_list <- sort(gene_list, decreasing = TRUE)
head(gene_list)

# 21. GSEA GO — Cluster 4

gse <- gseGO(
  geneList      = gene_list,
  ont           = "ALL",
  keyType       = "SYMBOL",
  minGSSize     = 10,
  maxGSSize     = 800,
  pvalueCutoff  = 0.05,
  verbose       = TRUE,
  OrgDb         = org.Hs.eg.db,
  pAdjustMethod = "BH"
)

head(gse)

dotplot(gse, showCategory = 10, split = ".sign") + facet_grid(. ~ .sign)

x <- pairwise_termsim(gse)
emapplot(x, showCategory = 10)

ridgeplot(gse) + labs(x = "enrichment distribution")

gseaplot(gse, by = "all", title = gse$Description[1], geneSetID = 1)

# 22. ORA GO — Cluster 4

sig_genes_df <- deg.cluster4[deg.cluster4$p_val_adj < 0.05 &   # CORRIGIDO
                               abs(deg.cluster4$avg_log2FC) > 1, ]
sig_genes    <- rownames(sig_genes_df)

go_enrich <- enrichGO(
  gene         = sig_genes,
  universe     = rownames(deg.cluster4),   # CORRIGIDO
  OrgDb        = org.Hs.eg.db,
  keyType      = "SYMBOL",
  readable     = TRUE,
  ont          = "BP",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.10
)

head(go_enrich)

barplot(go_enrich, showCategory = 10, title = "GO Biological Pathways — Cluster 4", font.size = 8)
dotplot(go_enrich)

y <- pairwise_termsim(go_enrich)
emapplot(y)

cnetplot(go_enrich, foldChange = gene_list)

# 23. GSEA KEGG — Cluster 4

ids <- bitr(names(gene_list),
            fromType = "SYMBOL",
            toType   = "ENTREZID",
            OrgDb    = org.Hs.eg.db)

ids <- ids[!duplicated(ids$SYMBOL), ]

kegg_gene_list <- gene_list[names(gene_list) %in% ids$SYMBOL]
names(kegg_gene_list) <- ids$ENTREZID[match(names(kegg_gene_list), ids$SYMBOL)]
kegg_gene_list <- na.omit(kegg_gene_list)
kegg_gene_list <- sort(kegg_gene_list, decreasing = TRUE)

set.seed(123)

kk2 <- gseKEGG(
  geneList      = kegg_gene_list,
  organism      = "hsa",
  minGSSize     = 10,
  maxGSSize     = 800,
  pvalueCutoff  = 0.05,    # cluster 4 tem mais sinal — tentar 0.05 primeiro
  pAdjustMethod = "BH",
  keyType       = "ncbi-geneid"
)


nrow(kk2)
head(kk2, 10)

dotplot(kk2, showCategory = 10, title = "GSEA KEGG — Cluster 4", split = ".sign") +
  facet_grid(. ~ .sign)

x2 <- pairwise_termsim(kk2)
emapplot(x2)

ridgeplot(kk2) + labs(x = "enrichment distribution")

gseaplot(kk2, by = "all", title = kk2$Description[1], geneSetID = 1)

# 24. ORA KEGG — Cluster 4

kegg_sig        <- sig_genes[sig_genes %in% ids$SYMBOL]
kegg_sig_entrez <- ids$ENTREZID[match(kegg_sig, ids$SYMBOL)]

kk <- enrichKEGG(
  gene         = kegg_sig_entrez,
  universe     = names(kegg_gene_list),
  organism     = "hsa",
  pvalueCutoff = 0.05,
  keyType      = "ncbi-geneid"
)

head(kk)

barplot(kk, showCategory = 10, title = "ORA KEGG — Cluster 4", font.size = 8)
dotplot(kk, showCategory = 10, title = "ORA KEGG — Cluster 4")
cnetplot(kk, foldChange = gene_list)

# 25. Pathview — Cluster 4

# hsa05223 = Non-small cell lung cancer — relevante para cluster 4
pathview(gene.data  = kegg_gene_list,
         pathway.id = "hsa05223",
         species    = "hsa")

# hsa04110 = Cell cycle
pathview(gene.data  = kegg_gene_list,
         pathway.id = "hsa04110",
         species    = "hsa")

# hsa04151 = PI3K-Akt (frequentemente alterado em NSCLC)
pathview(gene.data  = kegg_gene_list,
         pathway.id = "hsa04151",
         species    = "hsa")

saveRDS(lung.integrated, file = "lung_final_v56.rds")
