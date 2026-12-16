
# ============================================================
# GSE168652: Single-cell RNA-seq analysis
# Cervical cancer CAF-associated 9-gene signature
# ============================================================

# Install packages if needed
packages <- c(
  "Seurat",
  "SeuratObject",
  "Matrix",
  "ggplot2",
  "dplyr",
  "patchwork",
  "tidyr",
  "stringr"
)

for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

library(Seurat)
library(SeuratObject)
library(Matrix)
library(ggplot2)
library(dplyr)
library(patchwork)
library(tidyr)
library(stringr)

# Set working directory
setwd("C:/Users/Optiplex/Downloads/Single cell")

# Output directories
output_dir <- "GSE168652_Analysis"

dir.create(output_dir, showWarnings = FALSE)
dir.create(file.path(output_dir, "01_Data"), showWarnings = FALSE)
dir.create(file.path(output_dir, "02_QC"), showWarnings = FALSE)
dir.create(file.path(output_dir, "03_Clustering"), showWarnings = FALSE)
dir.create(file.path(output_dir, "04_Annotation"), showWarnings = FALSE)
dir.create(file.path(output_dir, "05_GeneSignature"), showWarnings = FALSE)
dir.create(file.path(output_dir, "06_Fibroblast"), showWarnings = FALSE)
dir.create(file.path(output_dir, "07_Results"), showWarnings = FALSE)

# Candidate genes: 9-gene CAF-associated signature
signature_genes <- c(
  "TNFAIP6",
  "CTHRC1",
  "ADAM12",
  "GREM1",
  "SULF1",
  "LAMA4",
  "COL5A2",
  "VCAM1",
  "SPARCL1"
)

# Gene direction from bulk analysis
gene_direction <- data.frame(
  Gene = signature_genes,
  Direction = c(
    "Upregulated",
    "Upregulated",
    "Upregulated",
    "Upregulated",
    "Upregulated",
    "Upregulated",
    "Upregulated",
    "Upregulated",
    "Downregulated"
  )
)

write.csv(
  gene_direction,
  file.path(output_dir, "05_GeneSignature",
            "Nine_gene_signature.csv"),
  row.names = FALSE
)

# ============================================================
# STEP 1: Download and extract GSE168652
# ============================================================

data_dir <- file.path(output_dir, "01_Data")

geo_url <- paste0(
  "https://ftp.ncbi.nlm.nih.gov/geo/series/",
  "GSE168nnn/GSE168652/suppl/GSE168652_RAW.tar"
)

raw_tar <- file.path(data_dir, "GSE168652_RAW.tar")

if (!file.exists(raw_tar)) {
  download.file(
    geo_url,
    destfile = raw_tar,
    mode = "wb"
  )
}

# Extract outer TAR
outer_dir <- file.path(data_dir, "Outer")
dir.create(outer_dir, showWarnings = FALSE)

untar(raw_tar, exdir = outer_dir)

# Find nested sample archives
sample_archives <- list.files(
  outer_dir,
  pattern = "\\.(tar\\.gz|tgz)$",
  recursive = TRUE,
  full.names = TRUE,
  ignore.case = TRUE
)

print(sample_archives)

# Extract Tumor and Normal separately
sample_dirs <- list(
  Tumor = file.path(data_dir, "Tumor"),
  Normal = file.path(data_dir, "Normal")
)

for (sample_name in names(sample_dirs)) {
  
  dir.create(
    sample_dirs[[sample_name]],
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  archive <- sample_archives[
    grepl(sample_name, basename(sample_archives),
          ignore.case = TRUE)
  ]
  
  if (length(archive) != 1) {
    stop(paste("Cannot uniquely identify archive:", sample_name))
  }
  
  untar(
    archive,
    exdir = sample_dirs[[sample_name]]
  )
}

# Inspect extracted files
for (sample_name in names(sample_dirs)) {
  
  cat("\n==========", sample_name, "==========\n")
  
  print(
    head(
      list.files(
        sample_dirs[[sample_name]],
        recursive = TRUE,
        full.names = TRUE
      ),
      20
    )
  )
}

# ============================================================
# STEP 2: Read count matrices
# ============================================================

find_10x_dir <- function(path) {
  
  dirs <- unique(c(
    path,
    dirname(list.files(
      path,
      pattern = "^matrix\\.mtx(\\.gz)?$",
      recursive = TRUE,
      full.names = TRUE,
      ignore.case = TRUE
    ))
  ))
  
  valid <- dirs[
    vapply(dirs, function(d) {
      
      files <- basename(list.files(
        d,
        full.names = TRUE
      ))
      
      any(grepl("^matrix\\.mtx(\\.gz)?$", files)) &&
        any(grepl("^barcodes\\.tsv(\\.gz)?$", files)) &&
        any(grepl("^(features|genes)\\.tsv(\\.gz)?$", files))
      
    }, logical(1))
  ]
  
  if (length(valid) == 0) {
    stop(paste("No valid 10x matrix directory found in", path))
  }
  
  valid[1]
}

read_sample <- function(path, sample_name) {
  
  matrix_dir <- find_10x_dir(path)
  
  counts <- Read10X(data.dir = matrix_dir)
  
  # If multiple modalities are returned, select Gene Expression
  if (is.list(counts)) {
    if ("Gene Expression" %in% names(counts)) {
      counts <- counts[["Gene Expression"]]
    } else {
      counts <- counts[[1]]
    }
  }
  
  obj <- CreateSeuratObject(
    counts = counts,
    project = sample_name,
    min.cells = 3,
    min.features = 200
  )
  
  obj$sample <- sample_name
  
  return(obj)
}

tumor <- read_sample(
  sample_dirs$Tumor,
  "Tumor"
)

normal <- read_sample(
  sample_dirs$Normal,
  "Normal"
)

# Merge both samples
sc_merged <- merge(
  x = tumor,
  y = normal,
  add.cell.ids = c("Tumor", "Normal"),
  project = "GSE168652"
)

# Save raw merged object
saveRDS(
  sc_merged,
  file.path(data_dir, "GSE168652_raw_merged.rds")
)

# Check dimensions
dim(sc_merged)
table(sc_merged$sample)

# ============================================================
# STEP 3: Quality control
# ============================================================

# Calculate QC metrics
sc_merged[["percent.mt"]] <- PercentageFeatureSet(
  sc_merged,
  pattern = "^MT-"
)

sc_merged[["percent.hb"]] <- PercentageFeatureSet(
  sc_merged,
  pattern = "^HB[^(P)]"
)

sc_merged[["percent.ribo"]] <- PercentageFeatureSet(
  sc_merged,
  pattern = "^RP[SL]"
)

# QC plots before filtering
p1 <- VlnPlot(
  sc_merged,
  features = c(
    "nFeature_RNA",
    "nCount_RNA",
    "percent.mt",
    "percent.hb",
    "percent.ribo"
  ),
  group.by = "sample",
  pt.size = 0,
  ncol = 3
)

ggsave(
  file.path(output_dir, "02_QC", "QC_before_filtering.png"),
  p1,
  width = 12,
  height = 8,
  dpi = 300
)

# QC scatter plots
p2 <- FeatureScatter(
  sc_merged,
  feature1 = "nCount_RNA",
  feature2 = "nFeature_RNA"
)

p3 <- FeatureScatter(
  sc_merged,
  feature1 = "nCount_RNA",
  feature2 = "percent.mt"
)

ggsave(
  file.path(output_dir, "02_QC", "QC_scatter.png"),
  p2 + p3,
  width = 12,
  height = 5,
  dpi = 300
)

# Inspect QC distributions
summary(sc_merged$nFeature_RNA)
summary(sc_merged$nCount_RNA)
summary(sc_merged$percent.mt)
summary(sc_merged$percent.hb)

# Initial filtering thresholds
# Review distributions before finalizing these cutoffs.

sc_merged <- subset(
  sc_merged,
  subset =
    nFeature_RNA >= 200 &
    nFeature_RNA <= 7000 &
    percent.mt <= 10 &
    percent.hb <= 5 &
    percent.ribo <= 30
)

# QC after filtering
p4 <- VlnPlot(
  sc_merged,
  features = c(
    "nFeature_RNA",
    "nCount_RNA",
    "percent.mt",
    "percent.hb",
    "percent.ribo"
  ),
  group.by = "sample",
  pt.size = 0,
  ncol = 3
)

ggsave(
  file.path(output_dir, "02_QC", "QC_after_filtering.png"),
  p4,
  width = 12,
  height = 8,
  dpi = 300
)

# Cell numbers after filtering
qc_summary <- sc_merged@meta.data %>%
  group_by(sample) %>%
  summarise(
    n_cells = n(),
    median_features = median(nFeature_RNA),
    median_UMI = median(nCount_RNA),
    median_mt = median(percent.mt),
    .groups = "drop"
  )

write.csv(
  qc_summary,
  file.path(output_dir, "02_QC", "QC_summary.csv"),
  row.names = FALSE
)

saveRDS(
  sc_merged,
  file.path(data_dir, "GSE168652_QC.rds")
)

# ============================================================
# STEP 4: Normalization and clustering
# ============================================================

DefaultAssay(sc_merged) <- "RNA"

# Normalize
sc_merged <- NormalizeData(
  sc_merged,
  normalization.method = "LogNormalize",
  scale.factor = 10000
)

# Identify highly variable genes
sc_merged <- FindVariableFeatures(
  sc_merged,
  selection.method = "vst",
  nfeatures = 3000
)

# Scale data
sc_merged <- ScaleData(
  sc_merged,
  features = VariableFeatures(sc_merged)
)

# PCA
sc_merged <- RunPCA(
  sc_merged,
  features = VariableFeatures(sc_merged)
)

# PCA visualization
p_elbow <- ElbowPlot(sc_merged, ndims = 40)

ggsave(
  file.path(output_dir, "03_Clustering", "ElbowPlot.png"),
  p_elbow,
  width = 7,
  height = 5,
  dpi = 300
)

# Use 30 PCs initially; adjust based on ElbowPlot
sc_merged <- FindNeighbors(
  sc_merged,
  dims = 1:30
)

# Clustering
sc_merged <- FindClusters(
  sc_merged,
  resolution = 0.5
)

# UMAP
sc_merged <- RunUMAP(
  sc_merged,
  dims = 1:30
)

# UMAP by cluster
p_umap1 <- DimPlot(
  sc_merged,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE,
  repel = TRUE
)

# UMAP by tissue
p_umap2 <- DimPlot(
  sc_merged,
  reduction = "umap",
  group.by = "sample"
)

ggsave(
  file.path(output_dir, "03_Clustering", "UMAP_clusters.png"),
  p_umap1,
  width = 8,
  height = 7,
  dpi = 300
)

ggsave(
  file.path(output_dir, "03_Clustering", "UMAP_tissue.png"),
  p_umap2,
  width = 8,
  height = 7,
  dpi = 300
)

# UMAP split by tissue
p_umap3 <- DimPlot(
  sc_merged,
  reduction = "umap",
  group.by = "seurat_clusters",
  split.by = "sample",
  label = TRUE
)

ggsave(
  file.path(output_dir, "03_Clustering", "UMAP_split.png"),
  p_umap3,
  width = 14,
  height = 7,
  dpi = 300
)

saveRDS(
  sc_merged,
  file.path(data_dir, "GSE168652_clustered.rds")
)

# ============================================================
# STEP 5: Identify cluster markers
# ============================================================

# Find marker genes for each cluster
cluster_markers <- FindAllMarkers(
  sc_merged,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

write.csv(
  cluster_markers,
  file.path(output_dir, "04_Annotation",
            "Cluster_markers.csv"),
  row.names = FALSE
)

# Top 10 markers per cluster
top10_markers <- cluster_markers %>%
  group_by(cluster) %>%
  slice_max(
    order_by = avg_log2FC,
    n = 10
  )

write.csv(
  top10_markers,
  file.path(output_dir, "04_Annotation",
            "Top10_cluster_markers.csv"),
  row.names = FALSE
)

# Canonical cell-type markers
cell_markers <- list(
  
  Epithelial = c(
    "EPCAM", "KRT8", "KRT18", "KRT19",
    "KRT5", "KRT14", "CDH1"
  ),
  
  Fibroblast = c(
    "COL1A1", "COL1A2", "COL3A1",
    "DCN", "LUM", "COL5A1", "PDGFRA"
  ),
  
  Endothelial = c(
    "PECAM1", "VWF", "EMCN",
    "KDR", "CDH5", "ENG"
  ),
  
  Smooth_muscle = c(
    "ACTA2", "TAGLN", "MYH11",
    "CNN1", "ACTG2"
  ),
  
  Pericyte = c(
    "RGS5", "CSPG4", "MCAM",
    "PDGFRB", "NOTCH3"
  ),
  
  T_cell = c(
    "CD3D", "CD3E", "CD2",
    "TRBC1", "TRBC2"
  ),
  
  B_cell = c(
    "CD79A", "MS4A1", "CD74",
    "CD37", "CD22"
  ),
  
  Myeloid = c(
    "LYZ", "CD68", "CD14",
    "FCGR3A", "CTSS"
  ),
  
  NK_cell = c(
    "NKG7", "GNLY", "PRF1",
    "KLRD1"
  ),
  
  Mast_cell = c(
    "TPSAB1", "TPSB2", "KIT"
  )
)

# Keep markers available in the dataset
cell_markers <- lapply(
  cell_markers,
  function(x) x[x %in% rownames(sc_merged)]
)

cell_markers <- cell_markers[
  lengths(cell_markers) > 0
]

# DotPlot
p_dot_markers <- DotPlot(
  sc_merged,
  features = cell_markers,
  group.by = "seurat_clusters"
) +
  RotatedAxis() +
  ggtitle("Canonical cell-type marker expression")

ggsave(
  file.path(output_dir, "04_Annotation",
            "Cell_type_marker_DotPlot.png"),
  p_dot_markers,
  width = 16,
  height = 8,
  dpi = 300
)

# FeaturePlot of selected cell markers
marker_features <- unique(
  unlist(cell_markers)
)

p_feature_markers <- FeaturePlot(
  sc_merged,
  features = marker_features,
  ncol = 4
)

ggsave(
  file.path(output_dir, "04_Annotation",
            "Cell_type_FeaturePlot.png"),
  p_feature_markers,
  width = 16,
  height = 16,
  dpi = 300
)


# ============================================================
# STEP 5B: Identify cluster marker genes
# ============================================================

library(Seurat)
library(dplyr)

# Check cluster IDs
print(levels(Idents(sc_merged)))

# If using Seurat v5, join data layers before FindAllMarkers
if (inherits(sc_merged[["RNA"]], "Assay5")) {
  sc_merged <- JoinLayers(sc_merged, assay = "RNA")
}

# Identify marker genes
cluster_markers <- FindAllMarkers(
  object = sc_merged,
  assay = "RNA",
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

# Check results
head(cluster_markers)

# Top 10 marker genes per cluster
top10_markers <- cluster_markers %>%
  group_by(cluster) %>%
  slice_max(
    order_by = avg_log2FC,
    n = 10,
    with_ties = FALSE
  ) %>%
  ungroup()

print(top10_markers)

# Save all markers
write.csv(
  cluster_markers,
  file.path(
    output_dir,
    "04_Annotation",
    "All_cluster_markers.csv"
  ),
  row.names = FALSE
)

# Save Top 10 markers
write.csv(
  top10_markers,
  file.path(
    output_dir,
    "04_Annotation",
    "Top10_cluster_markers.csv"
  ),
  row.names = FALSE
)
cluster_annotation <- c(
  "0" = "Fibroblasts",
  "1" = "Epithelial cells",
  "2" = "Endothelial cells"
  # เติม cluster อื่น ๆ ตาม marker genes จริง
)
# ============================================================
# STEP 6: Nine-gene signature analysis
# ============================================================

head(top10_markers)
levels(Idents(sc_merged))
# Display Top 10 marker genes from all clusters

top10_markers %>%
  select(cluster, gene, avg_log2FC, pct.1, pct.2, p_val_adj) %>%
  arrange(as.numeric(as.character(cluster))) %>%
  print(n = Inf)
write.csv(
  top10_markers,
  file.path(
    output_dir,
    "04_Annotation",
    "Top10_cluster_markers.csv"
  ),
  row.names = FALSE
)
top10_markers %>%
  select(cluster, gene, avg_log2FC, pct.1, pct.2, p_val_adj) %>%
  arrange(as.numeric(as.character(cluster))) %>%
  print(n = Inf)

# ============================================================
# STEP 5C: Manual cell type annotation
# ============================================================

cluster_annotation <- c(
  "0"  = "Epithelial cells",
  "1"  = "Fibroblasts",
  "2"  = "Epithelial cells",
  "3"  = "Cycling cells",
  "4"  = "Unclassified stromal cells",
  "5"  = "Endothelial cells",
  "6"  = "Fibroblasts",
  "7"  = "Smooth muscle cells",
  "8"  = "Pericytes",
  "9"  = "Cytotoxic T cells",
  "10" = "Epithelial cells",
  "11" = "Basal-like epithelial cells",
  "12" = "Macrophages",
  "13" = "Pericyte-like cells"
)

# Check that all clusters are annotated
if (!all(levels(Idents(sc_merged)) %in%
         names(cluster_annotation))) {
  stop("Some clusters have not been annotated.")
}

# Assign cell types
sc_merged$cell_type <- unname(
  cluster_annotation[
    as.character(Idents(sc_merged))
  ]
)

sc_merged$cell_type <- factor(
  sc_merged$cell_type
)

# UMAP by cell type
p_annotated <- DimPlot(
  sc_merged,
  reduction = "umap",
  group.by = "cell_type",
  label = TRUE,
  repel = TRUE
) +
  ggtitle("Cell type annotation")

ggsave(
  file.path(
    output_dir,
    "04_Annotation",
    "UMAP_cell_types.png"
  ),
  p_annotated,
  width = 10,
  height = 8,
  dpi = 300
)

# Save annotation table
annotation_table <- data.frame(
  cell = colnames(sc_merged),
  sample = sc_merged$sample,
  cluster = Idents(sc_merged),
  cell_type = sc_merged$cell_type
)

write.csv(
  annotation_table,
  file.path(
    output_dir,
    "04_Annotation",
    "Cell_type_annotation.csv"
  ),
  row.names = FALSE
)

# Cell type summary
celltype_summary <- sc_merged@meta.data %>%
  count(sample, cell_type, name = "n_cells")

write.csv(
  celltype_summary,
  file.path(
    output_dir,
    "04_Annotation",
    "Cell_type_summary.csv"
  ),
  row.names = FALSE
)

# Check annotation
table(sc_merged$cell_type)

# Save annotated object
saveRDS(
  sc_merged,
  file.path(
    output_dir,
    "04_Annotation",
    "FINAL_annotated_object.rds"
  )
)

# ============================================================
# STEP 5D: Validate cell type annotation
# ============================================================

validation_markers <- c(
  # Fibroblast
  "COL1A1", "COL1A2", "COL3A1",
  "DCN", "LUM", "PDGFRA", "FAP",
  
  # Pericyte
  "RGS5", "CSPG4", "MCAM", "PDGFRB",
  
  # Smooth muscle
  "ACTA2", "TAGLN", "MYH11", "CNN1",
  
  # Endothelial
  "PECAM1", "VWF", "CDH5",
  
  # Epithelial
  "EPCAM", "KRT5", "KRT14",
  "KRT8", "KRT18", "KRT19",
  
  # Immune
  "PTPRC", "CD3D", "CD68", "LYZ"
)

validation_markers <- intersect(
  validation_markers,
  rownames(sc_merged)
)

p_validation <- DotPlot(
  sc_merged,
  features = validation_markers,
  group.by = "seurat_clusters"
) +
  RotatedAxis()

ggsave(
  file.path(
    output_dir,
    "04_Annotation",
    "Cell_identity_validation.png"
  ),
  p_validation,
  width = 16,
  height = 8,
  dpi = 300
)


# ============================================================
# STEP 6A: FeaturePlot - Gene distribution across UMAP
# ============================================================

signature_genes <- c(
  "TNFAIP6",
  "CTHRC1",
  "ADAM12",
  "GREM1",
  "SULF1",
  "LAMA4",
  "COL5A2",
  "VCAM1",
  "SPARCL1"
)

# Check available genes
available_genes <- intersect(
  signature_genes,
  rownames(sc_merged)
)

missing_genes <- setdiff(
  signature_genes,
  available_genes
)

cat("Available genes:\n")
print(available_genes)

cat("Missing genes:\n")
print(missing_genes)

# FeaturePlot
if (length(available_genes) > 0) {
  
  p_feature <- FeaturePlot(
    sc_merged,
    features = available_genes,
    reduction = "umap",
    ncol = 3,
    order = TRUE
  )
  
  ggsave(
    file.path(
      output_dir,
      "05_Gene_Signature",
      "6A_Nine_gene_FeaturePlot.png"
    ),
    p_feature,
    width = 15,
    height = 12,
    dpi = 300
  )
}


# ------------------------------------------------------------
# 6B. FeaturePlot split by tissue
# ------------------------------------------------------------

p_signature_split <- FeaturePlot(
  sc_merged,
  features = available_genes,
  reduction = "umap",
  split.by = "sample",
  ncol = 3,
  order = TRUE,
  max.cutoff = "q95"
)

ggsave(
  file.path(output_dir, "05_GeneSignature",
            "Nine_gene_FeaturePlot_split.png"),
  p_signature_split,
  width = 16,
  height = 18,
  dpi = 300
)

# ------------------------------------------------------------
# 6C. DotPlot: Expression across cell types
# ------------------------------------------------------------

p_signature_dot <- DotPlot(
  sc_merged,
  features = available_genes,
  group.by = "cell_type",
  scale = TRUE
) +
  RotatedAxis() +
  ggtitle("Nine-gene signature across cell populations") +
  theme(
    plot.title = element_text(hjust = 0.5),
    axis.text.x = element_text(size = 10)
  )

ggsave(
  file.path(output_dir, "05_GeneSignature",
            "Nine_gene_DotPlot.png"),
  p_signature_dot,
  width = 13,
  height = 7,
  dpi = 300
)

# ------------------------------------------------------------
# 6D. DotPlot: Cell type and tissue
# ------------------------------------------------------------

p_signature_dot_split <- DotPlot(
  sc_merged,
  features = available_genes,
  group.by = "cell_type",
  split.by = "sample"
) +
  RotatedAxis() +
  ggtitle("Gene expression by cell type and tissue")

ggsave(
  file.path(output_dir, "05_GeneSignature",
            "Nine_gene_DotPlot_tissue.png"),
  p_signature_dot_split,
  width = 15,
  height = 8,
  dpi = 300
)

# ------------------------------------------------------------
# 6E. ViolinPlot
# ------------------------------------------------------------

p_signature_violin <- VlnPlot(
  sc_merged,
  features = available_genes,
  group.by = "cell_type",
  pt.size = 0,
  ncol = 3
)

ggsave(
  file.path(output_dir, "05_GeneSignature",
            "Nine_gene_ViolinPlot.png"),
  p_signature_violin,
  width = 15,
  height = 16,
  dpi = 300
)

# ============================================================
# STEP 7: Quantitative expression summary
# ============================================================

# Use normalized RNA data
expr <- FetchData(
  sc_merged,
  vars = c("sample", "cell_type", available_genes),
  layer = "data"
)

# Long format
expr_long <- expr %>%
  pivot_longer(
    cols = all_of(available_genes),
    names_to = "Gene",
    values_to = "Expression"
  )

# Summarize by cell type and sample
expression_summary <- expr_long %>%
  group_by(sample, cell_type, Gene) %>%
  summarise(
    n_cells = n(),
    mean_expression = mean(Expression),
    median_expression = median(Expression),
    percent_expressing = mean(Expression > 0) * 100,
    .groups = "drop"
  )

write.csv(
  expression_summary,
  file.path(output_dir, "05_GeneSignature",
            "Gene_expression_summary.csv"),
  row.names = FALSE
)

# Overall cell-type expression summary
overall_summary <- expr_long %>%
  group_by(cell_type, Gene) %>%
  summarise(
    n_cells = n(),
    mean_expression = mean(Expression),
    median_expression = median(Expression),
    percent_expressing = mean(Expression > 0) * 100,
    .groups = "drop"
  )

write.csv(
  overall_summary,
  file.path(output_dir, "05_GeneSignature",
            "Overall_gene_expression_summary.csv"),
  row.names = FALSE
)

# Heatmap of average expression
avg_expr <- overall_summary %>%
  select(cell_type, Gene, mean_expression) %>%
  pivot_wider(
    names_from = Gene,
    values_from = mean_expression
  )

avg_expr_matrix <- as.matrix(
  avg_expr[, -1]
)

rownames(avg_expr_matrix) <- avg_expr$cell_type

# Z-score for visualization only
avg_expr_scaled <- t(scale(t(avg_expr_matrix)))

avg_expr_scaled[is.na(avg_expr_scaled)] <- 0

png(
  file.path(output_dir, "05_GeneSignature",
            "Nine_gene_expression_heatmap.png"),
  width = 3000,
  height = 1800,
  res = 300
)

heatmap(
  avg_expr_scaled,
  Rowv = NA,
  Colv = NA,
  scale = "none",
  margins = c(8, 10),
  main = "Nine-gene expression across cell populations"
)

dev.off()

# ============================================================
# STEP 8: Fibroblast-focused analysis
# ============================================================
# Check cell type labels
table(sc_merged$cell_type, useNA = "ifany")

# Check unique cell type names
unique(sc_merged$cell_type)

table(
  sc_merged$seurat_clusters,
  sc_merged$cell_type
)







# Extract fibroblasts
fibro <- subset(
  sc_merged,
  subset = cell_type == "Fibroblasts"
)

# Check extracted cells
dim(fibro)
table(fibro$cell_type)

# Save fibroblast object
saveRDS(
  fibro,
  file.path(data_dir, "GSE168652_Fibroblasts.rds")
)

# Check number of fibroblasts
table(fibro$sample)

# Fibroblast marker expression
fibro_markers <- c(
  "COL1A1",
  "COL1A2",
  "COL3A1",
  "DCN",
  "LUM",
  "PDGFRA",
  "PDGFRB",
  "ACTA2",
  "FAP",
  "THY1"
)

fibro_markers <- fibro_markers[
  fibro_markers %in% rownames(fibro)
]

p_fibro_markers <- DotPlot(
  fibro,
  features = fibro_markers,
  group.by = "sample"
) +
  RotatedAxis() +
  ggtitle("Fibroblast identity markers")

ggsave(
  file.path(output_dir, "06_Fibroblast",
            "Fibroblast_markers.png"),
  p_fibro_markers,
  width = 12,
  height = 6,
  dpi = 300
)

# Nine-gene expression within fibroblasts
fibro_genes <- signature_genes[
  signature_genes %in% rownames(fibro)
]

p_fibro_signature <- DotPlot(
  fibro,
  features = fibro_genes,
  group.by = "sample"
) +
  RotatedAxis() +
  ggtitle("Nine-gene signature in Fibroblasts")

ggsave(
  file.path(output_dir, "06_Fibroblast",
            "Fibroblast_nine_gene_DotPlot.png"),
  p_fibro_signature,
  width = 12,
  height = 6,
  dpi = 300
)

p_fibro_violin <- VlnPlot(
  fibro,
  features = fibro_genes,
  group.by = "sample",
  pt.size = 0,
  ncol = 3
)

ggsave(
  file.path(output_dir, "06_Fibroblast",
            "Fibroblast_nine_gene_ViolinPlot.png"),
  p_fibro_violin,
  width = 14,
  height = 14,
  dpi = 300
)

# Fibroblast expression summary
fibro_expr <- FetchData(
  fibro,
  vars = c("sample", fibro_genes),
  layer = "data"
)

fibro_summary <- fibro_expr %>%
  pivot_longer(
    cols = all_of(fibro_genes),
    names_to = "Gene",
    values_to = "Expression"
  ) %>%
  group_by(sample, Gene) %>%
  summarise(
    n_cells = n(),
    mean_expression = mean(Expression),
    median_expression = median(Expression),
    percent_expressing = mean(Expression > 0) * 100,
    .groups = "drop"
  )

write.csv(
  fibro_summary,
  file.path(output_dir, "06_Fibroblast",
            "Fibroblast_gene_summary.csv"),
  row.names = FALSE
)

# ============================================================
# STEP 9: Cellular composition
# ============================================================

cell_composition <- sc_merged@meta.data %>%
  group_by(sample, cell_type) %>%
  summarise(
    n_cells = n(),
    .groups = "drop"
  ) %>%
  group_by(sample) %>%
  mutate(
    percentage = n_cells / sum(n_cells) * 100
  ) %>%
  ungroup()

write.csv(
  cell_composition,
  file.path(output_dir, "07_Results",
            "Cellular_composition.csv"),
  row.names = FALSE
)

# Stacked bar plot
p_composition <- ggplot(
  cell_composition,
  aes(
    x = sample,
    y = percentage,
    fill = cell_type
  )
) +
  geom_col(width = 0.7) +
  labs(
    x = "Tissue",
    y = "Cell proportion (%)",
    fill = "Cell type",
    title = "Cellular composition of cervical tissues"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5)
  )

ggsave(
  file.path(output_dir, "07_Results",
            "Cellular_composition.png"),
  p_composition,
  width = 9,
  height = 7,
  dpi = 300
)

# Save final Seurat object
saveRDS(
  sc_merged,
  file.path(data_dir, "GSE168652_Final.rds")
)

