install.packages(c("dplyr", "tidyr", "ggplot2", "igraph", "uwot", "BiocManager"))
BiocManager::install(c("SingleCellExperiment", "scuttle", "scater", "scran", "batchelor",
                       "scDblFinder", "celldex", "SingleR", "AUCell",
                       "EnsDb.Hsapiens.v86", "AnnotationDbi"))
BiocManager::install("AUCell")

suppressPackageStartupMessages({
  library(Matrix)
  library(SingleCellExperiment)
  library(scuttle)
  library(scater)
  library(scran)
  library(batchelor)
  library(scDblFinder)
  library(celldex)
  library(SingleR)
  library(AUCell)
  library(EnsDb.Hsapiens.v86)
  library(AnnotationDbi)
  library(igraph)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

set.seed(123)

base_dir   <- "I:/ข้าวหอม (CAFs)/single cell RNA seq/GSE236738/GSE236738_RAW"
output_dir <- file.path(dirname(base_dir), "SingleCell_Analysis")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

samples <- c("GSM7574777_FXW", "GSM7574778_FXW2", "GSM7574779_SBJ",
             "GSM7574780_SBJ2", "GSM7574781_WGX", "GSM7574782_WGX2")

# เติมช่อง NA จากตาราง sample ของ GEO (ยืนยันแล้วเฉพาะ 3 ตัวแรก)
sample_info <- data.frame(
  Sample    = samples,
  patient   = c("Patient1", "Patient1", "Patient2", NA, NA, NA),
  treatment = c("TN", "CCRT", "TN", NA, NA, NA),
  stringsAsFactors = FALSE
)

GENES <- c("CTHRC1", "TNFAIP6", "ADAM12", "GREM1", "SULF1",
           "LAMA4", "COL5A2", "VCAM1", "SPARCL1")


REF_MARKERS <- list(
  Fibroblast  = c("COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRA"),
  Endothelial = c("PECAM1", "VWF", "CDH5", "PLVAP", "ESAM"),
  Epithelial  = c("EPCAM", "KRT8", "KRT18", "KRT19"),
  Immune      = c("PTPRC", "CD3E", "CD68", "LYZ"),
  B_cell      = c("MS4A1", "CD79A"),
  Plasma      = c("MZB1", "JCHAIN"),
  Mast        = c("TPSAB1", "CPA3", "KIT"),
  NK_T        = c("NKG7", "GNLY"),
  Pericyte    = c("RGS5", "MCAM", "ACTA2"),
  Cycling     = c("MKI67", "TOP2A")
)

# =====================================================
# 1. SingleCellExperiment
# =====================================================
sce_list <- list()

for (s in samples) {
  message("Reading sample: ", s)
  
  counts <- readMM(gzfile(file.path(base_dir, paste0(s, ".matrix.mtx.gz"))))
  barcodes <- read.delim(gzfile(file.path(base_dir, paste0(s, ".barcodes.tsv.gz"))),
                         header = FALSE, quote = "", comment.char = "")
  features <- read.delim(gzfile(file.path(base_dir, paste0(s, ".features.tsv.gz"))),
                         header = FALSE, quote = "", comment.char = "")
  
  stopifnot(nrow(counts) == nrow(features), ncol(counts) == nrow(barcodes))
  
  rownames(counts) <- make.unique(features[[2]])          # ชื่อยีน (symbol)
  colnames(counts) <- paste(s, barcodes[[1]], sep = "_")  # บาร์โค้ดขึ้นต้นด้วยชื่อตัวอย่าง
  
  sce_list[[s]] <- SingleCellExperiment(
    assays  = list(counts = as(counts, "CsparseMatrix")),
    rowData = DataFrame(ID = features[[1]], Symbol = features[[2]]),
    colData = DataFrame(Sample = rep(s, ncol(counts)))
  )
}

sce <- do.call(cbind, sce_list)
rm(sce_list); gc()

sce$patient   <- sample_info$patient[match(sce$Sample, sample_info$Sample)]
sce$treatment <- sample_info$treatment[match(sce$Sample, sample_info$Sample)]

location <- mapIds(EnsDb.Hsapiens.v86,
                   keys = rowData(sce)$ID,
                   column = "SEQNAME",
                   keytype = "GENEID",
                   multiVals = "first")
rowData(sce)$CHR <- location

saveRDS(sce, file = file.path(output_dir, "01_raw_merged_sce.rds"))
print(dim(sce))

# =====================================================
# 2. QC
# =====================================================
is_mito <- which(rowData(sce)$CHR == "MT")
if (length(is_mito) == 0) is_mito <- grep("^MT-", rownames(sce))

sce <- addPerCellQCMetrics(sce, subsets = list(Mito = is_mito))
qc_flags <- quickPerCellQC(colData(sce),
                           percent_subsets = "subsets_Mito_percent",
                           batch = sce$Sample)
sce$discard_qc <- qc_flags$discard

qc_table <- as.data.frame(table(Sample = sce$Sample, discard = sce$discard_qc))
write.csv(qc_table, file.path(output_dir, "02_qc_discard_counts.csv"), row.names = FALSE)

sce <- sce[, !sce$discard_qc]
sce <- sce[rowSums(counts(sce) > 0) >= 3, ]   
print(dim(sce))

# =====================================================
# 4. Normalization (size factor deconvolution)
# =====================================================
set.seed(123)
clust_norm <- quickCluster(sce, block = sce$Sample)
sce <- computeLibraryFactors(sce)   # library-size normalization
sce <- logNormCounts(sce)

# =====================================================
# 5. fastMNN
# =====================================================
dec  <- modelGeneVar(sce, block = sce$Sample)
hvgs <- getTopHVGs(dec, n = 2000)

mnn <- fastMNN(sce, batch = sce$Sample, subset.row = hvgs, d = 30,
               BSPARAM = BiocSingular::ExactParam())
corrected <- reducedDim(mnn, "corrected")
reducedDim(sce, "corrected") <- corrected[colnames(sce), , drop = FALSE]

# =====================================================
# 6. Clustering และ UMAP
# =====================================================
g <- buildSNNGraph(sce, k = 10, use.dimred = "corrected")
sce$cluster <- factor(igraph::cluster_louvain(g)$membership)
print(table(sce$cluster))

sce <- runUMAP(sce, dimred = "corrected")

# =====================================================
# 7. Marker of each cluster  AUC)
# =====================================================
markers <- scoreMarkers(sce, groups = sce$cluster, block = sce$Sample)

marker_tbl <- bind_rows(lapply(names(markers), function(cl) {
  df <- as.data.frame(markers[[cl]])
  df$gene <- rownames(df)
  df$cluster <- cl
  df
}))
write.csv(marker_tbl, file.path(output_dir, "07_all_cluster_markers.csv"), row.names = FALSE)

top_markers <- marker_tbl %>%
  filter(!grepl("^RP[SL]|^MT-", gene)) %>%
  group_by(cluster) %>%
  slice_max(order_by = mean.AUC, n = 30, with_ties = FALSE) %>%
  ungroup()

# =====================================================
# 8. cluster
ำ
# =====================================================
clusters <- levels(sce$cluster)

score_mat <- sapply(names(REF_MARKERS), function(ct) {
  sapply(clusters, function(cl) {
    g_cl <- top_markers$gene[as.character(top_markers$cluster) == cl]
    sum(g_cl %in% REF_MARKERS[[ct]])
  })
})

best_hits <- apply(score_mat, 1, max)
best_type <- colnames(score_mat)[apply(score_mat, 1, which.max)]

hpca <- celldex::HumanPrimaryCellAtlasData()
hvg_in_ref <- intersect(hvgs, rownames(hpca))
sr <- SingleR(test = as.matrix(logcounts(sce)[hvg_in_ref, ]),
              ref = hpca, labels = hpca$label.main,
              clusters = sce$cluster)

cl_table <- data.frame(
  cluster  = clusters,
  n_cells  = as.integer(table(sce$cluster)[clusters]),
  ref_hits = as.integer(best_hits),
  ref_call = ifelse(best_hits == 0, "Unassigned", best_type),
  stringsAsFactors = FALSE
) %>%
  left_join(
    top_markers %>%
      group_by(cluster) %>%
      summarise(top_genes = paste(head(gene, 10), collapse = ", "), .groups = "drop") %>%
      mutate(cluster = as.character(cluster)),
    by = "cluster"
  )
cl_table$singleR <- sr$pruned.labels[match(cl_table$cluster, rownames(sr))]
cl_table$cell_type <- cl_table$ref_call   # ตรวจ top_genes และ singleR ก่อนยืนยัน

write.csv(cl_table, file.path(output_dir, "08_cluster_celltype_table.csv"), row.names = FALSE)
print(cl_table)

sce$cell_type <- cl_table$cell_type[match(as.character(sce$cluster), cl_table$cluster)]

# =====================================================
# 9.AUCell
# =====================================================
gene_sets <- lapply(REF_MARKERS, function(g) intersect(g, rownames(sce)))
shared    <- names(which(table(unlist(gene_sets)) > 1))
gene_sets <- lapply(gene_sets, setdiff, shared)

rankings  <- AUCell_buildRankings(counts(sce), plotStats = FALSE, verbose = FALSE)
cell_aucs <- AUCell_calcAUC(gene_sets, rankings)
auc_mat   <- getAUC(cell_aucs)
sce$aucell_label <- rownames(auc_mat)[max.col(t(auc_mat), ties.method = "first")]

agree <- as.data.frame.matrix(table(cluster = sce$cluster, aucell = sce$aucell_label))
write.csv(agree, file.path(output_dir, "09_cluster_vs_aucell.csv"))
print(agree)

# =====================================================
# 10. Expression of the nine genes by cell type
# =====================================================
relabel <- c(
  "1"="NK_T", "2"="B_cell", "3"="Epithelial", "4"="Immune_unresolved",
  "5"="NK_T", "6"="Plasma", "7"="Plasma", "8"="Fibroblast",
  "9"="Myeloid", "10"="Mast", "11"="Unassigned", "12"="Unassigned",
  "13"="Endothelial", "14"="Epithelial", "15"="Immune_unresolved",
  "16"="Immune_unresolved", "17"="Pericyte", "18"="Unassigned",
  "19"="Epithelial", "20"="Plasma_like", "21"="Immune_unresolved",
  "22"="Epithelial", "23"="Interferon_immune", "24"="Epithelial",
  "25"="Unassigned", "26"="Erythrocyte", "27"="Immune_unresolved"
)
sce$cell_type <- unname(relabel[as.character(sce$cluster)])
stopifnot(!anyNA(sce$cell_type))
print(table(sce$cell_type))          # total must equal 42712

genes_use <- intersect(GENES, rownames(sce))
print(setdiff(GENES, genes_use))     # must be empty

gene_in_markers <- marker_tbl %>%
  filter(gene %in% GENES) %>%
  arrange(gene, desc(mean.AUC))
write.csv(gene_in_markers, file.path(output_dir, "10_nine_genes_as_cluster_markers.csv"),
          row.names = FALSE)

# One summary table, reused by every output below
lc <- logcounts(sce)[genes_use, , drop = FALSE]
ct <- sce$cell_type
summary_tbl <- do.call(rbind, lapply(genes_use, function(g) {
  x <- as.numeric(lc[g, ])
  data.frame(gene = g,
             cell_type = names(tapply(x, ct, mean)),
             mean_log_expr  = as.numeric(tapply(x, ct, mean)),
             pct_expressing = as.numeric(tapply(x > 0, ct, mean)) * 100,
             n_cells        = as.integer(tapply(x, ct, length)))
}))

# Fibroblast vs endothelial, epithelial and immune subsets (pericyte, unassigned, erythrocyte excluded)
immune_set <- c("Immune_unresolved", "Myeloid", "NK_T", "B_cell",
                "Plasma", "Plasma_like", "Mast", "Interferon_immune")
comp <- c("Endothelial", "Epithelial", immune_set)

spec <- do.call(rbind, lapply(genes_use, function(g) {
  m    <- summary_tbl[summary_tbl$gene == g, ]
  f    <- m[m$cell_type == "Fibroblast", ]
  mc   <- m[m$cell_type %in% comp, ]
  best <- mc[which.max(mc$mean_log_expr), ]
  data.frame(gene = g, fibro_mean = f$mean_log_expr, fibro_pct = f$pct_expressing,
             best_other = best$cell_type, best_other_mean = best$mean_log_expr,
             diff = f$mean_log_expr - best$mean_log_expr)
}))

# Expressed-in calls: at least 10% of cells and at least 50% of the fibroblast mean
calls <- do.call(rbind, lapply(genes_use, function(g) {
  m  <- summary_tbl[summary_tbl$gene == g, ]
  fm <- m$mean_log_expr[m$cell_type == "Fibroblast"]
  ok <- m[m$pct_expressing >= 10 & m$mean_log_expr >= 0.5 * fm, ]
  data.frame(gene = g, expressed_in = paste(ok$cell_type, collapse = ", "))
}))

# Per-patient fibroblast vs endothelial (cells without a patient label are dropped)
by_patient <- do.call(rbind, lapply(genes_use, function(g) {
  d <- data.frame(value = as.numeric(lc[g, ]), cell_type = ct, patient = sce$patient)
  d <- d[d$cell_type %in% c("Fibroblast", "Endothelial"), ]
  mu <- aggregate(value ~ patient + cell_type, data = d, FUN = mean)
  n  <- aggregate(value ~ patient + cell_type, data = d, FUN = length)
  data.frame(gene = g, patient = mu$patient, cell_type = mu$cell_type,
             mean_log_expr = mu$value, n_cells = n$value)
}))

write.csv(summary_tbl, file.path(output_dir, "10_expr_summary_v2.csv"), row.names = FALSE)
write.csv(spec,        file.path(output_dir, "10_fibroblast_specificity_v2.csv"), row.names = FALSE)
write.csv(calls,       file.path(output_dir, "10_expressed_in_calls_v2.csv"), row.names = FALSE)
write.csv(by_patient,  file.path(output_dir, "10_fibro_vs_endo_by_patient_v2.csv"), row.names = FALSE)
# =====================================================
# 11. Pic
# =====================================================
top3 <- top_markers %>%
  group_by(cluster) %>%
  slice_max(order_by = mean.AUC, n = 3, with_ties = FALSE) %>%
  pull(gene) %>% unique()

ggsave(file.path(output_dir, "11_dotplot_top_markers.pdf"),
       plotDots(sce, features = top3, group = "cluster") +
         theme(axis.text.x = element_text(angle = 90, hjust = 1)),
       width = 14, height = 20)

ggsave(file.path(output_dir, "11_dotplot_9genes_celltype.pdf"),
       plotDots(sce, features = genes_use, group = "cell_type") +
         labs(title = "Candidate stroma-associated genes by cell type",
              x = "Cell type", y = "Gene",
              size = "Fraction of cells expressing",
              colour = "Mean log-normalized expression") +
         theme(axis.text.x = element_text(angle = 45, hjust = 1)),
       width = 11, height = 5)

ggsave(file.path(output_dir, "11_umap_celltype.pdf"),
       plotUMAP(sce, colour_by = "cell_type", text_by = "cell_type"),
       width = 7, height = 6)

# =====================================================
# 12.SAVE
# =====================================================
saveRDS(sce, file.path(output_dir, "12_annotated_sce.rds"))
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))



# =====================================================
# Sensitivity analysis
# =====================================================

# (A) Expressed-in thresholds: % cells and fraction of fibroblast mean
pct_grid  <- c(5, 10, 20)
frac_grid <- c(0.3, 0.5, 0.7)

sens <- do.call(rbind, lapply(genes_use, function(g) {
  m  <- summary_tbl[summary_tbl$gene == g, ]
  fm <- m$mean_log_expr[m$cell_type == "Fibroblast"]
  do.call(rbind, lapply(pct_grid, function(p) {
    do.call(rbind, lapply(frac_grid, function(f) {
      ok <- m[m$pct_expressing >= p & m$mean_log_expr >= f * fm, ]
      data.frame(gene = g, pct_threshold = p, frac_threshold = f,
                 expressed_in = paste(ok$cell_type, collapse = ", "),
                 fibro_called = "Fibroblast" %in% ok$cell_type,
                 endo_called  = "Endothelial" %in% ok$cell_type,
                 pericyte_called = "Pericyte" %in% ok$cell_type)
    }))
  }))
}))
write.csv(sens, file.path(output_dir, "10_threshold_sensitivity.csv"), row.names = FALSE)

threshold_stability <- sens %>%
  group_by(gene) %>%
  summarise(settings = n(),
            fibro_called_in    = sum(fibro_called),
            endo_called_in     = sum(endo_called),
            pericyte_called_in = sum(pericyte_called),
            .groups = "drop")
print(threshold_stability)

# (B) Comparator sets for the fibroblast difference
comp_sets <- list(
  primary          = c("Endothelial", "Epithelial", immune_set),
  with_pericyte    = c("Endothelial", "Epithelial", "Pericyte", immune_set),
  endothelial_only = "Endothelial"
)
comp_sets$with_unassigned <- c("Endothelial", "Epithelial", immune_set, "Unassigned")
comp_sens <- do.call(rbind, lapply(names(comp_sets), function(nm) {
  cs <- comp_sets[[nm]]
  do.call(rbind, lapply(genes_use, function(g) {
    m  <- summary_tbl[summary_tbl$gene == g, ]
    fm <- m$mean_log_expr[m$cell_type == "Fibroblast"]
    mc <- m[m$cell_type %in% cs, ]
    data.frame(comparator = nm, gene = g, fibro_mean = fm,
               best_other = mc$cell_type[which.max(mc$mean_log_expr)],
               best_other_mean = max(mc$mean_log_expr),
               diff = fm - max(mc$mean_log_expr))
  }))
}))
write.csv(comp_sens, file.path(output_dir, "10_comparator_sensitivity.csv"), row.names = FALSE)
print(reshape(comp_sens[, c("comparator", "gene", "diff")],
              idvar = "gene", timevar = "comparator", direction = "wide"))
