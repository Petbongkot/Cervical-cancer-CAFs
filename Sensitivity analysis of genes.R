# ============================================================
# Sensitivity analysis: are the 9 hub genes robust to threshold choices?
# Rule: gene passes if MM > mm_cut AND max(GS_Stromal, GS_CAF) > gs_cut
# ============================================================

setwd("I:/ข้าวหอม (CAFs)/Peter Langfelder and Steve Horvath (2208)/Sensitivity analysis")
library(readxl)

# 1) ตารางของทั้ง module (ยังไม่ได้คัด)
tabs <- list(
  GSE63514_lightcyan = read.csv(
    "I:/ข้าวหอม (CAFs)/Peter Langfelder and Steve Horvath (2208)/Sensitivity analysis/lightcyanLightcyan_Genes_GS_MM.csv"
  ),
  
  GSE63514_greenyellow = read.csv(
    "I:/ข้าวหอม (CAFs)/Peter Langfelder and Steve Horvath (2208)/Sensitivity analysis/greenyellow63514_Green_yellow_Genes_GS_MM.csv"
  ),
  
  GSE7803_greenyellow = read.csv(
    "I:/ข้าวหอม (CAFs)/Peter Langfelder and Steve Horvath (2208)/Sensitivity analysis/greenyellow7803_Green_yellow_Genes_GS_MM.csv"
  )
)


# 2) 9 ยีน แยกตาม module ที่มา
nine <- list(
  GSE63514_lightcyan   = c("TNFAIP6", "CTHRC1", "ADAM12", "GREM1", "SULF1", "LAMA4", "COL5A2"),
  GSE63514_greenyellow = c("VCAM1"),
  GSE7803_greenyellow  = c("SPARCL1")
)

# 3) ฟังก์ชันคัดยีน (กฎ OR ของสอง GS trait)
passes <- function(tab, mm_cut, gs_cut) {
  gs_max <- pmax(tab$GS_Stromal, tab$GS_CAF)
  tab$Gene[tab$MM > mm_cut & gs_max > gs_cut]
}

# 4) grid ของ threshold ที่จะทดสอบ
grid <- expand.grid(
  gs63 = c(0.3, 0.4, 0.5, 0.6),
  mm63 = c(0.5, 0.6, 0.7),
  gs78 = c(0.2, 0.3, 0.4, 0.5),
  mm78 = c(0.6, 0.7, 0.8)
)

# 5) ตารางต่อยีน: รอดกี่ % ของทุกชุดค่า
gene_tab <- data.frame(
  gene = unlist(nine, use.names = FALSE),
  set  = rep(names(nine), lengths(nine)),
  stringsAsFactors = FALSE
)

gene_tab$retained_pct <- sapply(seq_len(nrow(gene_tab)), function(j) {
  s <- gene_tab$set[j]; g <- gene_tab$gene[j]
  is63 <- startsWith(s, "GSE63514")
  hits <- sapply(seq_len(nrow(grid)), function(i) {
    mm <- if (is63) grid$mm63[i] else grid$mm78[i]
    gs <- if (is63) grid$gs63[i] else grid$gs78[i]
    g %in% passes(tabs[[s]], mm, gs)
  })
  100 * mean(hits)
})

# 6) จำนวนยีนที่รอดในแต่ละชุดค่า
grid$n_kept <- sapply(seq_len(nrow(grid)), function(i) {
  sum(sapply(seq_len(nrow(gene_tab)), function(j) {
    s <- gene_tab$set[j]
    is63 <- startsWith(s, "GSE63514")
    mm <- if (is63) grid$mm63[i] else grid$mm78[i]
    gs <- if (is63) grid$gs63[i] else grid$gs78[i]
    gene_tab$gene[j] %in% passes(tabs[[s]], mm, gs)
  }))
})

print(gene_tab)
print(summary(grid$n_kept))

out_dir <- "I:/ข้าวหอม (CAFs)/Peter Langfelder and Steve Horvath (2208)/Sensitivity analysis"
write.csv(
  gene_tab,
  file.path(out_dir, "sensitivity_per_gene.csv"),
  row.names = FALSE
)

write.csv(
  grid,
  file.path(out_dir, "sensitivity_grid.csv"),
  row.names = FALSE
)
