# Nombre Maria Granados Presa
# Fecha 21 Dec 2026
# Immunological response in neuroblastome cells treated with
# lipophilic and ethanolic fungal extracts (2 parallel treatment comparison)
# DEG and Functional enrichment analysis

BiocManager::install(c("limma", "edgeR"), force = TRUE, update = FALSE, ask = FALSE)

if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("dplyr")
BiocManager::install("org.Hs.eg.db")

library(edgeR)
library(clusterProfiler)
library(ReactomePA)
library(org.Hs.eg.db)
library(dplyr)
library(limma)

# 1. Read matrix
raw_df <- read.delim("~/Library/CloudStorage/OneDrive-UVG/research_UVG/cancer_researchUVG/7TK4C4-expression-matrix.tsv", check.names = FALSE)

# 2. Filter matrix for counts and gene ID
counts <- raw_df %>%
  select(gene_id, ends_with("_count"))
View(counts)
save(counts,file = "immunocounts.tsv")

# Extract the sample number (1 to 48) and sort columns numerically
sample_nums <- as.numeric(gsub("7TK4C4_|_count", "", colnames(counts)))
counts <- counts[, order(sample_nums)]

# Verify the clean numeric order (1, 2, 3... up to 48)
print(colnames(counts))


# Set Ensembl IDs as row names (removing version suffixes if present)
rownames(counts) <- sub("\\..*", "", counts$gene_id)
counts$gene_id <- NULL

# Round fractional counts to integers for edgeR
counts <- round(counts)

# Confirm row names look like ENSG00000... and columns are 1 to 48
head(rownames(counts))




# Assign groups
group <- factor(c(
  rep("Ctrl_6h", 6),     # 1-6
  rep("Veh_6h", 6),      # 7-12
  rep("Etoh_6h", 6),     # 13-18
  rep("Lipo_6h", 5),     # 19, 20, 22, 23, 24 (sample 21 missing)
  rep("Ctrl_24h", 6),    # 25-30
  rep("Veh_24h", 6),     # 31-36
  rep("Etoh_24h", 6),    # 37-42
  rep("Lipo_24h", 6)     # 43-48
))


# 4. Fit global edgeR model
y <- DGEList(counts = counts, group = group)
y <- y[filterByExpr(y), , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)

design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)

y <- estimateDisp(y, design)
fit <- glmQLFit(y, design)

# 5. Define contrasts (Extracts vs. Vehicle + Extract vs. Extract at 6h and 24h)
contrasts <- makeContrasts(
  Lipo_vs_Veh_6h   = Lipo_6h  - Veh_6h,
  Etoh_vs_Veh_6h   = Etoh_6h  - Veh_6h,
  Lipo_vs_Etoh_6h  = Lipo_6h  - Etoh_6h,
  Lipo_vs_Veh_24h  = Lipo_24h - Veh_24h,
  Etoh_vs_Veh_24h  = Etoh_24h - Veh_24h,
  Lipo_vs_Etoh_24h = Lipo_24h - Etoh_24h,
  levels = design
  )


# 6. Immune pathway filter keywords with strict word boundaries (\\b)
# Prevents partial substring matches like "cytokinesis" (from "cytokine") 
# or "neural crest cell" / "dependent cell" (from "T cell")
raw_keywords <- c(
  "immune", "immunity", "cytokine", "cytokines", "chemokine", "chemokines",
  "interferon", "interferons", "interleukin", "interleukins",
  "leukocyte", "leukocytes", "lymphocyte", "lymphocytes",
  "T cell", "T cells", "T-cell", "T-helper",
  "B cell", "B cells", "B-cell",
  "macrophage", "macrophages", "neutrophil", "neutrophils", "dendritic",
  "antigen", "antigens", "MHC", "toll-like", "NF-kappaB", "NF-kB", "TNF", "TNFR1", "TNFR2",
  "complement", "inflammatory", "anti-inflammatory", "inflammation",
  "innate", "adaptive", "hematopoietic"
)

inmuno_keywords <- paste0("\\b(", paste(raw_keywords, collapse = "|"), ")\\b")


# 7. Automated GSEA function 
run_immune_gsea <- function(name_contrast) {
  message("Running GSEA for: ", name_contrast)
  
  # Differential expression & ranking statistic
  qlf <- glmQLFTest(fit, contrast = contrasts[, name_contrast])
  res <- topTags(qlf, n = Inf)$table
  res$rank_metric <- sign(res$logFC) * sqrt(pmax(res$F, 0))
  res$ENSEMBL <- rownames(res)
  
  # Convert Ensembl to Entrez
  ids <- bitr(res$ENSEMBL, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  df_merged <- inner_join(res, ids, by = "ENSEMBL") %>%
    group_by(ENTREZID) %>%
    slice_max(order_by = abs(rank_metric), n = 1, with_ties = FALSE) %>%
    ungroup()
  
  geneList <- sort(setNames(df_merged$rank_metric, df_merged$ENTREZID), decreasing = TRUE)
  
  # GO-BP + Wang simplify (cutoff 0.7)
  gse_go <- gseGO(geneList = geneList, OrgDb = org.Hs.eg.db, ont = "BP",
                  minGSSize = 10, maxGSSize = 500, pvalueCutoff = 0.05, pAdjustMethod = "BH", verbose = FALSE)
  gse_go_simp <- simplify(gse_go, cutoff = 0.7, by = "p.adjust", select_fun = min, measure = "Wang")
  gse_go_simp <- setReadable(gse_go_simp, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  
  # KEGG
  gse_kegg <- gseKEGG(geneList = geneList, organism = "hsa",
                      minGSSize = 10, maxGSSize = 500, pvalueCutoff = 0.05, pAdjustMethod = "BH", verbose = FALSE)
  gse_kegg <- setReadable(gse_kegg, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  
  # Reactome
  gse_react <- gsePathway(geneList = geneList, organism = "human",
                          minGSSize = 10, maxGSSize = 500, pvalueCutoff = 0.05, pAdjustMethod = "BH", verbose = FALSE)
  gse_react <- setReadable(gse_react, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  
  # Combine & filter for Immunology pathways
  df_go    <- as.data.frame(gse_go_simp) %>% mutate(Database = "GO-BP")
  df_kegg  <- as.data.frame(gse_kegg)    %>% mutate(Database = "KEGG")
  df_react <- as.data.frame(gse_react)   %>% mutate(Database = "Reactome")
  
  all_inmuno <- bind_rows(df_go, df_kegg, df_react) %>%
    filter(grepl(inmuno_keywords, Description, ignore.case = TRUE)) %>%
    mutate(Contrast = name_contrast)
  
  return(list(
    immune_table = all_inmuno,
    raw_objects  = list(GO = gse_go_simp, KEGG = gse_kegg, Reactome = gse_react)
  ))
}

# 8. Run across all 6 contrasts and save combined results to CSV
results_gsea <- lapply(colnames(contrasts), run_immune_gsea)
names(results_gsea) <- colnames(contrasts)

final_table_immune <- bind_rows(lapply(results_gsea, `[[`, "immune_table"))
write.csv(final_table_immune, "~/Library/CloudStorage/OneDrive-UVG/research_UVG/cancer_researchUVG/GSEA_immune_contrasts.csv", row.names = FALSE)
View(final_table_immune)  
