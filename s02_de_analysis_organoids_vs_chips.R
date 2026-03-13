# ==============================================================================
# Paper: DE analysis Organoid vs Chip + pre-selected gene heatmap
# ==============================================================================
# Run from project root (setwd to folder containing 01_data, 02_results).
# Pipeline: load metadata and Salmon counts -> collapse technical replicates ->
# PCA -> DE (design ~ PC1 + Source) -> volcano and DE heatmap -> ORA ->
# pre-selected gene heatmap from Excel gene list.
# Output: 02_results/05_de_organoid_chip_technical_paper/
# ==============================================================================

library(tximport)
library(readxl)
library(dplyr)
library(tibble)
library(EnsDb.Hsapiens.v86)
library(DESeq2)
library(ggplot2)
library(pheatmap)
library(org.Hs.eg.db)
library(clusterProfiler)
library(enrichplot)
library(matrixStats)
library(writexl)
library(gtools)
library(scales)

alpha_threshold <- 0.05           # FDR threshold for DE and ORA
min_count_threshold <- 10         # Count filter: >= this many counts in >= 50% of samples
n_emapplot_terms <- 50            # Number of GO terms in emapplots

# Paths relative to project root (fixed for the paper repo)
base_dir <- "."
data_dir <- file.path(base_dir, "data")
results_dir <- file.path(base_dir, "results")
salmon_organoids <- file.path(data_dir, "salmon_organoids")
salmon_chips <- file.path(data_dir, "salmon_chips")
metadata_organoid_path <- file.path(data_dir, "metadata_organoids_em_vs_mm.xlsx")
metadata_chip_path <- file.path(data_dir, "metadata_chips_all.xlsx")
output_dir <- file.path(results_dir, "05_de_organoid_chip_technical_paper")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------------------------
# Metadata and sample lists
# ------------------------------------------------------------------------------
metadata_organoid <- read_excel(metadata_organoid_path)
metadata_chip <- read_excel(metadata_chip_path)
colnames(metadata_organoid)[1] <- "Sample"
colnames(metadata_chip)[1] <- "Sample"
if ("Group" %in% colnames(metadata_organoid)) {
  colnames(metadata_organoid)[colnames(metadata_organoid) == "Group"] <- "ID"
}

# Keep organoids MM/MMD10 and chips "top"; drop rows without Donor
metadata_organoid <- metadata_organoid[grepl("MM", metadata_organoid$Stage, ignore.case = TRUE), ]
metadata_chip <- metadata_chip[grepl("top", metadata_chip$ID, ignore.case = TRUE), ]
metadata_organoid <- metadata_organoid[!is.na(metadata_organoid$Donor), ]
metadata_chip <- metadata_chip[!is.na(metadata_chip$Donor), ]

if (!"ID" %in% colnames(metadata_organoid)) metadata_organoid$ID <- metadata_organoid$Sample
if (!"ID" %in% colnames(metadata_chip)) metadata_chip$ID <- metadata_chip$Sample

organoid_files <- file.path(salmon_organoids, metadata_organoid$Sample, "quant.sf")
names(organoid_files) <- metadata_organoid$Sample
chip_files <- file.path(salmon_chips, metadata_chip$Sample, "quant.sf")
names(chip_files) <- metadata_chip$Sample

# Tximport: gene-level counts from Salmon
tx2gene <- transcripts(EnsDb.Hsapiens.v86,
                       columns = c("tx_id", "gene_id", "symbol"),
                       return.type = "data.frame")
tx2gene_unique <- tx2gene[!duplicated(tx2gene$gene_id), c("gene_id", "symbol")]

all_files <- c(organoid_files, chip_files)
txi <- tximport(all_files,
                type = "salmon",
                tx2gene = tx2gene,
                countsFromAbundance = "lengthScaledTPM",
                ignoreTxVersion = TRUE)

# Combined metadata: Source (Organoid/Chip), Donor, ID for collapse groups
metadata_organoid_clean <- metadata_organoid %>%
  mutate(Source = "Organoid", ID = paste(ID, Sample, sep = "_"))
metadata_chip_clean <- metadata_chip %>%
  mutate(Source = "Chip", ID = paste(ID, Sample, sep = "_"))

combined_metadata <- bind_rows(metadata_organoid_clean, metadata_chip_clean) %>%
  mutate(Donor = factor(Donor), Source = factor(Source))
if ("Batch" %in% colnames(combined_metadata)) combined_metadata$Batch <- NULL
combined_metadata$Source <- relevel(combined_metadata$Source, ref = "Organoid")

sample_to_id_map <- setNames(combined_metadata$ID, combined_metadata$Sample)
combined_metadata <- combined_metadata %>% column_to_rownames("ID")

mapped_ids <- sample_to_id_map[colnames(txi$counts)]
keep_cols <- !is.na(mapped_ids)
txi$counts <- txi$counts[, keep_cols, drop = FALSE]
txi$abundance <- txi$abundance[, keep_cols, drop = FALSE]
txi$length <- txi$length[, keep_cols, drop = FALSE]
mapped_ids <- mapped_ids[keep_cols]
colnames(txi$counts) <- colnames(txi$abundance) <- colnames(txi$length) <- mapped_ids

common_ids <- sort(intersect(colnames(txi$counts), rownames(combined_metadata)))
txi$counts <- txi$counts[, common_ids, drop = FALSE]
txi$abundance <- txi$abundance[, common_ids, drop = FALSE]
txi$length <- txi$length[, common_ids, drop = FALSE]
combined_metadata <- combined_metadata[common_ids, , drop = FALSE]

# Collapse technical replicates by Source and Donor
dds_coll_base <- DESeqDataSetFromTximport(txi, colData = combined_metadata, design = ~ Source)
group_coll <- paste0(colData(dds_coll_base)$Source, "_", colData(dds_coll_base)$Donor)
names(group_coll) <- rownames(colData(dds_coll_base))
dds_collapsed <- collapseReplicates(dds_coll_base, group = group_coll, renameCols = TRUE)

# PCA on non-collapsed data (all technical replicates)
dds_uncoll <- estimateSizeFactors(dds_coll_base)
nc_uncoll <- counts(dds_uncoll, normalized = TRUE)
keep0_uncoll <- rowSums(nc_uncoll) > 0
nc_uncoll_f <- nc_uncoll[keep0_uncoll, , drop = FALSE]
keepv_uncoll <- matrixStats::rowVars(nc_uncoll_f) > 0.1
nc_uncoll_f <- nc_uncoll_f[keepv_uncoll, , drop = FALSE]
min_samples_uncoll <- ceiling(ncol(nc_uncoll_f) * 0.5)
keep_expr_uncoll <- rowSums(nc_uncoll_f >= min_count_threshold) >= min_samples_uncoll
keep_genes_uncoll <- rownames(nc_uncoll_f)[keep_expr_uncoll]
dds_uncoll_filt <- dds_uncoll[keep_genes_uncoll, ]
vsd_uncoll <- vst(dds_uncoll_filt, blind = FALSE)
pca_uncoll <- prcomp(t(assay(vsd_uncoll)), center = TRUE, scale. = FALSE)
pct_var_uncoll <- setNames(round(100 * (pca_uncoll$sdev^2 / sum(pca_uncoll$sdev^2)), 1), paste0("PC", seq_along(pca_uncoll$sdev)))
pca_df_uncoll <- tibble(Sample = rownames(pca_uncoll$x), PC1 = as.numeric(pca_uncoll$x[, "PC1"]), PC2 = as.numeric(pca_uncoll$x[, "PC2"]))
meta_uncoll <- as.data.frame(SummarizedExperiment::colData(vsd_uncoll)) %>% rownames_to_column("Sample_ID") %>% select(Sample_ID, Donor, Source)
pca_df_uncoll <- left_join(pca_df_uncoll, meta_uncoll, by = c("Sample" = "Sample_ID"))
pca_df_uncoll$System <- factor(pca_df_uncoll$Source, levels = c("Organoid", "Chip"), labels = c("Mature HOs", "Liver-on-a-chip"))
p_pca_uncoll <- ggplot(pca_df_uncoll, aes(PC1, PC2, color = System, shape = Donor)) +
  geom_point(size = 5, alpha = 0.6) + theme_minimal() +
  labs(title = "PCA - all technical replicates (non-collapsed)",
       x = paste0("PC1: ", pct_var_uncoll["PC1"], "%"), y = paste0("PC2: ", pct_var_uncoll["PC2"], "%"),
       color = "System", shape = "Donor") +
  scale_color_manual(values = c("Mature HOs" = alpha("#CC0033", 0.7), "Liver-on-a-chip" = alpha("#8284F5", 0.7))) +
  scale_shape_manual(labels = c("Geni002" = "Donor 1", "Geni007" = "Donor 2", "Geni012" = "Donor 3", "Donor_1" = "Donor 1", "Donor_2" = "Donor 2", "Donor_3" = "Donor 3"),
                     values = c("Geni002" = 16, "Geni007" = 17, "Geni012" = 15, "Donor_1" = 16, "Donor_2" = 17, "Donor_3" = 15), na.value = 1)
ggsave(file.path(output_dir, "pca_plot_non_collapsed.pdf"), p_pca_uncoll, width = 8, height = 6)

# Gene filter and PCA on collapsed data
dds_collapsed <- estimateSizeFactors(dds_collapsed)
nc_coll <- counts(dds_collapsed, normalized = TRUE)
keep0 <- rowSums(nc_coll) > 0
nc_coll_f <- nc_coll[keep0, , drop = FALSE]
keepv <- matrixStats::rowVars(nc_coll_f) > 0.1
nc_coll_f <- nc_coll_f[keepv, , drop = FALSE]
min_samples_threshold <- ceiling(ncol(nc_coll_f) * 0.5)
keep_expr <- rowSums(nc_coll_f >= min_count_threshold) >= min_samples_threshold
keep_genes <- rownames(nc_coll_f)[keep_expr]
dds_collapsed_filt <- dds_collapsed[keep_genes, ]

# Count cutoff histograms (exploratory)
min_counts_vec <- c(0, 10, 20, 30, 35, 40, 50, 100, 150, 200, 300, 400)
pdf(file.path(output_dir, "histogram_count_cutoffs.pdf"), width = 12, height = 9)
par(mfrow = c(3, 4))
for (mc in min_counts_vec) {
  filter_mc <- rowSums(nc_coll_f >= mc) >= min_samples_threshold
  hist(log2(nc_coll_f[filter_mc, ] + 1), main = paste("Min. counts", mc, "in >=", min_samples_threshold, "samples"))
}
par(mfrow = c(1, 1))
dev.off()

vsd_collapsed <- vst(dds_collapsed_filt, blind = FALSE)
vst_mat_coll <- assay(vsd_collapsed)
pca_coll <- prcomp(t(vst_mat_coll), center = TRUE, scale. = FALSE)
pct_var_coll <- setNames(round(100 * (pca_coll$sdev^2 / sum(pca_coll$sdev^2)), 1), paste0("PC", seq_along(pca_coll$sdev)))
pc1_coll <- pca_coll$x[, "PC1"]

pca_df_coll <- tibble(Sample = names(pc1_coll), PC1 = as.numeric(pc1_coll), PC2 = as.numeric(pca_coll$x[, "PC2"]))
meta_df_coll <- as.data.frame(SummarizedExperiment::colData(vsd_collapsed)) %>% rownames_to_column("Sample_ID") %>% select(Sample_ID, Donor, Source)
pca_df_coll <- left_join(pca_df_coll, meta_df_coll, by = c("Sample" = "Sample_ID"))
pca_df_coll$System <- factor(pca_df_coll$Source, levels = c("Organoid", "Chip"), labels = c("Mature HOs", "Liver-on-a-chip"))
p_pca <- ggplot(pca_df_coll, aes(PC1, PC2, color = System, shape = Donor)) +
  geom_point(size = 5, alpha = 0.6) + theme_minimal() +
  labs(title = "PCA - collapsed technical replicates",
       x = paste0("PC1: ", pct_var_coll["PC1"], "%"), y = paste0("PC2: ", pct_var_coll["PC2"], "%"),
       color = "System", shape = "Donor") +
  scale_color_manual(values = c("Mature HOs" = alpha("#CC0033", 0.7), "Liver-on-a-chip" = alpha("#8284F5", 0.7))) +
  scale_shape_manual(labels = c("Geni002" = "Donor 1", "Geni007" = "Donor 2", "Geni012" = "Donor 3", "Donor_1" = "Donor 1", "Donor_2" = "Donor 2", "Donor_3" = "Donor 3"),
                     values = c("Geni002" = 16, "Geni007" = 17, "Geni012" = 15, "Donor_1" = 16, "Donor_2" = 17, "Donor_3" = 15), na.value = 1)
ggsave(file.path(output_dir, "pca_plot_collapsed.pdf"), p_pca, width = 8, height = 6)

# DE analysis: design ~ PC1 + Source (PC1 as covariate)
pc1_coll_scaled <- as.numeric(scale(pc1_coll[colnames(dds_collapsed_filt)], center = TRUE, scale = TRUE))
names(pc1_coll_scaled) <- colnames(dds_collapsed_filt)
SummarizedExperiment::colData(dds_collapsed_filt)$PC1 <- pc1_coll_scaled
design(dds_collapsed_filt) <- ~ PC1 + Source
dds_pc1 <- DESeq(dds_collapsed_filt)

coef_name <- grep("Source_Chip_vs_Organoid", resultsNames(dds_pc1), value = TRUE)
res_de <- results(dds_pc1, name = coef_name, alpha = alpha_threshold)
res_de <- lfcShrink(dds_pc1, coef = coef_name, type = "apeglm")
res_de <- res_de %>%
  as.data.frame() %>%
  rownames_to_column("gene_id") %>%
  left_join(tx2gene_unique, by = "gene_id") %>%
  mutate(gene_symbol = symbol) %>%
  select(gene_id, gene_symbol, log2FoldChange, lfcSE, pvalue, padj) %>%
  arrange(padj)

writexl::write_xlsx(list("Chip_vs_Organoid_PC1_covariate" = res_de), file.path(results_dir, "de_results_organoid_vs_chip_pc1.xlsx"))
write.csv(res_de, file.path(results_dir, "de_results_organoid_vs_chip_pc1.csv"), row.names = FALSE)

# Volcano plot
volcano_df <- res_de %>%
  mutate(neg_log10_padj = -log10(padj + 1e-300),
         sig = case_when(!is.na(padj) & padj < 0.05 & log2FoldChange > 1 ~ "Up",
                         !is.na(padj) & padj < 0.05 & log2FoldChange < -1 ~ "Down", TRUE ~ "NotSig"))
p_volcano <- ggplot(volcano_df, aes(x = log2FoldChange, y = neg_log10_padj, color = sig)) +
  geom_point(alpha = 0.6, size = 1.2) +
  scale_color_manual(values = c("Up" = "#D55E00", "Down" = "#0072B2", "NotSig" = "grey70")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey50") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
  theme_bw() + labs(title = "Volcano: Chip vs Organoid (~ PC1 + Source; collapsed tech reps)",
                    x = "log2 Fold Change (Chip vs Organoid)", y = "-log10(padj)")
ggsave(file.path(output_dir, "volcano_plot.pdf"), p_volcano, width = 7, height = 5)

# Heatmap of DE genes (padj < 0.05, |log2FC| > 1)
sig_degs <- res_de %>% filter(!is.na(padj), padj < 0.05, abs(log2FoldChange) > 1)
if (nrow(sig_degs) > 0) {
  vst_de <- vst_mat_coll[rownames(vst_mat_coll) %in% sig_degs$gene_id, , drop = FALSE]
  col_annot <- as.data.frame(colData(vsd_collapsed)[, c("Source", "Donor"), drop = FALSE])
  colnames(col_annot)[colnames(col_annot) == "Source"] <- "System"
  col_annot$System <- factor(col_annot$System, levels = c("Organoid", "Chip"), labels = c("Mature HOs", "Liver-on-a-chip"))
  colors_annot <- list(
    System = c("Mature HOs" = alpha("#CC0033", 0.7), "Liver-on-a-chip" = alpha("#8284F5", 0.7)),
    Donor = c("Donor_1" = "#4059AD", "Donor_2" = "#6B9AC4", "Donor_3" = "#97D8C4")
  )
  ordered_samples <- rownames(col_annot)[order(col_annot$System, col_annot$Donor)]
  vst_de_ordered <- vst_de[, ordered_samples, drop = FALSE]
  col_annot_ordered <- col_annot[ordered_samples, , drop = FALSE]
  pdf(file.path(output_dir, "heatmap_de_genes.pdf"), width = 4, height = 12)
  pheatmap(vst_de_ordered, annotation_col = col_annot_ordered, annotation_names_col = FALSE,
           show_rownames = FALSE, show_colnames = FALSE, cluster_rows = TRUE, cluster_cols = FALSE,
           treeheight_row = 0, fontsize_col = 9, scale = "row", annotation_colors = colors_annot,
           color = colorRampPalette(c("navy", "white", "firebrick3"))(100))
  dev.off()
}

# ------------------------------------------------------------------------------
# Pre-selected gene heatmap (gene list from Excel: columns symbol, Cluster)
# ------------------------------------------------------------------------------
clusters_genes_file <- file.path(data_dir, "genes_heatmap_clusters_organoid_chip.xlsx")
gene_info <- read_excel(clusters_genes_file)
colnames(gene_info) <- tolower(trimws(colnames(gene_info)))
if ("gene name" %in% colnames(gene_info)) colnames(gene_info)[colnames(gene_info) == "gene name"] <- "symbol"
if ("gene" %in% colnames(gene_info)) colnames(gene_info)[colnames(gene_info) == "gene"] <- "symbol"
if ("function" %in% colnames(gene_info)) colnames(gene_info)[colnames(gene_info) == "function"] <- "cluster"
idx_cl <- which(tolower(names(gene_info)) == "cluster")[1]
if (!is.na(idx_cl)) names(gene_info)[idx_cl] <- "Cluster"
gene_info$symbol <- as.character(gene_info$symbol)
gene_info$Cluster <- as.character(gene_info$Cluster)

res_full <- results(dds_pc1, name = coef_name)
res_full <- as.data.frame(res_full) %>% tibble::rownames_to_column("gene_id") %>%
  left_join(tx2gene_unique, by = "gene_id") %>% mutate(symbol = .data$symbol)
res_de_filtered <- dplyr::filter(res_full, !is.na(padj), padj < 0.05, abs(log2FoldChange) > 1)
de_annotated <- merge(res_de_filtered, gene_info, by = "symbol", all = FALSE)
de_annotated_unique <- de_annotated %>% group_by(.data$symbol) %>% arrange(dplyr::desc(.data$baseMean)) %>% slice(1L) %>% ungroup()
de_annotated_unique <- as.data.frame(de_annotated_unique)
rownames(de_annotated_unique) <- de_annotated_unique$symbol
desired_gene_order_symbols <- gene_info$symbol[gene_info$symbol %in% de_annotated_unique$symbol]
de_annotated_unique <- de_annotated_unique[desired_gene_order_symbols, , drop = FALSE]
de_annotated_unique <- de_annotated_unique[!duplicated(de_annotated_unique$gene_id), , drop = FALSE]

vst_mat <- assay(vsd_collapsed)
vst_subset <- vst_mat[de_annotated_unique$gene_id, , drop = FALSE]
row_annot <- de_annotated_unique %>% select(gene_id, padj, log2FoldChange, Cluster, symbol)
row_annot <- as.data.frame(row_annot)
rownames(row_annot) <- row_annot$gene_id

col_annot <- as.data.frame(SummarizedExperiment::colData(vsd_collapsed)[, c("Source", "Donor")])
colnames(col_annot)[colnames(col_annot) == "Source"] <- "System"
col_annot$Donor <- factor(col_annot$Donor)
levels(col_annot$Donor) <- paste0("Donor ", seq_along(levels(col_annot$Donor)))
col_annot$System <- factor(col_annot$System, levels = c("Organoid", "Chip"), labels = c("Mature HOs", "Liver-on-a-chip"))
ordered_samples <- rownames(col_annot)[order(col_annot$System, col_annot$Donor)]
vst_subset <- vst_subset[, ordered_samples, drop = FALSE]
col_annot <- col_annot[ordered_samples, , drop = FALSE]

row_annot$Cluster_factor <- factor(row_annot$Cluster, levels = gtools::mixedsort(unique(row_annot$Cluster)))
cluster_name_map <- c("Cluster 1" = "Cell division and proliferation", "Cluster 2.1" = "Lipid transport and homeostasis",
  "Cluster 2.2" = "Lipid metabolism", "Cluster 3" = "Xenobiotic and steroid metabolism",
  "Cluster 4" = "Coagulation and hemostasis", "Cluster 5.1" = "ECM and tissue remodelling", "Cluster 5.2" = "Epithelial growth and development")
lv <- levels(row_annot$Cluster_factor)
levels(row_annot$Cluster_factor) <- if (all(lv %in% names(cluster_name_map))) cluster_name_map[lv] else lv

cluster_levels <- levels(row_annot$Cluster_factor)
palette_cluster <- rep(c(alpha("#55A868", 0.5), alpha("#4C72B0", 0.5), alpha("#DD8452", 0.5), alpha("#C44E52", 0.5), alpha("#8172B2", 0.5), alpha("#6A4A4A", 0.5), alpha("#E27E8C", 0.5), alpha("#9370DB", 0.5), alpha("#20B2AA", 0.5)), length.out = length(cluster_levels))
cluster_colors <- setNames(palette_cluster, cluster_levels)
colors_for_annotations <- list(
  System = c("Mature HOs" = alpha("#CC0033", 0.8), "Liver-on-a-chip" = alpha("#8284F5", 0.8)),
  Donor = c("Donor 1" = "#4059AD", "Donor 2" = "#6B9AC4", "Donor 3" = "#97D8C4"),
  Cluster_factor = cluster_colors
)
cluster_lengths <- rle(as.character(row_annot$Cluster_factor))$lengths
gaps_between_clusters <- head(cumsum(cluster_lengths), -1)
vst_subset_scaled <- t(scale(t(vst_subset)))

pdf(file.path(output_dir, "heatmap_preselected_genes.pdf"), width = 14, height = 6)
pheatmap(t(vst_subset_scaled), annotation_row = col_annot, annotation_col = row_annot %>% select(Cluster_factor),
         labels_row = rownames(col_annot), labels_col = row_annot$symbol, cluster_rows = FALSE, cluster_cols = FALSE,
         fontsize_row = 10, fontsize_col = 6, fontsize = 8, scale = "none", annotation_colors = colors_for_annotations,
         color = colorRampPalette(c("navy", "white", "firebrick3"))(100), show_colnames = TRUE, cellwidth = 5, cellheight = 10,
         gaps_col = if (length(gaps_between_clusters) > 0) gaps_between_clusters else NULL, border_color = NA,
         main = "Horizontal Heatmap of Pre-selected Genes (Organoid vs Chip)")
dev.off()

# ------------------------------------------------------------------------------
# ORA (up- and downregulated in Chip separately): GO BP, KEGG, Reactome, emapplots
# ------------------------------------------------------------------------------
ora_dir <- file.path(output_dir, "ora")
dir.create(ora_dir, showWarnings = FALSE, recursive = TRUE)
sig_degs_up <- sig_degs %>% filter(log2FoldChange > 1)
sig_degs_down <- sig_degs %>% filter(log2FoldChange < -1)

write_ora_results <- function(df, path_base) {
  writexl::write_xlsx(df, paste0(path_base, ".xlsx"))
}

run_ora_for_direction <- function(sig_genes_df, direction_label, direction_dir) {
  if (nrow(sig_genes_df) == 0) return(invisible(NULL))
  dir.create(direction_dir, showWarnings = FALSE, recursive = TRUE)
  mapped_ora <- bitr(sig_genes_df$gene_id, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  if (is.null(mapped_ora) || nrow(mapped_ora) == 0) return(invisible(NULL))

  go_ora <- enrichGO(gene = mapped_ora$ENTREZID, OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = "BP",
                    pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2, readable = TRUE, minGSSize = 10, maxGSSize = 500)
  if (!is.null(go_ora) && nrow(go_ora@result) > 0) {
    write_ora_results(as.data.frame(go_ora@result), file.path(direction_dir, "ORA_GO_BP_results"))
    ggsave(file.path(direction_dir, "ORA_GO_dotplot.pdf"), dotplot(go_ora, showCategory = min(20, nrow(go_ora@result))) + ggtitle(paste("ORA - GO BP (", direction_label, ")")), width = 12, height = 10)
    if (nrow(go_ora@result) >= 2) {
      go_ora_sorted <- go_ora
      go_ora_sorted@result <- go_ora_sorted@result[order(go_ora_sorted@result$p.adjust), ]
      n_top_for_simplify <- min(200L, nrow(go_ora_sorted@result))
      go_subset <- go_ora_sorted
      go_subset@result <- go_ora_sorted@result[seq_len(n_top_for_simplify), , drop = FALSE]
      simplify_result <- tryCatch({
        go_for_emap <- clusterProfiler::simplify(go_subset, cutoff = 0.7, by = "p.adjust", select_fun = min)
        go_for_emap@result <- go_for_emap@result[order(go_for_emap@result$p.adjust), ]
        if (!is.null(go_for_emap)) write_ora_results(as.data.frame(go_for_emap@result), file.path(direction_dir, "ORA_GO_BP_results_simplified"))
        list(go_for_emap = go_for_emap, simplify_failed = FALSE)
      }, error = function(e) list(go_for_emap = go_subset, simplify_failed = TRUE))
      go_for_emap <- simplify_result$go_for_emap
      go_for_emap@result <- go_for_emap@result[order(go_for_emap@result$p.adjust), ]
      n_plot <- min(n_emapplot_terms, nrow(go_for_emap@result))
      if (n_plot >= 2) {
        go_emap_50 <- go_for_emap
        go_emap_50@result <- go_for_emap@result[seq_len(n_plot), , drop = FALSE]
        go_emap_50@geneSets <- go_for_emap@geneSets[intersect(go_emap_50@result$ID, names(go_for_emap@geneSets))]
        go_with_sim <- pairwise_termsim(go_emap_50)
        if (!is.null(go_with_sim@termsim) && length(go_with_sim@termsim) > 0) {
          emap_file <- file.path(direction_dir, paste0("ORA_GO_emapplot_top", n_emapplot_terms, if (simplify_result$simplify_failed) "_unsimplified" else "", ".pdf"))
          pdf(emap_file, width = 14, height = 12)
          print(emapplot(go_with_sim, showCategory = n_plot, layout = "nicely", color = "p.adjust", cex_line = 0.5) + ggtitle(paste("ORA - GO (", direction_label, ", top", n_plot, "terms)")))
          dev.off()
        }
      }
    }
  }
  if (requireNamespace("ReactomePA", quietly = TRUE)) {
    reactome_ora <- ReactomePA::enrichPathway(gene = mapped_ora$ENTREZID, organism = "human", pvalueCutoff = 0.05, pAdjustMethod = "BH", qvalueCutoff = 0.2, minGSSize = 10, maxGSSize = 500, readable = TRUE)
    if (!is.null(reactome_ora) && nrow(reactome_ora@result) > 0) {
      write_ora_results(as.data.frame(reactome_ora@result), file.path(direction_dir, "ORA_Reactome_results"))
      ggsave(file.path(direction_dir, "ORA_Reactome_dotplot.pdf"), dotplot(reactome_ora, showCategory = min(20, nrow(reactome_ora@result))) + ggtitle(paste("ORA - Reactome (", direction_label, ")")), width = 12, height = 10)
    }
  }
  invisible(NULL)
}

run_ora_for_direction(sig_degs_up, "upregulated in Chip", file.path(ora_dir, "upregulated"))
run_ora_for_direction(sig_degs_down, "downregulated in Chip", file.path(ora_dir, "downregulated"))

# Reproducibility: record R and package versions
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
