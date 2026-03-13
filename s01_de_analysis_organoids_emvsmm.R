# ==============================================================================
# Paper: DE analysis EM (EMD6) vs MM (MMD10) organoids + ORA
# ==============================================================================
# Run from project root (setwd to folder containing 01_data, 02_results).
# Pipeline: load organoid metadata and Salmon counts -> collapse technical
# replicates by Stage and Donor -> DESeq2 (design ~ Donor + Stage) -> PCA,
# volcano, DE heatmap -> ORA (GO, KEGG, Reactome) and emapplots per direction.
# Output: 02_results/06_de_emvsmm_technical_paper_filter<min_count_threshold>/
# ==============================================================================

library(tximport)
library(readxl)
library(dplyr)
library(tibble)
library(EnsDb.Hsapiens.v86)
library(DESeq2)
library(ggplot2)
library(ggrepel)
library(pheatmap)
library(org.Hs.eg.db)
library(clusterProfiler)
library(enrichplot)
library(matrixStats)
library(writexl)
library(RColorBrewer)

alpha_threshold <- 0.05           # FDR threshold for DE and ORA
n_emapplot_terms <- 50            # Number of GO terms in emapplots
min_count_threshold <- 300L       # Count filter: >= this many counts in >= 50% of samples

# Paths relative to project root (fixed for the paper repo)
base_dir <- "."
data_dir <- file.path(base_dir, "data")
results_dir <- file.path(base_dir, "results")
metadata_path <- file.path(data_dir, "metadata_organoids_em_vs_mm.xlsx")
salmon_dir <- file.path(data_dir, "salmon_organoids")
output_dir <- file.path(results_dir, paste0("06_de_emvsmm_technical_paper_filter", min_count_threshold))
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------------------------
# Metadata: EMD6 and MMD10 only; collapse group = Stage_Donor
# ------------------------------------------------------------------------------
metadata <- read_excel(metadata_path)
if (!"Sample" %in% colnames(metadata)) colnames(metadata)[1] <- "Sample"
metadata <- metadata %>%
  filter(Stage %in% c("EMD6", "MMD10")) %>%
  mutate(Donor = factor(Donor), Stage = factor(Stage),
         Group = factor(paste(Stage, Donor, sep = "_")), Batch = factor(Batch)) %>%
  column_to_rownames("Sample")
metadata$Stage <- relevel(metadata$Stage, ref = "EMD6")

# Tximport: gene-level counts from Salmon
edb <- EnsDb.Hsapiens.v86
tx2gene <- transcripts(edb, columns = c("tx_id", "gene_id", "symbol"), return.type = "data.frame")
tx2gene_unique <- tx2gene[!duplicated(tx2gene$gene_id), c("gene_id", "symbol")]

files <- file.path(salmon_dir, rownames(metadata), "quant.sf")
names(files) <- rownames(metadata)
txi <- tximport(files, type = "salmon", tx2gene = tx2gene,
                countsFromAbundance = "lengthScaledTPM", ignoreTxVersion = TRUE)

# DESeq2: design ~ Donor + Stage; collapse technical replicates by Group (Stage_Donor)
dds <- DESeqDataSetFromTximport(txi, colData = metadata, design = ~ Donor + Stage)
dds <- estimateSizeFactors(dds)
dds_uncoll <- dds
dds <- collapseReplicates(dds, groupby = dds$Group)
dds <- estimateSizeFactors(dds)
nc <- counts(dds, normalized = TRUE)

# Gene filter: nonzero, nonzero variance, >= min_count_threshold in >= 50% of samples
keep <- rowSums(nc) > 0
nc <- nc[keep, ]
keep <- matrixStats::rowVars(nc) > 0.1
nc <- nc[keep, ]
min_samples <- ceiling(ncol(nc) * 0.5)

# Count cutoff histograms (exploratory)
min_counts_vec <- c(0, 10, 20, 30, 35, 40, 50, 100, 150, 200, 300, 400)
pdf(file.path(output_dir, "histogram_count_cutoffs.pdf"), width = 12, height = 9)
par(mfrow = c(3, 4))
for (mc in min_counts_vec) {
  filter_mc <- rowSums(nc >= mc) >= min_samples
  hist(log2(nc[filter_mc, ] + 1), main = paste("Min. counts", mc, "in >=", min_samples, "samples"))
}
par(mfrow = c(1, 1))
dev.off()

keep <- rowSums(nc >= min_count_threshold) >= min_samples
dds <- dds[rownames(nc)[keep], ]
dds <- DESeq(dds)

# Results: MMD10 vs EMD6 (positive log2FC = higher in MM)
res <- results(dds, contrast = c("Stage", "MMD10", "EMD6"), alpha = alpha_threshold)
res <- lfcShrink(dds, coef = "Stage_MMD10_vs_EMD6", type = "apeglm")
res_de <- as.data.frame(res) %>%
  rownames_to_column("gene_id") %>%
  left_join(tx2gene_unique, by = "gene_id") %>%
  mutate(gene_symbol = symbol) %>%
  select(gene_id, gene_symbol, log2FoldChange, lfcSE, pvalue, padj) %>%
  arrange(padj)

write_xlsx(list("MM_vs_EM" = res_de), file.path(results_dir, "de_results_em_vs_mm.xlsx"))
write.csv(res_de, file.path(results_dir, "de_results_em_vs_mm.csv"), row.names = FALSE)
sig_degs <- res_de %>% filter(!is.na(padj), padj < 0.05, abs(log2FoldChange) > 1)

# PCA: non-collapsed (all technical replicates)
dds_uncoll <- estimateSizeFactors(dds_uncoll)
nc_uncoll <- counts(dds_uncoll, normalized = TRUE)
keep0 <- rowSums(nc_uncoll) > 0
nc_uncoll <- nc_uncoll[keep0, ]
keepv <- matrixStats::rowVars(nc_uncoll) > 0.1
nc_uncoll <- nc_uncoll[keepv, ]
keep_uncoll <- rowSums(nc_uncoll >= min_count_threshold) >= ceiling(ncol(nc_uncoll) * 0.5)
dds_uncoll_filt <- dds_uncoll[rownames(nc_uncoll)[keep_uncoll], ]
vsd_pre <- vst(dds_uncoll_filt)
pca_data <- plotPCA(vsd_pre, intgroup = c("Stage", "Donor"), returnData = TRUE, ntop = nrow(assay(vsd_pre)))
pct <- round(100 * attr(pca_data, "percentVar"), 1)
donor_levs <- levels(factor(pca_data$Donor))
donor_labels <- setNames(paste("Donor", seq_along(donor_levs)), donor_levs)
donor_shapes <- setNames(c(16, 17, 15)[seq_along(donor_levs)], donor_levs)
ggplot(pca_data, aes(PC1, PC2, color = Stage, shape = Donor)) +
  geom_point(size = 5, alpha = 0.6) + theme_minimal() +
  labs(title = "PCA (all genes, non-collapsed)", x = paste0("PC1: ", pct[1], "%"), y = paste0("PC2: ", pct[2], "%"), color = "Stage", shape = "Donor") +
  scale_color_manual(labels = c("EMD6" = "Expansion Stage", "MMD10" = "Maturation Stage"), values = c("EMD6" = "#F2CA4F", "MMD10" = "#CC0033")) +
  scale_shape_manual(labels = donor_labels, values = donor_shapes)
ggsave(file.path(output_dir, "pca_allgenes_no_collapse.pdf"), width = 8, height = 6)

# PCA: collapsed
vsd <- vst(dds)
vst_mat <- assay(vsd)
pca_coll <- plotPCA(vsd, intgroup = c("Stage", "Donor"), returnData = TRUE, ntop = nrow(assay(vsd)))
pct_coll <- round(100 * attr(pca_coll, "percentVar"), 1)
donor_levs_coll <- levels(factor(pca_coll$Donor))
donor_labels_coll <- setNames(paste("Donor", seq_along(donor_levs_coll)), donor_levs_coll)
donor_shapes_coll <- setNames(c(16, 17, 15)[seq_along(donor_levs_coll)], donor_levs_coll)
ggplot(pca_coll, aes(PC1, PC2, color = Stage, shape = Donor)) +
  geom_point(size = 5, alpha = 0.6) + theme_minimal() +
  labs(title = "PCA (all genes, collapsed)", x = paste0("PC1: ", pct_coll[1], "%"), y = paste0("PC2: ", pct_coll[2], "%"), color = "Stage", shape = "Donor") +
  scale_color_manual(labels = c("EMD6" = "Expansion Stage", "MMD10" = "Maturation Stage"), values = c("EMD6" = "#F2CA4F", "MMD10" = "#CC0033")) +
  scale_shape_manual(labels = donor_labels_coll, values = donor_shapes_coll)
ggsave(file.path(output_dir, "pca_allgenes_collapsed.pdf"), width = 8, height = 6)

# Volcano plot (top 10 up/down by padj labelled)
volcano_df <- res_de %>%
  mutate(sig = case_when(!is.na(padj) & padj < 0.05 & log2FoldChange > 1 ~ "Up (MM)", !is.na(padj) & padj < 0.05 & log2FoldChange < -1 ~ "Down (EM)", TRUE ~ "NotSig"),
         neglog10padj = -log10(padj + 1e-300))
top10_up   <- volcano_df %>% filter(!is.na(padj), log2FoldChange > 1)  %>% arrange(padj) %>% slice_head(n = 10)
top10_down <- volcano_df %>% filter(!is.na(padj), log2FoldChange < -1) %>% arrange(padj) %>% slice_head(n = 10)
volcano_df <- volcano_df %>%
  mutate(label = case_when(gene_id %in% top10_up$gene_id   ~ ifelse(!is.na(gene_symbol) & gene_symbol != "", gene_symbol, gene_id),
                           gene_id %in% top10_down$gene_id ~ ifelse(!is.na(gene_symbol) & gene_symbol != "", gene_symbol, gene_id), TRUE ~ ""))
p_volcano <- ggplot(volcano_df, aes(log2FoldChange, neglog10padj, color = sig)) +
  geom_point(alpha = 0.6, size = 1.2) +
  geom_text_repel(data = subset(volcano_df, label != ""), aes(label = label), size = 3, max.overlaps = Inf, box.padding = 0.3, point.padding = 0.2, min.segment.length = 0, segment.color = "grey40") +
  scale_color_manual(values = c("Up (MM)" = "#D55E00", "Down (EM)" = "#0072B2", "NotSig" = "grey70")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey50") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
  theme_bw() + labs(title = "Volcano: MM vs EM", x = "log2 FC (MM vs EM)", y = "-log10(padj)")
ggsave(file.path(output_dir, "volcano_plot.pdf"), plot = p_volcano, width = 7, height = 5)

# Heatmap of DE genes (all significant genes)
donor_levs_hm <- levels(factor(colData(vsd)$Donor))
colors_for_annotations <- list(
  Stage = c("Expansion HOs" = alpha("#F2CA4F", 0.7), "Mature HOs" = alpha("#CC0033", 0.7)),
  Donor = setNames(c("#4059AD", "#6B9AC4", "#97D8C4")[seq_along(donor_levs_hm)], donor_levs_hm)
)
sig_degs_up <- sig_degs %>% filter(log2FoldChange > 1)
sig_degs_down <- sig_degs %>% filter(log2FoldChange < -1)
if (nrow(sig_degs) > 0) {
  vst_de <- vst_mat[rownames(vst_mat) %in% sig_degs$gene_id, , drop = FALSE]
  col_annot <- as.data.frame(colData(vsd)[, c("Stage", "Donor")])
  col_order <- order(col_annot$Stage, col_annot$Donor)
  col_annot_ordered <- col_annot[col_order, , drop = FALSE]
  col_annot_ordered$Stage <- factor(col_annot_ordered$Stage, levels = c("EMD6", "MMD10"),
                                    labels = c("Expansion HOs", "Mature HOs"))
  vst_de_ordered <- vst_de[, col_order, drop = FALSE]
  pdf(file.path(output_dir, "heatmap_de_genes.pdf"), width = 4, height = 12)
  pheatmap(vst_de_ordered,
           annotation_col = col_annot_ordered,
           annotation_names_col = FALSE,
           show_rownames = FALSE,
           show_colnames = FALSE,
           cluster_rows = TRUE,
           cluster_cols = FALSE,
           treeheight_row = 0,
           fontsize_col = 9,
           scale = "row",
           annotation_colors = colors_for_annotations,
           color = colorRampPalette(c("navy", "white", "firebrick3"))(100))
  dev.off()
}

# ------------------------------------------------------------------------------
# Pre-selected gene heatmap (EM vs MM) using genes_heatmap_clusters_organoids_emvsmm.xlsx
# ------------------------------------------------------------------------------
clusters_genes_file <- file.path(paper_input_dir, "genes_heatmap_clusters_organoids_emvsmm.xlsx")
gene_info <- read_excel(clusters_genes_file)
colnames(gene_info) <- tolower(trimws(colnames(gene_info)))
if ("gene name" %in% colnames(gene_info)) colnames(gene_info)[colnames(gene_info) == "gene name"] <- "symbol"
if ("gene" %in% colnames(gene_info)) colnames(gene_info)[colnames(gene_info) == "gene"] <- "symbol"
if ("function" %in% colnames(gene_info)) colnames(gene_info)[colnames(gene_info) == "function"] <- "cluster"
idx_cl <- which(tolower(names(gene_info)) == "cluster")[1]
if (!is.na(idx_cl)) names(gene_info)[idx_cl] <- "Cluster"
gene_info$symbol <- as.character(gene_info$symbol)
gene_info$Cluster <- as.character(gene_info$Cluster)

res_full <- results(dds, contrast = c("Stage", "MMD10", "EMD6"), alpha = alpha_threshold)
res_full <- as.data.frame(res_full) %>%
  tibble::rownames_to_column("gene_id") %>%
  dplyr::left_join(tx2gene_unique, by = "gene_id") %>%
  dplyr::mutate(symbol = .data$symbol)

res_de_pre <- dplyr::filter(res_full, !is.na(padj), padj < 0.05, abs(log2FoldChange) > 1)
de_annotated <- merge(res_de_pre, gene_info, by = "symbol", all = FALSE)

if (nrow(de_annotated) > 0) {
  de_annotated_unique <- de_annotated %>%
    dplyr::group_by(.data$symbol) %>%
    dplyr::arrange(dplyr::desc(.data$baseMean)) %>%
    dplyr::slice(1L) %>%
    dplyr::ungroup()
  de_annotated_unique <- as.data.frame(de_annotated_unique)
  rownames(de_annotated_unique) <- de_annotated_unique$symbol

  desired_gene_order_symbols <- gene_info$symbol[gene_info$symbol %in% de_annotated_unique$symbol]
  de_annotated_unique <- de_annotated_unique[desired_gene_order_symbols, , drop = FALSE]
  de_annotated_unique <- de_annotated_unique[!duplicated(de_annotated_unique$gene_id), , drop = FALSE]

  vst_mat_em <- assay(vsd)
  vst_subset <- vst_mat_em[de_annotated_unique$gene_id, , drop = FALSE]

  row_annot <- de_annotated_unique %>%
    dplyr::select(gene_id, padj, log2FoldChange, Cluster, symbol)
  row_annot <- as.data.frame(row_annot)
  rownames(row_annot) <- row_annot$gene_id

  col_annot_em <- as.data.frame(SummarizedExperiment::colData(vsd)[, c("Stage", "Donor")])
  col_annot_em$Donor <- factor(col_annot_em$Donor)
  levels(col_annot_em$Donor) <- paste0("Donor ", seq_along(levels(col_annot_em$Donor)))
  col_annot_em$Stage <- factor(col_annot_em$Stage,
                               levels = c("EMD6", "MMD10"),
                               labels = c("Expansion HOs", "Mature HOs"))
  ordered_samples_em <- rownames(col_annot_em)[order(col_annot_em$Stage, col_annot_em$Donor)]
  vst_subset <- vst_subset[, ordered_samples_em, drop = FALSE]
  col_annot_em <- col_annot_em[ordered_samples_em, , drop = FALSE]

  row_annot$Cluster_factor <- factor(
    row_annot$Cluster,
    levels = gtools::mixedsort(unique(row_annot$Cluster))
  )
  cluster_name_map <- c(
    "Cluster 1" = "Cell division and proliferation",
    "Cluster 2.1" = "Lipid transport and homeostasis",
    "Cluster 2.2" = "Lipid metabolism",
    "Cluster 3" = "Xenobiotic and steroid metabolism",
    "Cluster 4" = "Coagulation and hemostasis",
    "Cluster 5.1" = "ECM and tissue remodelling",
    "Cluster 5.2" = "Epithelial growth and development"
  )
  lv <- levels(row_annot$Cluster_factor)
  levels(row_annot$Cluster_factor) <- if (all(lv %in% names(cluster_name_map))) cluster_name_map[lv] else lv

  cluster_levels <- levels(row_annot$Cluster_factor)
  palette_cluster <- rep(
    c(
      alpha("#55A868", 0.5),
      alpha("#4C72B0", 0.5),
      alpha("#DD8452", 0.5),
      alpha("#C44E52", 0.5),
      alpha("#8172B2", 0.5),
      alpha("#6A4A4A", 0.5),
      alpha("#E27E8C", 0.5),
      alpha("#9370DB", 0.5),
      alpha("#20B2AA", 0.5)
    ),
    length.out = length(cluster_levels)
  )
  cluster_colors <- setNames(palette_cluster, cluster_levels)

  colors_for_annotations_em <- list(
    Stage = c("Expansion HOs" = alpha("#F2CA4F", 0.8),
              "Mature HOs" = alpha("#CC0033", 0.8)),
    Donor = c("Donor 1" = "#4059AD",
              "Donor 2" = "#6B9AC4",
              "Donor 3" = "#97D8C4"),
    Cluster_factor = cluster_colors
  )

  cluster_lengths <- rle(as.character(row_annot$Cluster_factor))$lengths
  gaps_between_clusters <- head(cumsum(cluster_lengths), -1)

  vst_subset_scaled <- t(scale(t(vst_subset)))

  pdf(file.path(output_dir, "heatmap_preselected_genes_emvsmm.pdf"), width = 8, height = 6)
  pheatmap(
    t(vst_subset_scaled),
    annotation_row = col_annot_em,
    annotation_col = row_annot %>% dplyr::select(Cluster_factor),
    labels_row = rownames(col_annot_em),
    labels_col = row_annot$symbol,
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    fontsize_row = 10,
    fontsize_col = 6,
    fontsize = 8,
    scale = "none",
    annotation_colors = colors_for_annotations_em,
    color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
    show_colnames = TRUE,
    cellwidth = 5,
    cellheight = 10,
    gaps_col = if (length(gaps_between_clusters) > 0) gaps_between_clusters else NULL,
    border_color = NA,
    main = "Horizontal Heatmap of Pre-selected Genes (EM vs MM)"
  )
  dev.off()
}

# ------------------------------------------------------------------------------
# ORA per direction (up/down in MM): GO BP, KEGG, Reactome, emapplots
# ------------------------------------------------------------------------------
ora_dir <- file.path(output_dir, "ora")
dir.create(ora_dir, showWarnings = FALSE)

run_ora <- function(sig_df, label, out_subdir) {
  if (nrow(sig_df) == 0) return(invisible(NULL))
  dir.create(out_subdir, showWarnings = FALSE)

  if (nrow(sig_df) >= 2) {
    vst_de <- vst_mat[rownames(vst_mat) %in% sig_df$gene_id, , drop = FALSE]
    col_annot_ora <- as.data.frame(colData(vsd)[, c("Stage", "Donor")])
    col_order_ora <- order(col_annot_ora$Stage, col_annot_ora$Donor)
    col_annot_ora <- col_annot_ora[col_order_ora, , drop = FALSE]
    col_annot_ora$Stage <- factor(col_annot_ora$Stage, levels = c("EMD6", "MMD10"), labels = c("Expansion HOs", "Mature HOs"))
    vst_de_ordered_ora <- vst_de[, col_order_ora, drop = FALSE]
    pdf(file.path(out_subdir, "heatmap_DEGs.pdf"), width = 4, height = 12)
    pheatmap(vst_de_ordered_ora, annotation_col = col_annot_ora, annotation_names_col = FALSE,
             show_rownames = FALSE, show_colnames = FALSE, cluster_rows = TRUE, cluster_cols = FALSE,
             treeheight_row = 0, fontsize_col = 9, scale = "row", annotation_colors = colors_for_annotations,
             color = colorRampPalette(c("navy", "white", "firebrick3"))(100))
    dev.off()
  }

  mapped <- bitr(sig_df$gene_id, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  if (nrow(mapped) == 0) return(invisible(NULL))

  go <- enrichGO(mapped$ENTREZID, OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = "BP",
                 pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2,
                 readable = TRUE, minGSSize = 10, maxGSSize = 500)
  if (nrow(go@result) > 0) {
    write_xlsx(go@result, file.path(out_subdir, "ORA_GO_BP_results.xlsx"))
    ggsave(file.path(out_subdir, "ORA_GO_dotplot.pdf"), dotplot(go, showCategory = min(20, nrow(go@result))) + ggtitle(label), width = 12, height = 10)
    if (nrow(go@result) >= 2) {
      go@result <- go@result[order(go@result$p.adjust), ]
      save_emapplot <- function(go_source, n_terms, out_file, title_suffix) {
        n_take <- min(n_terms, nrow(go_source@result))
        if (n_take < 2) return(invisible(NULL))
        emap_df <- as.data.frame(go_source@result[seq_len(n_take), , drop = FALSE])
        emap_df$Description <- as.character(emap_df$Description)
        top_ids <- emap_df$ID
        geneSets_sub <- go_source@geneSets[intersect(top_ids, names(go_source@geneSets))]
        go_emap <- new("enrichResult", result = emap_df, pvalueCutoff = go_source@pvalueCutoff, pAdjustMethod = go_source@pAdjustMethod,
                       qvalueCutoff = go_source@qvalueCutoff, organism = go_source@organism, ontology = go_source@ontology,
                       gene = go_source@gene, keytype = go_source@keytype, universe = go_source@universe,
                       gene2Symbol = go_source@gene2Symbol, geneSets = geneSets_sub, readable = go_source@readable)
        go_sim <- pairwise_termsim(go_emap)
        pdf(out_file, width = 14, height = 12)
        print(emapplot(go_sim, showCategory = n_take, layout = "nicely", color = "p.adjust", cex_line = 0.5) + ggtitle(paste(label, "-", n_take, "terms", title_suffix)))
        dev.off()
      }
      save_emapplot(go, n_emapplot_terms, file.path(out_subdir, paste0("ORA_GO_emapplot_top", n_emapplot_terms, "_unsimplified.pdf")), "(unsimplified)")
      go_simp <- tryCatch(clusterProfiler::simplify(go, cutoff = 0.7, by = "p.adjust", select_fun = min), error = function(e) NULL)
      if (!is.null(go_simp) && nrow(go_simp@result) >= 2) {
        go_simp@result <- go_simp@result[order(go_simp@result$p.adjust), ]
        write_xlsx(go_simp@result, file.path(out_subdir, "ORA_GO_BP_results_simplified.xlsx"))
        save_emapplot(go_simp, n_emapplot_terms, file.path(out_subdir, paste0("ORA_GO_emapplot_top", n_emapplot_terms, "_simplified.pdf")), "(simplified)")
      }
    }
  }
  if (requireNamespace("ReactomePA", quietly = TRUE)) {
    rpa <- ReactomePA::enrichPathway(mapped$ENTREZID, organism = "human", pvalueCutoff = 0.05, pAdjustMethod = "BH", qvalueCutoff = 0.2, minGSSize = 10, maxGSSize = 500, readable = TRUE)
    if (nrow(rpa@result) > 0) {
      write_xlsx(rpa@result, file.path(out_subdir, "ORA_Reactome_results.xlsx"))
      ggsave(file.path(out_subdir, "ORA_Reactome_dotplot.pdf"), dotplot(rpa, showCategory = min(20, nrow(rpa@result))) + ggtitle(label), width = 12, height = 10)
    }
  }
  invisible(NULL)
}

run_ora(sig_degs_up, "Upregulated in MM", file.path(ora_dir, "upregulated_MM"))
run_ora(sig_degs_down, "Downregulated in MM (up in EM)", file.path(ora_dir, "downregulated_MM"))

# Reproducibility: record R and package versions
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
