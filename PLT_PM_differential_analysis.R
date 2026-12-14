# PLT-PM: Differential proteomic analysis
# Method: edgeR normalization and limma-voom linear modeling.
# This script reproduces the analysis logic of the supplied original script.
# Input: a preprocessed, tab-delimited protein abundance matrix with protein
# identifiers in the first column and six sample columns (three per group).
# Missing-value preprocessing is not implemented in this script.
# Zero values in the input are passed unchanged to DGEList and voom.
#
# Required packages:
# BiocManager::install(c("edgeR", "limma"))
# install.packages(c("ggplot2", "ggrepel"))
#
# Usage: edit the configuration below and run with Rscript.

library(edgeR)
library(limma)
library(ggplot2)
library(ggrepel)

# 1. Configuration ---------------------------------------------------------

input_file <- "1_Data_Per/2_Output/lysosome_RawData_Pre.txt"
output_dir <- "2_Difference/2_Output"
analysis_name <- "lysosome_RawData_Pre"
sample_columns <- 1:6
# The first three samples are IP; the last three are controls.
# For another comparison, verify sample order and edit these labels.
group <- factor(rep(c("IP", "Ctrl"), each = 3))
logFC_cutoff <- log2(2)
p_cutoff <- 0.05

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Import preprocessed protein abundances --------------------------------

abundance <- read.table(input_file, sep = "\t", header = TRUE, row.names = 1)
if (ncol(abundance) < max(sample_columns)) {
  stop("The input matrix does not contain all specified sample columns.")
}
data10 <- abundance[, sample_columns, drop = FALSE]
if (!all(vapply(data10, is.numeric, logical(1))) ||
    any(!is.finite(as.matrix(data10))) || any(data10 < 0)) {
  stop("The selected abundance columns must contain finite, nonnegative numbers.")
}

# 3. Normalization and design matrix ---------------------------------------
# The original workflow applies edgeR count-oriented methods to protein
# abundance values. This choice is retained for historical reproducibility.

dge <- DGEList(counts = data10, group = group)
dge$samples$lib.size <- colSums(dge$counts)
dge <- calcNormFactors(dge)

design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)
rownames(design) <- colnames(data10)

# Retain the second normalization-factor calculation from the original code.
dge <- calcNormFactors(dge)

# 4. Differential proteomic analysis --------------------------------------

v <- voom(dge, design, normalize.method = "quantile")
fit <- lmFit(v, design)
contrast_name <- paste(rev(levels(group)), collapse = "-")
contrast_matrix <- makeContrasts(contrasts = contrast_name, levels = design)
fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)

# P.Value: nominal moderated-test P value.
# adj.P.Val: Benjamini-Hochberg-adjusted P value.
results <- topTable(fit2, coef = contrast_name, n = Inf, adjust.method = "BH")
results <- na.omit(results)

# 5. Candidate selection and export ---------------------------------------
# Preserve the original exploratory selection criteria: nominal P < 0.05
# and absolute log2 fold change > 1. Adjusted P values are reported but are
# not used to assign the UP and DOWN categories in the original workflow.

down <- results$P.Value < p_cutoff & results$logFC < -logFC_cutoff
up <- results$P.Value < p_cutoff & results$logFC > logFC_cutoff
results$change <- ifelse(down, "DOWN", ifelse(up, "UP", "NOT"))
results$log10Pvalue <- -log10(results$P.Value)
results$ProteinName <- rownames(results)
print(table(results$change))

output_prefix <- file.path(output_dir, paste0(analysis_name, logFC_cutoff))
write.table(results, file = paste0(output_prefix, "_dif.txt"), sep = "\t")

# 6. Volcano plot ---------------------------------------------------------
# The vertical axis displays nominal P values, not adjusted P values.

p1 <- ggplot(results, aes(x = logFC, y = log10Pvalue, colour = change)) +
  geom_point(alpha = 0.65, size = 2) +
  scale_color_manual(values = c(DOWN = "#546de5", NOT = "grey", UP = "#ff4757")) +
  geom_vline(xintercept = c(-logFC_cutoff, logFC_cutoff),
             linetype = 4, colour = "black", linewidth = 0.8) +
  geom_hline(yintercept = -log10(p_cutoff),
             linetype = 4, colour = "black", linewidth = 0.8) +
  labs(x = "log2 fold change", y = "-log10(nominal P value)",
       title = "Differential proteomic analysis") +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5),
        legend.position = "right", legend.title = element_blank())

p2 <- p1 + geom_text_repel(
  aes(label = ProteinName), size = 3,
  box.padding = unit(0.5, "lines"),
  point.padding = unit(0.8, "lines"),
  segment.color = "black", show.legend = FALSE
)

print(p1)
print(p2)
ggsave(paste0(output_prefix, "_volcano.pdf"), p1, width = 7, height = 6)
ggsave(paste0(output_prefix, "_volcano_labeled.pdf"), p2, width = 7, height = 6)

# 7. Record software environment ------------------------------------------

capture.output(sessionInfo(), file = paste0(output_prefix, "_sessionInfo.txt"))
