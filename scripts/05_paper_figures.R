# Unicode escapes in labels let R parse this script under non-UTF-8 Windows locales.
# Rebuild figures 5, 6 and 9 from the saved DESeq2 results and VST matrix.
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  Sys.setlocale("LC_CTYPE", "English_United States.utf8")
}
options(stringsAsFactors = FALSE)
.libPaths(c("library", .libPaths()))
suppressPackageStartupMessages({
  library(ggplot2)
  library(pheatmap)
  library(patchwork)
  library(ragg)
})

args <- commandArgs(trailingOnly = TRUE)
output <- if (length(args)) args[1] else "figures"
dir.create(output, recursive = TRUE, showWarnings = FALSE)
read_result <- function(name) read.csv(file.path("results", name), check.names = FALSE)
font <- if (Sys.info()[["sysname"]] == "Windows") "Microsoft YaHei" else "sans"
theme_set(theme_bw(base_size = 12, base_family = font) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"),
        plot.margin = margin(8, 12, 8, 12)))

export_figure <- function(stem, width, height, draw) {
  path <- file.path(output, stem)
  grDevices::cairo_pdf(paste0(path, ".pdf"), width, height, family = font)
  draw()
  grDevices::dev.off()
  ragg::agg_png(paste0(path, ".png"), width, height, units = "in", res = 300, background = "white")
  draw()
  grDevices::dev.off()
}

res <- read_result("DESeq2_all_results.csv")
valid <- is.finite(res$padj) & is.finite(res$log2FoldChange)
volcano <- res[valid, ]
volcano$class <- factor(volcano$direction, levels = c("Up", "Down", "Not significant"))
counts <- as.integer(table(volcano$class))
colors <- c(Up = "#C35B42", Down = "#3978A8", "Not significant" = "#A6A6A6")
volcano <- volcano[order(volcano$class == "Not significant", decreasing = TRUE), ]
p_volcano <- ggplot(volcano, aes(log2FoldChange, -log10(pmax(padj, 1e-100)), color = class)) +
  geom_point(size = 0.85, alpha = 0.68) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey43") +
  geom_hline(yintercept = -log10(.05), linetype = "dashed", color = "grey43") +
  scale_color_manual(values = colors, labels = paste0(c("\u4e0a\u8c03", "\u4e0b\u8c03", "\u672a\u8fbe\u8054\u5408\u9608\u503c"), "\uff08", counts, "\uff09")) +
  guides(color = guide_legend(override.aes = list(size = 2.6, alpha = 1))) +
  labs(title = "A  \u5dee\u5f02\u8868\u8fbe\u706b\u5c71\u56fe", x = "log\u2082 \u500d\u6570\u53d8\u5316\uff08\u80c1\u8feb\u7ec4\uff0f\u5bf9\u7167\u7ec4\uff09",
       y = "\u2212log\u2081\u2080\uff08\u6821\u6b63\u540e P \u503c\uff09", color = NULL) +
  theme(legend.position = "bottom")

ma <- res[is.finite(res$baseMean) & res$baseMean > 0 & is.finite(res$log2FoldChange), ]
ma$significant <- is.finite(ma$padj) & ma$padj < .05
ma <- ma[order(ma$significant), ]
p_ma <- ggplot(ma, aes(baseMean, log2FoldChange, color = significant)) +
  geom_point(size = 0.75, alpha = 0.64) +
  geom_hline(yintercept = 0, color = "grey38", linewidth = 0.35) +
  geom_hline(yintercept = c(-1, 1), linetype = "dashed", color = "grey43") +
  scale_x_log10(labels = scales::label_scientific(digits = 1)) +
  scale_color_manual(values = c("FALSE" = "#A6A6A6", "TRUE" = "#3978A8"), guide = "none") +
  labs(title = "B  MA \u56fe", x = "\u5e73\u5747\u6807\u51c6\u5316\u8ba1\u6570\uff08\u5bf9\u6570\u523b\u5ea6\uff09",
       y = "log\u2082 \u500d\u6570\u53d8\u5316")
combined <- p_volcano / p_ma
export_figure("05_volcano_MA", 7.2, 8.2, function() print(combined))
export_figure("05_volcano", 7.2, 4.1, function() print(p_volcano))
export_figure("06_MA", 7.2, 4.1, function() print(p_ma))

vst_table <- read_result("VST_expression.csv")
vst <- as.matrix(vst_table[, -1])
rownames(vst) <- vst_table[[1]]
top <- read_result("top50_heatmap_genes.csv")$gene_id
stopifnot(length(top) == 50L, all(top %in% rownames(vst)))
samples <- read.csv("results/samples_main.csv")
ann <- data.frame(group = factor(samples$condition, c("Control", "Stress"), c("\u5bf9\u7167", "\u80c1\u8feb")),
                  row.names = samples$sample_id)
names(ann) <- "\u5904\u7406\u7ec4"
heatmap_device <- tempfile(fileext = ".pdf")
grDevices::cairo_pdf(heatmap_device, 7.2, 9.1, family = font)
hm <- pheatmap(vst[top, , drop = FALSE], scale = "row",
  annotation_col = ann, annotation_colors = list("\u5904\u7406\u7ec4" = c("\u5bf9\u7167" = "#3978A8", "\u80c1\u8feb" = "#C35B42")),
  annotation_names_col = FALSE, display_numbers = FALSE, show_rownames = TRUE,
  fontsize_row = 9, fontsize_col = 10, fontfamily = font, border_color = NA,
  clustering_distance_rows = "euclidean", clustering_distance_cols = "euclidean",
  clustering_method = "complete",
  color = colorRampPalette(c("#3978A8", "white", "#C35B42"))(101),
  silent = TRUE)
grDevices::dev.off()
unlink(heatmap_device)
export_figure("07_top50_heatmap", 7.2, 9.1, function() {
  grid::grid.newpage()
  grid::grid.draw(hm$gtable)
})
write.csv(data.frame(heatmap_row = seq_along(top), gene_id = top[hm$tree_row$order]),
          file.path(output, "07_top50_heatmap_row_order.csv"), row.names = FALSE)

markers <- read_result("marker_gene_results.csv")
stopifnot(nrow(markers) == 16L, all(is.finite(markers$lfcSE)))
markers$lower95 <- markers$log2FoldChange - qnorm(.975) * markers$lfcSE
markers$upper95 <- markers$log2FoldChange + qnorm(.975) * markers$lfcSE
levels_status <- c("\u8fbe\u5230\u8054\u5408\u9608\u503c", "\u4ec5\u8fbe\u5230\u6821\u6b63\u540e P \u503c\u9608\u503c", "\u672a\u8fbe\u5230\u6821\u6b63\u540e P \u503c\u9608\u503c")
markers$status <- factor(ifelse(markers$direction != "Not significant", levels_status[1],
  ifelse(!is.na(markers$padj) & markers$padj < .05, levels_status[2], levels_status[3])), levels_status)
write.csv(markers[c("gene_id", "symbol", "log2FoldChange", "lfcSE", "lower95", "upper95", "padj", "direction")],
          file.path(output, "08_marker_effects_data.csv"), row.names = FALSE)
markers$symbol <- reorder(markers$symbol, markers$log2FoldChange)
p_effects <- ggplot(markers, aes(log2FoldChange, symbol, color = status, shape = status)) +
  geom_vline(xintercept = 0, color = "#4E4E4E", linewidth = 0.4) +
  geom_vline(xintercept = c(-1, 1), color = "grey55", linetype = "dashed", linewidth = 0.45) +
  geom_errorbar(aes(xmin = lower95, xmax = upper95), orientation = "y",
                width = 0.22, linewidth = 0.62) +
  geom_point(size = 2.6) +
  scale_color_manual(values = c("#A54932", "#2D6A98", "#62686D")) +
  scale_shape_manual(values = c(16, 17, 15)) +
  scale_x_continuous(breaks = -2:6) +
  labs(x = "log\u2082 \u500d\u6570\u53d8\u5316\uff08\u80c1\u8feb\u7ec4\uff0f\u5bf9\u7167\u7ec4\uff09", y = NULL, color = NULL, shape = NULL) +
  theme(panel.grid.major.y = element_blank(), legend.position = "bottom") +
  guides(color = guide_legend(ncol = 2))
export_figure("08_marker_effects", 7.2, 6.2, function() print(p_effects))
