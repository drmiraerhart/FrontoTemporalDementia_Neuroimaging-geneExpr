library(ggplot2)
library(limma)
library(ggrepel)
library(dplyr)

# Create a function for generating a colored volcano plot based on limma results
limma_volcano_plot <- function(fit_contrast, plot_title = "Volcano Plot of Differential Gene Expression",
                               p_cutoff = 0.05, lfc_cutoff = 1, 
                               label_top_n = 10, label_genes = NULL) {
  
  # Extract results from the limma fit object
  results <- topTable(fit_contrast, number = Inf)
  
  # Perform decideTests to classify genes
  dt <- decideTests(fit_contrast, p.value = p_cutoff, lfc = lfc_cutoff)
  
  # Add the decideTests results to the main results table
  results$status <- dt[rownames(results), 1]  # Assuming we're looking at the first contrast
  
  # Convert status to a factor with descriptive labels
  results$status <- factor(results$status, 
                           levels = c(-1, 0, 1),
                           labels = c("Downregulated", "Not Significant", "Upregulated"))
  
  # Create a column for the gene labels
  results$gene_label <- ""
  
  # Label the top most significant up and down regulated genes
  if (!is.null(label_top_n) && label_top_n > 0) {
    # Top upregulated genes
    top_up <- results[results$status == "Upregulated", ] %>%
      arrange(adj.P.Val) %>%
      head(label_top_n)
    
    # Top downregulated genes
    top_down <- results[results$status == "Downregulated", ] %>%
      arrange(adj.P.Val) %>%
      head(label_top_n)
    
    # Combine and set labels
    top_genes <- c(rownames(top_up), rownames(top_down))
    results$gene_label[rownames(results) %in% top_genes] <- rownames(results)[rownames(results) %in% top_genes]
  }
  
  # Add any specific genes that the user wants to label
  if (!is.null(label_genes)) {
    valid_genes <- label_genes[label_genes %in% rownames(results)]
    results$gene_label[rownames(results) %in% valid_genes] <- rownames(results)[rownames(results) %in% valid_genes]
  }
  
  # Create the volcano plot
  p <- ggplot(results, aes(x = logFC, y = -log10(adj.P.Val), color = status)) +
    geom_point(alpha = 0.7, size = 1.5) +
    scale_color_manual(values = c("Downregulated" = "#7CC3F5", "Not Significant" = "gray", "Upregulated" = "#F57166")) +
    theme_minimal() +
    geom_hline(yintercept = -log10(p_cutoff), linetype = "dashed", color = "darkgrey") +
    geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dashed", color = "darkgrey") +
    labs(
      title = plot_title,
      x = "Log2 Fold Change",
      y = "-Log10 Adjusted P-value",
      color = "Expression Change"
    ) +
    theme(
      legend.position = "right",
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text = element_text(size = 10),
      axis.title = element_text(size = 12, face = "bold")
    )
  
  # Add labels for selected genes if there are any
  if (any(results$gene_label != "")) {
    p <- p + geom_text_repel(
      data = results[results$gene_label != "", ],
      aes(label = gene_label),
      max.overlaps = 30,
      box.padding = 0.5,
      point.padding = 0.3,
      size = 3
    )
  }
  
  # Add summary statistics to plot
  n_up <- sum(results$status == "Upregulated")
  n_down <- sum(results$status == "Downregulated")
  
  caption <- sprintf(
    "Upregulated: %d genes | Downregulated: %d genes | Not Significant: %d genes\nFDR < %.2f, |Log2FC| > %.1f",
    n_up, n_down, nrow(results) - n_up - n_down, p_cutoff, lfc_cutoff
  )
  
  p <- p + labs(caption = caption)
  
  return(p)
}