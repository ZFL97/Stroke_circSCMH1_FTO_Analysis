# --- Influence Score Calculation for Fto Gene ---
library(Seurat)
library(dplyr)

#  Quantify the impact of each cell type by weighting differential expression with cellular abundance and statistical significance.
# Verify presence of Fto gene in the dataset
if (!"Fto" %in% rownames(Stroke)) {
  stop("Target gene 'Fto' not found in the expression matrix.")
}

# Extract expression data and merge with metadata
Stroke@meta.data$Fto <- as.vector(Stroke@assays$RNA@data["Fto", ])
meta_data <- Stroke@meta.data
meta_data$ident <- Idents(Stroke)

# Calculate Differential Expression (Log2FC) and significance (p-value) per cell type
diff_exp_results <- meta_data %>%
  group_by(ident) %>%
  do({
    cell_type_data <- .
    if (length(unique(cell_type_data$Group)) < 2) {
      data.frame(cell_type = unique(cell_type_data$ident), log2FoldChange = NA, p_value = NA)
    } else {
      # Use t-test to evaluate expression difference between PT and Sham groups
      test_model <- t.test(Fto ~ Group, data = cell_type_data)
      data.frame(
        cell_type = unique(cell_type_data$ident),
        log2FoldChange = log2(mean(cell_type_data$Fto[cell_type_data$Group == "PT"]) / 
                                mean(cell_type_data$Fto[cell_type_data$Group == "Sham"])),
        p_value = test_model$p.value
      )
    }
  }) %>%
  filter(!is.na(log2FoldChange))

# Calculate cellular proportions and integrate with DE results
cell_proportions <- table(meta_data$ident) / nrow(meta_data)
diff_exp_results <- diff_exp_results %>%
  mutate(
    proportion = as.numeric(cell_proportions[as.character(cell_type)]),
    log_p_value = -log10(p_value)
  )

# Build a linear regression model to determine weighting coefficients
# This provides a statistical basis for the 'Influence Index' requested by reviewers
weight_model <- lm(log2FoldChange ~ proportion + log_p_value, data = diff_exp_results)
coeffs <- summary(weight_model)$coefficients

# Calculate the final Influence Score
diff_exp_results <- diff_exp_results %>%
  mutate(
    influence_score = coeffs["proportion", "Estimate"] * proportion + 
      coeffs["log_p_value", "Estimate"] * log_p_value
  ) %>%
  arrange(desc(influence_score))

# Export quantitative results for reporting
write.csv(diff_exp_results, "Fto_influence_score_results.csv", row.names = FALSE)