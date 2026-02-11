library(ggplot2)

# Influence Score of Fto
ggplot(diff_exp_results, aes(x = reorder(cell_type, influence_score), y = influence_score, fill = log_p_value)) +
  geom_bar(stat = "identity") +
  coord_flip() + # Horizontal layout for readability
  labs(
    title = "Influence Score of Fto Expression in Different Cell Types",
    x = "Cell Type", y = "Influence Score", fill = "-log10(p-value)"
  ) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5))

# Raw Fto Expression Distribution
# Generates violin plots to show raw expression across clusters
ggplot(combined_data, aes(x = Group, y = Fto_expression, fill = Group)) +
  geom_violin(trim = FALSE) +
  geom_boxplot(width = 0.1, fill = "white") + # Integrated boxplot for statistical rigor
  labs(title = "Fto Expression: PT vs Sham", x = "Group", y = "Expression Level") +
  theme_minimal()