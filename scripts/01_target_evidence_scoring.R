library(tidyverse)

dir.create("results", showWarnings = FALSE)
set.seed(42)

n_targets <- 180L
pathways <- c("Cell_Cycle_Checkpoint", "DNA_Repair_DDR", "PI3K_AKT_Signaling", "Metabolic_Rewiring", "Immune_Modulation")

target_df <- tibble(
  target_id = sprintf("TGT_%03d", seq_len(n_targets)),
  pathway = sample(pathways, size = n_targets, replace = TRUE),
  genetic_association_z = pmax(0, rnorm(n_targets, mean = 1.6, sd = 1.2)),
  perturb_viability_effect = pmax(0, rnorm(n_targets, mean = 1.4, sd = 1.1)),
  tractability_score = runif(n_targets, min = 0.15, max = 0.98),
  safety_liability_risk = runif(n_targets, min = 0.05, max = 0.90)
) %>%
  mutate(
    # Rank-scaled evidence components (0 to 1) penalizing safety liability
    gen_norm = percent_rank(genetic_association_z),
    pert_norm = percent_rank(perturb_viability_effect),
    tract_norm = percent_rank(tractability_score),
    safety_penalty = safety_liability_risk,
    composite_priority_score = round(
      0.35 * gen_norm + 0.30 * pert_norm + 0.25 * tract_norm - 0.15 * safety_penalty,
      4
    )
  ) %>%
  arrange(desc(composite_priority_score))

write_csv(target_df, "results/target_priority_rankings.csv")
print(head(target_df %>% select(target_id, pathway, composite_priority_score, safety_liability_risk), 10))

p_top <- target_df %>%
  slice_head(n = 15L) %>%
  ggplot(aes(x = reorder(target_id, composite_priority_score), y = composite_priority_score, fill = pathway)) +
  geom_col(width = 0.65) +
  coord_flip() +
  labs(
    title = "Top 15 Prioritized Targets by Multi-Evidence Score",
    subtitle = "Combines genetic evidence, perturbation effect, and tractability minus safety liability",
    x = "Target ID",
    y = "Composite Priority Score",
    fill = "Pathway"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")

ggsave("results/top15_prioritized_targets.png", plot = p_top, width = 8.2, height = 5.2, dpi = 300)
