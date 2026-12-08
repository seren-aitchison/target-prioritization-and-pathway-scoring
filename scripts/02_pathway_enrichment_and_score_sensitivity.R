library(tidyverse)

dir.create("results", showWarnings = FALSE)
set.seed(42)

tgt_df <- read_csv("results/target_priority_rankings.csv", show_col_types = FALSE)

# Weight sensitivity across alternative weighting schemes
weight_schemes <- tribble(
  ~scheme, ~w_gen, ~w_pert, ~w_tract, ~w_safe,
  "Balanced_Baseline", 0.35, 0.30, 0.25, -0.15,
  "Genetics_First",    0.50, 0.20, 0.20, -0.15,
  "Tractability_First", 0.20, 0.25, 0.45, -0.15
)

top20_base <- tgt_df %>% slice_head(n = 20L) %>% pull(target_id)

sens_tbl <- pmap_dfr(weight_schemes, function(scheme, w_gen, w_pert, w_tract, w_safe) {
  scored <- tgt_df %>%
    mutate(
      alt_score = w_gen * gen_norm + w_pert * pert_norm + w_tract * tract_norm + w_safe * safety_penalty,
      alt_rank = rank(-alt_score, ties.method = "min")
    ) %>%
    arrange(alt_rank)

  top20_alt <- scored %>% slice_head(n = 20L) %>% pull(target_id)
  overlap_n <- length(intersect(top20_base, top20_alt))
  rank_cor <- cor(tgt_df$composite_priority_score, scored$alt_score, method = "spearman")

  tibble(
    weighting_scheme = scheme,
    top20_overlap_with_baseline = overlap_n,
    top20_overlap_pct = round(overlap_n / 20 * 100, 1),
    spearman_rank_corr = round(rank_cor, 4)
  )
})

write_csv(sens_tbl, "results/target_weight_sensitivity.csv")
print(sens_tbl)

# Pathway-level enrichment of top-30 prioritized targets
top30_ids <- tgt_df %>% slice_head(n = 30L) %>% pull(target_id)
N_total <- nrow(tgt_df)
K_top <- length(top30_ids)

pathway_ora <- tgt_df %>%
  group_by(pathway) %>%
  summarise(
    pathway_size = n(),
    top_hits = sum(target_id %in% top30_ids),
    expected_hits = round(pathway_size * (K_top / N_total), 2),
    enrichment_ratio = round(top_hits / pmax(expected_hits, 0.01), 2),
    p_value = phyper(q = max(top_hits - 1L, 0L), m = pathway_size, n = N_total - pathway_size, k = K_top, lower.tail = FALSE),
    .groups = "drop"
  ) %>%
  mutate(fdr = round(p.adjust(p_value, method = "BH"), 4)) %>%
  arrange(p_value)

write_csv(pathway_ora, "results/pathway_priority_enrichment.csv")
print(pathway_ora)

p_pw <- ggplot(pathway_ora, aes(x = reorder(pathway, enrichment_ratio), y = enrichment_ratio, fill = -log10(pmax(p_value, 1e-12)))) +
  geom_col(width = 0.58) +
  geom_text(aes(label = sprintf("%.2fx (n=%d)", enrichment_ratio, top_hits)), hjust = -0.1, size = 3.4) +
  coord_flip(ylim = c(0, max(c(pathway_ora$enrichment_ratio, 2)) * 1.28)) +
  labs(
    title = "Pathway Over-Representation Among Top-30 Prioritized Targets",
    subtitle = "Hypergeometric test comparing pathway hits in top-30 tier against background target pool",
    x = "Biological Pathway",
    y = "Enrichment Ratio (Observed / Expected)",
    fill = "-log10(p)"
  ) +
  theme_minimal(base_size = 11)

ggsave("results/pathway_priority_enrichment.png", plot = p_pw, width = 8.2, height = 4.8, dpi = 300)
