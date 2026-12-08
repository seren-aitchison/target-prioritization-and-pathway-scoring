# Target Prioritization & Pathway Scoring in R

Reproducible R pipeline scoring **multi-evidence therapeutic targets** (`genetic evidence`, `perturbation viability`, `tractability`, and `safety liability`), auditing **weight-scheme rank sensitivity**, and running **pathway over-representation analysis**.

## Scientific Focus & Key Takeaways

* **Multi-Criteria Target Scoring:** Combines normalized functional/genetic evidence and chemical tractability while explicitly penalizing safety liability risk.
* **Weight & Pathway Sensitivity:** Tests Top-20 rank stability and Spearman concordance under alternative weighting priorities and evaluates pathway enrichment among high-priority targets.

## Pipeline Modules

* `scripts/run_all.R` — Runs all target prioritization scripts sequentially with timing and failure checks.
* `scripts/01_target_evidence_scoring.R` — Computes multi-evidence target priority scores and exports top rankings (`results/target_priority_rankings.csv`, `results/top15_prioritized_targets.png`).
* `scripts/02_pathway_enrichment_and_score_sensitivity.R` — Audits weight sensitivity and pathway over-representation (`results/target_weight_sensitivity.csv`, `results/pathway_priority_enrichment.csv`, `results/pathway_priority_enrichment.png`).

## Methodological Safeguards & Caveats

* Rank-percentile normalization prevents single skewed metrics from dominating composite scores, while explicit weight-sensitivity checks test how rankings shift under different prior assumptions.
* Uses a structured multi-evidence target simulation to test scoring, sensitivity, and enrichment workflows reproducibly.

## Reproducibility

    Rscript scripts/run_all.R
