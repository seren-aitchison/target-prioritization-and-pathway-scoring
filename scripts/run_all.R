pipeline_scripts <- c(
  "scripts/01_target_evidence_scoring.R",
  "scripts/02_pathway_enrichment_and_score_sensitivity.R"
)

for (scr in pipeline_scripts) {
  message("=== Running: ", scr, " ===")
  t0 <- proc.time()
  status <- system2("Rscript", args = scr)
  elapsed <- (proc.time() - t0)[["elapsed"]]
  if (!identical(status, 0L)) {
    stop("Pipeline failed on script: ", scr, " (exit status ", status, ")", call. = FALSE)
  }
  message(sprintf("Completed %s in %.2fs\n", scr, elapsed))
}

message("All target prioritization and pathway scoring scripts completed successfully.")
