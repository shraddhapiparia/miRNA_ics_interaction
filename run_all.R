# run_all.R
# Run the analysis pipeline in order using source() from the repository root.

out_dir <- "results"

# Script list (run in order). Batch QC is optional and requires batch metadata.
scripts <- c(
  "analysis/01_mirna_ics_interaction_modeling_and_replication.R",
  "analysis/02_mirna_cis_miR_QTL.R",
  "analysis/03_miR_gene_enrichment_pathways.R",
  "analysis/04_mediation_rs36047_miR584.R"
)

# Check entry-point references without requiring access to protected data.
for (f in scripts) {
  if (!file.exists(f)) stop("Script not found: ", f)
  parse(file = f)
}
if (identical(commandArgs(trailingOnly = TRUE), "--check")) {
  message("PASS: All main analysis scripts exist and parse.")
  quit(save = "no", status = 0)
}

# Input data directory checks. Individual scripts require additional files.
required_dirs <- c("data/CAMP", "data/CRA", "data/CAMP_NEW")
for (d in required_dirs) {
  if (!dir.exists(d)) stop("Required input directory missing: ", d)
}

# Create required output directories
output_dirs <- c(
  out_dir,
  file.path(out_dir, c("qc", "figures", "models", "meta",
                      "qtl", "mediation", "enrichment"))
)
for (d in output_dirs) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

message("Starting analysis pipeline...")
for (f in scripts) {
  message("[START] ", f, " — ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
  tryCatch(
    source(f),
    error = function(e) stop("Error in ", f, ": ", conditionMessage(e))
  )
  message("[END] ", f, " — ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
}
message("Pipeline complete.")
