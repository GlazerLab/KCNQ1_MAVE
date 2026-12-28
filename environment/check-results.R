# Compare all regenerated values to the published reference tables.
root <- Sys.getenv("KCNQ1_ANALYSIS_DIR")
if (!nzchar(root)) root <- if (dir.exists("Analysis")) "Analysis" else "."
for (name in c("KCNQ1Scores_6.1.26.csv", "KCNQ1Scores2_6.1.26.csv")) {
  expected <- read.csv(file.path(root, name), stringsAsFactors = FALSE)
  result <- read.csv(file.path(root, "generated", name), stringsAsFactors = FALSE)
  stopifnot(nrow(result) == 13403L, !anyDuplicated(result$mutation),
            identical(names(result), names(expected)),
            sum(startsWith(names(result), "spliceai_")) == 5L)
  delta <- all.equal(expected, result, tolerance = 1e-12)
  if (!isTRUE(delta)) stop(name, " differs from the published table: ", paste(delta, collapse = " / "))
  message(name, " matches across ", nrow(result), " variants and ", ncol(result), " columns.")
}
stopifnot(sum(!is.na(result$llr)) == 12013L,
          identical(result$llr_category, expected$llr_category))
regions <- unique(result$region2[result$mut_type == "missense"])
stopifnot(setequal(regions, c("other_missense", "VSD_helix", "Pore_helix", "Cyto_helix")))
for (predictor in c("AlphaMissense", "CPT1", "VARITY_R_LOO")) {
  pdf <- file.path(root, "Validation", paste0("KCNQ1_", predictor, "_vs_MAVE.pdf"))
  stopifnot(file.exists(pdf), file.size(pdf) > 0)
  if (nzchar(Sys.which("pdfinfo"))) {
    info <- system2("pdfinfo", shQuote(pdf), stdout = TRUE, env = "LC_ALL=C")
    stopifnot(any(grepl("^Pages:[[:space:]]+7[[:space:]]*$", info)))
  }
}
message("Passed LLR, category, region and predictor figure checks.")
