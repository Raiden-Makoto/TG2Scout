# Build Deliverable #3: concise, deterministic synthesis & TG2 gluten-deamidation assay handoff.
# Zero new compute; never modifies celiac.duckdb, Deliverable #1, or Deliverable #2.
# Run from the project root:
#   Rscript scripts/deliverable/export_deliverable_03.r
#   Rscript scripts/deliverable/export_deliverable_03.r --output <existing_run_dir>
export_deliverable_03 <- function(args = commandArgs(trailingOnly = TRUE)) {
  py_out <- system2(
    "bash",
    c("scripts/docking/run.sh", "python", "scripts/deliverable/export_deliverable_03.py", vapply(args, shQuote, character(1))),
    stdout = TRUE
  )
  status <- attr(py_out, "status")
  if (!is.null(status) && status != 0L) stop("Deliverable #3 Python export failed.")
  last_line <- tail(py_out[nzchar(trimws(py_out))], 1L)
  cat(last_line, "\n", sep = "")
  info <- jsonlite::fromJSON(last_line)
  invisible(info$output)
}

if (sys.nframe() == 0L) export_deliverable_03()
