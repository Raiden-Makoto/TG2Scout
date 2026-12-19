report_reactivity_developability <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (length(args) != 1L) stop("Provide the completed reactivity_developability run directory.")
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/reactivity/report_reactivity_developability.py", shQuote(args)))
  if (status != 0L) stop("Reactivity/developability report generation failed.")
  invisible(NULL)
}
if (sys.nframe() == 0L) report_reactivity_developability()
