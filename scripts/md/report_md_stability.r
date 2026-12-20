report_md_stability <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (length(args) != 1L) stop("Provide the completed md_stability run directory.")
  status <- system2("bash", c("scripts/md/run_md.sh", "python", "scripts/md/report_md_stability.py", shQuote(args)))
  if (status != 0L) stop("MD stability report generation failed.")
  invisible(NULL)
}
if (sys.nframe() == 0L) report_md_stability()
