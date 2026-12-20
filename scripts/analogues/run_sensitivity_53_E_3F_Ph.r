run_sensitivity_53_E_3F_Ph <- function(args = commandArgs(trailingOnly = TRUE)) {
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/analogues/run_sensitivity_53_E_3F_Ph.py", vapply(args, shQuote, character(1))))
  if (status != 0L) stop("53_E_3F_Ph sensitivity docking stopped; inspect its log output.")
  invisible(NULL)
}
if (sys.nframe() == 0L) run_sensitivity_53_E_3F_Ph()
