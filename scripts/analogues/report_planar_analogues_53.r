report_planar_analogues_53 <- function(args = commandArgs(trailingOnly = TRUE)) {
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/analogues/report_planar_analogues_53.py", vapply(args, shQuote, character(1))))
  if (status != 0L) stop("Planar analogue 53 report failed; inspect its log output.")
  invisible(NULL)
}
if (sys.nframe() == 0L) report_planar_analogues_53()
