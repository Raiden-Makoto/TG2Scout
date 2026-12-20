run_planar_analogues_53 <- function(args = commandArgs(trailingOnly = TRUE)) {
  status <- system2("bash", c("scripts/docking/run.sh", "python", "scripts/analogues/run_planar_analogues_53.py", vapply(args, shQuote, character(1))))
  if (status != 0L) stop("Planar analogue 53 pipeline stopped; inspect its log output.")
  invisible(NULL)
}
if (sys.nframe() == 0L) run_planar_analogues_53()
