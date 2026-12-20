run_md_stability <- function(args = commandArgs(trailingOnly = TRUE)) {
  status <- system2("bash", c("scripts/md/run_md.sh", "python", "scripts/md/run_md_stability.py", vapply(args, shQuote, character(1))))
  if (status != 0L) stop("OpenMM MD stability run stopped; inspect its log output.")
  invisible(NULL)
}
if (sys.nframe() == 0L) run_md_stability()
