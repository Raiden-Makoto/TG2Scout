run_md_replicates_53 <- function(args = commandArgs(trailingOnly = TRUE)) {
  status <- system2("bash", c("scripts/md/run_md.sh", "python", "scripts/md/run_md_replicates_53.py", vapply(args, shQuote, character(1))))
  if (status != 0L) stop("Replicate 2x2.0 ns OpenMM MD run stopped; inspect its log output.")
  invisible(NULL)
}
if (sys.nframe() == 0L) run_md_replicates_53()
