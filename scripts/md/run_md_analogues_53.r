run_md_analogues_53 <- function(args = commandArgs(trailingOnly = TRUE)) {
  status <- system2("bash", c("scripts/md/run_md.sh", "python", "scripts/md/run_md_analogues_53.py", vapply(args, shQuote, character(1))))
  if (status != 0L) stop("Planar analogue OpenMM MD run stopped; inspect its log output.")
  invisible(NULL)
}
if (sys.nframe() == 0L) run_md_analogues_53()
