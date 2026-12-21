report_md_replicates_53 <- function(args = commandArgs(trailingOnly = TRUE)) {
  status <- system2("bash", c("scripts/md/run_md.sh", "python", "scripts/md/report_md_replicates_53.py", vapply(args, shQuote, character(1))))
  if (status != 0L) stop("Replicate MD report failed; inspect its log output.")
  invisible(NULL)
}
if (sys.nframe() == 0L) report_md_replicates_53()
