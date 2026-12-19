# Export actives, eligible generated candidates, and Deliverable #1 roles from celiac.duckdb
# (read-only), then run GFN2-xTB warhead reactivity and RDKit celiac developability profiling.
# Run from the project root:
#   Rscript scripts/reactivity/assess_reactivity_developability.r
assess_reactivity_developability <- function(config_path = "runs/reactivity_developability.toml", db_path = "celiac.duckdb") {
  con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE), dbdir = db_path, read_only = TRUE)
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)

  actives <- DBI::dbGetQuery(con, "
    SELECT
      'chembl_active' AS dataset,
      molecule_chembl_id AS entity_id,
      CASE
        WHEN molecule_chembl_id IN ('CHEMBL6149222', 'CHEMBL6160356') THEN 'seed_parent'
        ELSE 'chembl_active'
      END AS role,
      '' AS priority,
      molecule_chembl_id AS parent_chembl_id,
      CAST(standard_value AS VARCHAR) AS parent_ki_nm,
      '' AS tanimoto,
      '' AS generation_nll,
      canonical_smiles
    FROM tg2_measurements
    ORDER BY standard_value, molecule_chembl_id
  ")

  generated <- DBI::dbGetQuery(con, "
    WITH lead_roles AS (
      SELECT
        run_id,
        candidate_index,
        STRING_AGG(DISTINCT decision_role, ';') AS lead_role,
        MIN(priority) AS min_priority
      FROM portfolio_candidates
      GROUP BY run_id, candidate_index
    )
    SELECT
      'generated_candidate' AS dataset,
      CONCAT('cand_', LPAD(CAST(sc.candidate_index AS VARCHAR), 3, '0')) AS entity_id,
      COALESCE(lr.lead_role, 'generated_eligible') AS role,
      COALESCE(CAST(lr.min_priority AS VARCHAR), '') AS priority,
      sc.parent_molecule_chembl_id AS parent_chembl_id,
      CAST(m.standard_value AS VARCHAR) AS parent_ki_nm,
      CAST(sc.tanimoto AS VARCHAR) AS tanimoto,
      CAST(sc.generation_nll AS VARCHAR) AS generation_nll,
      sc.canonical_smiles
    FROM screening_candidates sc
    JOIN tg2_measurements m ON sc.parent_activity_id = CAST(m.activity_id AS VARCHAR)
    LEFT JOIN lead_roles lr USING (run_id, candidate_index)
    ORDER BY sc.candidate_index
  ")

  dev_df <- rbind(actives, generated)
  scratch <- tempfile("reactivity-dev-")
  dir.create(scratch)
  on.exit(unlink(scratch, recursive = TRUE), add = TRUE)
  dev_csv <- file.path(scratch, "developability_input.csv")
  write.csv(dev_df, dev_csv, row.names = FALSE, na = "")

  status <- system2("bash", c(
    "scripts/docking/run.sh", "python", "scripts/reactivity/assess_reactivity_developability.py",
    "--config", shQuote(config_path),
    "--dev-input-csv", shQuote(dev_csv)
  ))
  if (status != 0L) stop("Reactivity and developability assessment failed.")
  invisible(NULL)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  cfg <- if (length(args) >= 1L) args[[1]] else "runs/reactivity_developability.toml"
  assess_reactivity_developability(config_path = cfg)
}
