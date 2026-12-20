# Build Deliverable #2: export reproducible bundle and add additive DuckDB table/view
# (never touches Deliverable #1 or any existing DuckDB table/view).
# Run from the project root:
#   Rscript scripts/deliverable/export_deliverable_02.r
#   Rscript scripts/deliverable/export_deliverable_02.r --output <existing_run_dir>
export_deliverable_02 <- function(args = commandArgs(trailingOnly = TRUE)) {
  py_out <- system2(
    "bash",
    c("scripts/docking/run.sh", "python", "scripts/deliverable/export_deliverable_02.py", vapply(args, shQuote, character(1))),
    stdout = TRUE
  )
  status <- attr(py_out, "status")
  if (!is.null(status) && status != 0L) stop("Deliverable #2 Python export failed.")
  last_line <- tail(py_out[nzchar(trimws(py_out))], 1L)
  info <- jsonlite::fromJSON(last_line)
  out_dir <- info$output
  csv_path <- file.path(out_dir, "deliverable_02_candidates.csv")
  df <- utils::read.csv(csv_path, stringsAsFactors = FALSE, check.names = FALSE, na.strings = "")
  df$candidate_index <- as.integer(df$candidate_index)
  df$priority <- as.integer(df$priority)
  df$is_shared_covalent_adduct <- as.logical(toupper(df$is_shared_covalent_adduct) == "TRUE")

  con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE), dbdir = "celiac.duckdb", read_only = FALSE)
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)

  DBI::dbWriteTable(con, "deliverable_02_evidence", df, overwrite = TRUE)
  DBI::dbExecute(con, "
    CREATE OR REPLACE VIEW portfolio_candidates_v2 AS
    SELECT
      e.deliverable_id,
      e.priority,
      e.entry_id,
      e.candidate_index,
      e.origin,
      e.is_shared_covalent_adduct,
      e.decision_role,
      e.parent_molecule_chembl_id,
      m.standard_value AS parent_ki_nm_db,
      sc.generation_nll,
      sc.tanimoto,
      e.canonical_smiles,
      e.warhead_twist_deg,
      e.delta_E_add_kcal_mol,
      e.delta_E_enolate_kcal_mol,
      e.f_plus_beta,
      e.mw,
      e.clogp,
      e.tpsa,
      e.qed,
      e.sa_score,
      e.pains_count,
      e.non_warhead_brenk_count,
      e.glu329_clean_top1,
      e.his335_clean_top1,
      e.docking_score_baseline_med_kcal_mol,
      e.docking_observed_hbonds,
      e.docking_rebuilt_exceptions,
      e.md_ligand_rmsd_med_A,
      e.md_ligand_rmsd_2nd_half_med_A,
      e.md_pct_lt_2p5A,
      e.md_pocket_ca_rmsd_med_A,
      e.md_trp241_direct_pct,
      e.md_asn333_direct_pct,
      e.md_gln276_h2o_bridge_pct,
      e.md_strain_note,
      e.pose_sdf,
      e.md_final_pdb
    FROM deliverable_02_evidence e
    LEFT JOIN tg2_measurements m
      ON e.parent_molecule_chembl_id = m.molecule_chembl_id
    LEFT JOIN screening_candidates sc
      ON e.candidate_index = sc.candidate_index
    ORDER BY e.priority NULLS LAST, e.md_ligand_rmsd_med_A;
  ")
  cat(last_line, "\n", sep = "")
  invisible(out_dir)
}

if (sys.nframe() == 0L) export_deliverable_02()
