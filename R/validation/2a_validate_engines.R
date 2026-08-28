# ==============================================================================
# PROLIFIC CUA — 2a_validate_engines.R
# ==============================================================================
# RUN ORDER: independent script. No prerequisite — can be run any time, in any
# order relative to the other R/validation/2*.R scripts. Does NOT require
# 1_run_precompute.R to have been run first (sources everything it needs itself).
#
# Cross-validation: runs all 3 engines and compares traces, costs, QALYs, ICERs.
# Expects meaningful differences now that engines are real implementations.
# ==============================================================================

source(here::here("setup_project.R"))
source(here::here("R", "config.R"))
source(here::here("R", "output_contract.R"))
source(here::here("R", "engines", "engine_baseR.R"))
source(here::here("R", "engines", "engine_heemod.R"))
source(here::here("R", "engines", "engine_hesim.R"))

cat("\n=======================================================\n")
cat("PROLIFIC CUA — Engine Cross-Validation\n")
cat("=======================================================\n")

run_validation <- function(tol_cost = 1000, tol_qaly = 0.1, tol_icer = 500, tol_trace = 0.05) {
  
  test_opts <- OPTS
  test_opts$n_cycles <- 80  # always validate on lifetime for full cross-validation
  test_opts$hcc_method <- "life-table"
  
  # ── Run all 3 engines ──────────────────────────────────────────────────────
  cat("\n--- Running Base R engine... ")
  t0 <- Sys.time()
  res_base <- run_model_baseR(BP, test_opts, test_opts$hcc_method, psa = FALSE)
  cat(sprintf("%.2fs\n", as.numeric(Sys.time() - t0, units = "secs")))
  check_contract(res_base)
  
  cat("--- Running heemod engine... ")
  t0 <- Sys.time()
  res_heemod <- run_model_heemod(BP, test_opts, test_opts$hcc_method, psa = FALSE)
  cat(sprintf("%.2fs\n", as.numeric(Sys.time() - t0, units = "secs")))
  check_contract(res_heemod)
  
  cat("--- Running hesim engine... ")
  t0 <- Sys.time()
  res_hesim <- run_model_hesim(BP, test_opts, test_opts$hcc_method, psa = FALSE)
  cat(sprintf("%.2fs\n", as.numeric(Sys.time() - t0, units = "secs")))
  check_contract(res_hesim)
  
  # ── ICER Comparison ────────────────────────────────────────────────────────
  cat("\n╔══════════════════════════════════════════════════════╗\n")
  cat("║              ICER COMPARISON TABLE                   ║\n")
  cat("╠══════════════════════════════════════════════════════╣\n")
  
  print_res <- function(r) {
    ic <- r$base$incr$IG_vs_UC
    sprintf("  %-15s  dC = %12s  dE = %8.4f  ICER = %12s  NMB = %12s",
            r$model_name,
            format(round(ic$inc_cost), big.mark = ","),
            ic$inc_qaly,
            format(round(ic$icer), big.mark = ","),
            format(round(ic$nmb), big.mark = ","))
  }
  
  cat(print_res(res_base), "\n")
  cat(print_res(res_heemod), "\n")
  cat(print_res(res_hesim), "\n")
  cat("╚══════════════════════════════════════════════════════╝\n")
  
  # ── Pairwise comparisons ───────────────────────────────────────────────────
  all_pass <- TRUE
  
  compare_pair <- function(name_a, res_a, name_b, res_b) {
    pass <- TRUE
    
    diff_c <- abs(res_a$base$incr$IG_vs_UC$inc_cost - res_b$base$incr$IG_vs_UC$inc_cost)
    diff_e <- abs(res_a$base$incr$IG_vs_UC$inc_qaly - res_b$base$incr$IG_vs_UC$inc_qaly)
    diff_icer <- abs(res_a$base$incr$IG_vs_UC$icer - res_b$base$incr$IG_vs_UC$icer)
    
    cat(sprintf("\n--- %s vs %s ---\n", name_a, name_b))
    cat(sprintf("  Incremental cost diff:  INR %.2f (tol: %d)\n", diff_c, tol_cost))
    cat(sprintf("  Incremental QALY diff:  %.6f (tol: %.4f)\n", diff_e, tol_qaly))
    cat(sprintf("  ICER diff:              INR %.2f (tol: %d)\n", diff_icer, tol_icer))
    
    if (diff_c > tol_cost) { cat("  ✗ FAIL: Incremental cost exceeds tolerance\n"); pass <- FALSE }
    if (diff_e > tol_qaly) { cat("  ✗ FAIL: Incremental QALY exceeds tolerance\n"); pass <- FALSE }
    if (diff_icer > tol_icer) { cat("  ✗ FAIL: ICER exceeds tolerance\n"); pass <- FALSE }
    
    # Trace comparison (first 3 states, skip Dead)
    tr_a <- res_a$base$traces
    tr_b <- res_b$base$traces
    
    # Match dimensions (in case one engine produces different cycle count)
    n_common <- min(nrow(tr_a), nrow(tr_b))
    cols_compare <- intersect(names(tr_a), names(tr_b))
    cols_compare <- cols_compare[cols_compare != "cycle"]
    
    max_trace_diff <- max(abs(tr_a[1:n_common, cols_compare] - tr_b[1:n_common, cols_compare]))
    cat(sprintf("  Max trace diff:         %.6f (tol: %.4f)\n", max_trace_diff, tol_trace))
    if (max_trace_diff > tol_trace) { cat("  ✗ FAIL: Trace exceeds tolerance\n"); pass <- FALSE }
    
    if (pass) cat("  ✓ PASS\n")
    pass
  }
  
  p1 <- compare_pair("Base R", res_base, "heemod", res_heemod)
  p2 <- compare_pair("Base R", res_base, "hesim", res_hesim)
  p3 <- compare_pair("heemod", res_heemod, "hesim", res_hesim)
  
  all_pass <- p1 && p2 && p3
  
  # ── Cohort conservation check ──────────────────────────────────────────────
  cat("\n--- Cohort Conservation Check (Base R) ---\n")
  tr <- res_base$base$traces
  row_sums <- rowSums(tr[, c("IG_NoMACE", "IG_PostMI", "IG_PostStroke", "IG_Dead")])
  max_deviation <- max(abs(row_sums - test_opts$n_cohort))
  cat(sprintf("  Max row-sum deviation from %d: %.10f\n", test_opts$n_cohort, max_deviation))
  if (max_deviation > 0.01) {
    cat("  ✗ FAIL: Cohort not conserved\n")
    all_pass <- FALSE
  } else {
    cat("  ✓ PASS\n")
  }
  
  # ── Final verdict ──────────────────────────────────────────────────────────
  cat("\n=======================================================\n")
  if (all_pass) {
    cat("✓ ALL CROSS-VALIDATION CHECKS PASSED\n")
  } else {
    cat("✗ SOME CROSS-VALIDATION CHECKS FAILED\n")
  }
  cat("=======================================================\n")
  
  invisible(list(
    base = res_base,
    heemod = res_heemod,
    hesim = res_hesim,
    all_pass = all_pass
  ))
}

run_validation()
