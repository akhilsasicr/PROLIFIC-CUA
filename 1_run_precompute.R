# ==============================================================================
# PROLIFIC CUA — 1_run_precompute.R
# ==============================================================================
# RUN ORDER: master entry point. Run this first — everything else in this
# project (R/validation/2a-2d_*.R) is independent of it and can be run
# separately, any time, in any order.
#
# Master script to run the active engine, compute deterministic and PSA results,
# DSA tornado, and VOI analysis. Saves all outputs.
# ==============================================================================

source(here::here("setup_project.R"))
source(here::here("R", "config.R"))
source(here::here("R", "output_contract.R"))
source(here::here("R", "engines", "engine_baseR.R"))
source(here::here("R", "engines", "engine_heemod.R"))
source(here::here("R", "engines", "engine_hesim.R"))
source(here::here("R", "engines", "dsa_baseR.R"))
source(here::here("R", "engines", "voi.R"))
source(here::here("R", "plotting", "plot_baseR.R"))

cat("\n=======================================================\n")
cat("PROLIFIC CUA — Precomputing Model Results\n")
cat("Active Engine:", GLOBAL_CONFIG$active_engine, "\n")
cat("=======================================================\n")

run_precompute <- function() {
  
  engine_func <- switch(GLOBAL_CONFIG$active_engine,
                        "baseR"  = run_model_baseR,
                        "heemod" = run_model_heemod,
                        "hesim"  = run_model_hesim,
                        stop("Unknown active engine specified in config."))
  
  # ── 1. Lifetime Scenario & PSA ──────────────────────────────────────────
  cat("\n[1/6] Running Lifetime Scenario & PSA...\n")
  opts_lifetime <- OPTS
  opts_lifetime$n_cycles <- 80
  t0 <- Sys.time()
  res_lifetime <- engine_func(BP, opts_lifetime, opts_lifetime$hcc_method, psa = TRUE)
  cat(sprintf("  Completed in %.1f seconds\n", as.numeric(Sys.time() - t0, units = "secs")))
  
  if (!check_contract(res_lifetime)) stop("Lifetime result failed contract validation.")
  
  # ── 2. 10-Year Base Case & PSA ───────────────────────────────────────────
  cat("\n[2/6] Running 10-Year Base Case & PSA...\n")
  opts_10yr <- OPTS
  opts_10yr$n_cycles <- 10
  t0 <- Sys.time()
  res_10yr <- engine_func(BP, opts_10yr, opts_10yr$hcc_method, psa = TRUE)
  cat(sprintf("  Completed in %.1f seconds\n", as.numeric(Sys.time() - t0, units = "secs")))
  
  if (!check_contract(res_10yr)) stop("10-Year result failed contract validation.")
  
  # ── 3. DSA — Lifetime ──────────────────────────────────────────────────
  cat("\n[3/6] Running DSA (Lifetime)...\n")
  t0 <- Sys.time()
  dsa_lifetime <- run_dsa(BP, opts_lifetime, opts_lifetime$hcc_method)
  cat(sprintf("  Completed in %.1f seconds\n", as.numeric(Sys.time() - t0, units = "secs")))
  
  # ── 4. DSA — 10-Year ──────────────────────────────────────────────────
  cat("\n[4/6] Running DSA (10-Year)...\n")
  t0 <- Sys.time()
  dsa_10yr <- run_dsa(BP, opts_10yr, opts_10yr$hcc_method)
  cat(sprintf("  Completed in %.1f seconds\n", as.numeric(Sys.time() - t0, units = "secs")))
  
  # ── 5. VOI — EVPI (Lifetime only) ──────────────────────────────────────
  cat("\n[5/6] Running EVPI (Lifetime)...\n")
  t0 <- Sys.time()
  evpi_res <- tryCatch(
    compute_evpi(res_lifetime, wtp_range = seq(0, 1000000, by = 10000)),
    error = function(e) { cat("  EVPI failed:", e$message, "\n"); NULL }
  )
  cat(sprintf("  Completed in %.1f seconds\n", as.numeric(Sys.time() - t0, units = "secs")))
  
  # ── 6. VOI — EVPPI (Lifetime only) ─────────────────────────────────────
  cat("\n[6/6] Running EVPPI (Lifetime)...\n")
  t0 <- Sys.time()
  evppi_res <- tryCatch(
    compute_evppi(res_lifetime, wtp = OPTS$wtp),
    error = function(e) { cat("  EVPPI failed:", e$message, "\n"); NULL }
  )
  cat(sprintf("  Completed in %.1f seconds\n", as.numeric(Sys.time() - t0, units = "secs")))
  
  # ── Print ICER Summary ────────────────────────────────────────────────
  cat("\n=== ICER SUMMARY ===\n")
  cat("10-Year (Base Case):\n")
  print(format_icer_table(res_10yr))
  cat("\nLifetime (Scenario):\n")
  print(format_icer_table(res_lifetime))
  
  # ── Save Figures ──────────────────────────────────────────────────────
  cat("\n=== Saving Figures ===\n")
  
  # Tornado plots
  p_tornado_icer_lt <- plot_tornado(dsa_lifetime, metric = "icer")
  ggsave(here::here("outputs", "figures", "fig2b_tornado_lifetime.png"), p_tornado_icer_lt, width = 10, height = 6, dpi = 150)
  
  p_tornado_nmb_lt <- plot_tornado(dsa_lifetime, metric = "nmb")
  ggsave(here::here("outputs", "figures", "fig2d_tornado_lifetime.png"), p_tornado_nmb_lt, width = 10, height = 6, dpi = 150)
  
  p_tornado_icer_10 <- plot_tornado(dsa_10yr, metric = "icer")
  ggsave(here::here("outputs", "figures", "fig2a_tornado_10yr.png"), p_tornado_icer_10, width = 10, height = 6, dpi = 150)
  
  p_tornado_nmb_10 <- plot_tornado(dsa_10yr, metric = "nmb")
  ggsave(here::here("outputs", "figures", "fig2c_tornado_10yr.png"), p_tornado_nmb_10, width = 10, height = 6, dpi = 150)
  
  # EVPI plot
  if (!is.null(evpi_res)) {
    p_evpi <- plot_evpi(evpi_res)
    ggsave(here::here("outputs", "figures", "fig5_EVPI_lifetime.png"), p_evpi, width = 8, height = 5, dpi = 150)
  }
  
  # EVPPI plot
  if (!is.null(evppi_res)) {
    p_evppi <- plot_evppi(evppi_res)
    if (!is.null(p_evppi)) {
      ggsave(here::here("outputs", "figures", "fig6_EVPPI_lifetime.png"), p_evppi, width = 8, height = 5, dpi = 150)
    }
  }

  # CE-plane and CEAC (dampack, baseR PSA output — see R/plotting/plot_baseR.R)
  p_ceplane_10 <- plot_ce_plane_baseR(res_10yr, title_suffix = "10-Year")
  ggsave(here::here("outputs", "figures", "fig3a_ceplane_10yr.png"), p_ceplane_10, width = 8, height = 6, dpi = 150)

  p_ceplane_lt <- plot_ce_plane_baseR(res_lifetime, title_suffix = "Lifetime")
  ggsave(here::here("outputs", "figures", "fig3b_ceplane_lifetime.png"), p_ceplane_lt, width = 8, height = 6, dpi = 150)

  p_ceplane_inc_10 <- plot_ce_plane_incremental_baseR(res_10yr, wtp = OPTS$wtp, title_suffix = "10-Year")
  ggsave(here::here("outputs", "figures", "fig3c_ceplane_incremental_10yr.png"), p_ceplane_inc_10, width = 8, height = 6, dpi = 150)

  p_ceplane_inc_lt <- plot_ce_plane_incremental_baseR(res_lifetime, wtp = OPTS$wtp, title_suffix = "Lifetime")
  ggsave(here::here("outputs", "figures", "fig3d_ceplane_incremental_lifetime.png"), p_ceplane_inc_lt, width = 8, height = 6, dpi = 150)

  p_ceac_10 <- plot_ceac_baseR(res_10yr, title_suffix = "10-Year")
  ggsave(here::here("outputs", "figures", "fig4a_ceac_10yr.png"), p_ceac_10, width = 8, height = 5, dpi = 150)

  p_ceac_lt <- plot_ceac_baseR(res_lifetime, title_suffix = "Lifetime")
  ggsave(here::here("outputs", "figures", "fig4b_ceac_lifetime.png"), p_ceac_lt, width = 8, height = 5, dpi = 150)

  cat("  Figures saved to outputs/figures/\n")
  
  # ── Save All Results ──────────────────────────────────────────────────
  save_path <- here::here("outputs", "res_prolific.rds")
  saveRDS(list(
    lifetime     = res_lifetime,
    ten_year     = res_10yr,
    dsa_lifetime = dsa_lifetime,
    dsa_10yr     = dsa_10yr,
    evpi         = evpi_res,
    evppi        = evppi_res
  ), save_path)
  cat(sprintf("\nAll results saved to %s\n", save_path))
}

run_precompute()
