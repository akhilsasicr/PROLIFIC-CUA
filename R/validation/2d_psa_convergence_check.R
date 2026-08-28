# ==============================================================================
# PROLIFIC CUA — 2d_psa_convergence_check.R
# ==============================================================================
# RUN ORDER: independent script. No prerequisite — can be run any time, in any
# order relative to the other R/validation/2*.R scripts. Does NOT require
# 1_run_precompute.R to have been run first (sources everything it needs itself).
#
# PURPOSE
#   The PSA (engine_baseR.R) runs a fixed n_psa = 5000 iterations with a fixed
#   seed (added 2026-07-31 for reproducibility), but nothing in this project has
#   ever checked whether 5000 iterations is actually ENOUGH for the PSA mean/NMB
#   to be numerically stable. A PSA mean carries Monte Carlo sampling error like
#   a survey estimate, shrinking only as 1/sqrt(n) (Briggs, Claxton & Sculpher,
#   "Decision Modelling for Health Economic Evaluation").
#
#   check_psa_convergence() ported verbatim (logic unchanged) from the sibling
#   NPY project (C:\Users\ADMIN\OneDrive\Professional\NIE\NPY\script\01_helpers.R,
#   lines ~1239-1337), which already uses this exact diagnostic across its own
#   PSA scenarios. Two checks, per strategy's NMB:
#     1. Tail stability — does the running mean (cumulative average of draws
#        1..i) over the last tail_frac of iterations stay within
#        psa_convergence_tol_pct of the final running mean?
#     2. Monte Carlo SE as % of mean (sd/sqrt(n)) — flagged if it exceeds
#        se_warn_pct, or if the tail isn't stable; else "PASS".
#   Saves a running-mean-vs-iteration diagnostic plot (one line per arm) and an
#   Excel summary table per horizon.
#
# This is a diagnostic/validation script. It does NOT modify the production
# engine (engine_baseR.R) and is not sourced by 1_run_precompute.R.
# ==============================================================================

suppressMessages({
  source(here::here("setup_project.R"))
  source(here::here("R", "config.R"))
  source(here::here("R", "engines", "engine_baseR.R"))
  library(ggplot2)
  library(writexl)
})

# PSA convergence diagnostic tolerance — tail-stability tolerance and SE-warn
# threshold share one constant. NPY (the source of this diagnostic) relaxed
# this to 5% because its NMB values are small, making SE% look large even
# when converged (see NPY/script/00_config.R Group H). PROLIFIC's NMB values
# are large, so the standard 2% threshold (Briggs, Claxton & Sculpher) is used
# instead, unless overridden per call.
psa_convergence_tol_pct <- 0.02

# ── check_psa_convergence() — ported verbatim from NPY/script/01_helpers.R ──
check_psa_convergence <- function(psa_df, nmb_cols, strategy_labels,
                                   title_suffix = "", png_path, xlsx_path,
                                   tail_frac = 0.1,
                                   se_warn_pct = psa_convergence_tol_pct * 100) {

  n <- nrow(psa_df)
  tail_n <- max(1, floor(n * tail_frac))

  running_list  <- vector("list", length(nmb_cols))
  summary_rows  <- vector("list", length(nmb_cols))

  for (i in seq_along(nmb_cols)) {
    col   <- nmb_cols[i]
    label <- strategy_labels[i]
    x     <- psa_df[[col]]

    running_mean <- cumsum(x) / seq_along(x)
    final_mean   <- running_mean[n]

    # Tail-stability check: does the running mean, over the LAST tail_n
    # iterations, stay within +/- psa_convergence_tol_pct of the final
    # (all-iterations) running-mean value?
    tail_vals   <- running_mean[(n - tail_n + 1):n]
    tol         <- psa_convergence_tol_pct * abs(final_mean)
    tail_stable <- all(abs(tail_vals - final_mean) <= tol)

    mc_se        <- sd(x) / sqrt(n)
    se_pct       <- 100 * mc_se / abs(final_mean)
    status       <- if (se_pct > se_warn_pct || !tail_stable) "WARN" else "PASS"

    reason <- if (status == "PASS") {
      "Converged: running mean settled and Monte Carlo SE is small relative to the mean."
    } else if (!tail_stable && se_pct > se_warn_pct) {
      sprintf("WARN: running mean had NOT settled in the last %.0f%% of iterations, AND Monte Carlo SE is %.1f%% of the mean (> %.1f%% threshold). Likely needs more PSA iterations.",
              100 * tail_frac, se_pct, se_warn_pct)
    } else if (!tail_stable) {
      sprintf("WARN: running mean had NOT settled in the last %.0f%% of iterations, though SE (%.1f%%) is within tolerance. Likely needs more PSA iterations.",
              100 * tail_frac, se_pct)
    } else {
      sprintf("WARN: running mean has settled, but Monte Carlo SE is %.1f%% of the mean (> %.1f%% threshold). Usually means the mean itself is small, not that the run is unstable -- check final_mean_nmb before assuming this needs more iterations.",
              se_pct, se_warn_pct)
    }

    running_list[[i]] <- data.frame(
      iteration    = seq_len(n),
      running_mean = running_mean,
      strategy     = label
    )
    summary_rows[[i]] <- data.frame(
      strategy         = label,
      final_mean_nmb   = round(final_mean, 2),
      mc_se            = round(mc_se, 4),
      se_pct_of_mean   = round(se_pct, 4),
      tail_stable      = tail_stable,
      status           = status,
      reason           = reason
    )
    cat(sprintf("  [%s] %s: %s\n", title_suffix, label, reason))
  }

  running_df <- do.call(rbind, running_list)
  summary_df <- do.call(rbind, summary_rows)

  running_df$strategy <- factor(running_df$strategy, levels = strategy_labels)

  p <- ggplot(running_df, aes(x = iteration, y = running_mean,
                               colour = strategy, group = strategy)) +
    geom_line(linewidth = 0.8) +
    labs(title    = paste0("PSA Convergence - ", title_suffix),
         subtitle = paste0("Running mean NMB vs PSA iteration | n=", n),
         x = "PSA iteration",
         y = "Running mean NMB (INR)",
         colour = "Strategy") +
    theme_bw(base_size = 12) + theme(legend.position = "bottom")

  ggsave(png_path, p, width = 8, height = 5, dpi = 150)
  write_xlsx(summary_df, xlsx_path)

  invisible(list(plot = p, summary = summary_df, running_data = running_df))
}

# ── Run PROLIFIC's own PSA at both horizons and check convergence ───────────
out_dir <- here::here("outputs", "psa_convergence")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

cat("Running Lifetime PSA (n =", GLOBAL_CONFIG$n_psa, ") ...\n")
opts_lifetime <- OPTS
opts_lifetime$n_cycles <- 80
res_lifetime <- run_model_baseR(BP, opts_lifetime, opts_lifetime$hcc_method, psa = TRUE)

cat("Running 10-Year PSA (n =", GLOBAL_CONFIG$n_psa, ") ...\n")
opts_10yr <- OPTS
opts_10yr$n_cycles <- 10
res_10yr <- run_model_baseR(BP, opts_10yr, opts_10yr$hcc_method, psa = TRUE)

# NMB per arm, per iteration: qaly*wtp - cost (same formula the engine uses
# for the deterministic incremental NMB — see engine_baseR.R run_det()).
add_nmb <- function(psa_df, wtp) {
  psa_df$nmb_IG <- psa_df$qaly_IG * wtp - psa_df$cost_IG
  psa_df$nmb_UC <- psa_df$qaly_UC * wtp - psa_df$cost_UC
  psa_df
}
psa_lifetime <- add_nmb(res_lifetime$psa, OPTS$wtp)
psa_10yr     <- add_nmb(res_10yr$psa, OPTS$wtp)

cat("\n=== PSA CONVERGENCE — Lifetime ===\n")
conv_lifetime <- check_psa_convergence(
  psa_lifetime,
  nmb_cols        = c("nmb_IG", "nmb_UC"),
  strategy_labels = c("Intervention (IG)", "Usual Care (UC)"),
  title_suffix    = "Lifetime",
  png_path        = file.path(out_dir, "psa_convergence_lifetime.png"),
  xlsx_path       = file.path(out_dir, "psa_convergence_summary_lifetime.xlsx")
)

cat("\n=== PSA CONVERGENCE — 10-Year ===\n")
conv_10yr <- check_psa_convergence(
  psa_10yr,
  nmb_cols        = c("nmb_IG", "nmb_UC"),
  strategy_labels = c("Intervention (IG)", "Usual Care (UC)"),
  title_suffix    = "10-Year",
  png_path        = file.path(out_dir, "psa_convergence_10yr.png"),
  xlsx_path       = file.path(out_dir, "psa_convergence_summary_10yr.xlsx")
)

cat("\n=== SUMMARY ===\n")
cat("Lifetime:\n"); print(conv_lifetime$summary)
cat("\n10-Year:\n"); print(conv_10yr$summary)
cat("\nDiagnostic plots + summary tables saved to:", out_dir, "\n")
