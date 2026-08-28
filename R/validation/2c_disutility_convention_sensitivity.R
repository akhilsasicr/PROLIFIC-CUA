# ==============================================================================
# PROLIFIC CUA — 2c_disutility_convention_sensitivity.R
# ==============================================================================
# RUN ORDER: independent script. No prerequisite — can be run any time, in any
# order relative to the other R/validation/2*.R scripts. Does NOT require
# 1_run_precompute.R to have been run first (sources everything it needs itself).
#
# PURPOSE
#   Quantify the impact of the acute-event disutility weighting convention used
#   in the production model.
#
#   The production engine (engine_baseR.R, and the equivalent Excel formulas in
#   M Trace IG/UC columns BH-BK) weights acute-event disutilities by the
#   SURVIVOR probability of the event (p_event * (1 - CFR_event)), not the
#   total event probability. Rationale (see Supplementary Appendix S1.4):
#   disutility magnitudes are typically elicited (TTO/EQ-5D) in survivor
#   populations, so applying them to the full event-inclusive population,
#   including patients who die from the event in the same cycle, double-counts
#   the mortality-related QALY loss already captured by the transition to Dead.
#
#   This script re-implements the deterministic engine with a toggle between
#   the two conventions and measures the resulting change in the ICER at both
#   the 10-year and lifetime horizons, to confirm the magnitude reported in the
#   manuscript (10-year ICER -0.72%, lifetime ICER -0.25%, no change in the
#   cost-effectiveness conclusion at either horizon) is reproducible from a
#   saved, version-controlled script rather than only from a session record.
#
# This is a diagnostic/validation script. It does NOT modify the production
# engine (engine_baseR.R) and is not sourced by 1_run_precompute.R.
# ==============================================================================

suppressMessages({
  source(here::here("setup_project.R"))
  source(here::here("R", "config.R"))
  source(here::here("R", "engines", "engine_baseR.R"))
})

# ── Deterministic model with a togglable disutility convention ──────────────
# convention = "survivor" reproduces the production model exactly (validated below).
# convention = "total"    applies acute-event disutility to the full event
#                         probability instead of the survivor sub-population.
run_disutility_variant <- function(p, opts, convention = c("survivor", "total")) {

  convention <- match.arg(convention)
  n_cyc <- opts$n_cycles
  v_p_bg <- p$get_mort_bg(opts$age_start + (1:n_cyc))

  run_arm <- function(is_ig) {
    tr <- matrix(0, n_cyc + 1, 4)
    tr[1, ] <- c(1, 0, 0, 0)
    q_cyc <- numeric(n_cyc)
    c_cyc <- numeric(n_cyc)

    p_MI     <- if (is_ig) p$p_MI_IG     else p$p_MI_UC
    p_Stroke <- if (is_ig) p$p_Stroke_IG else p$p_Stroke_UC
    u_NM     <- if (is_ig) p$u_NM_IG     else p$u_NM_UC
    u_pMI    <- if (is_ig) p$u_pMI_IG    else p$u_pMI_UC
    u_pSt    <- if (is_ig) p$u_pSt_IG    else p$u_pSt_UC
    c_int    <- if (is_ig) p$c_int_IG    else p$c_int_UC
    c_annNM  <- if (is_ig) p$c_annTx_NM_IG else p$c_annTx_NM_UC

    for (t in 1:n_cyc) {
      p_bg <- v_p_bg[t]
      S1 <- tr[t, 1]; S2 <- tr[t, 2]; S3 <- tr[t, 3]; S4 <- tr[t, 4]

      Index_MI     <- S1 * p_MI
      Index_Stroke <- S1 * p_Stroke
      Acute_Death_MI     <- Index_MI * p$CFR_MI
      Acute_Death_Stroke <- Index_Stroke * p$CFR_Stroke
      Index_MI_surv     <- Index_MI - Acute_Death_MI
      Index_Stroke_surv <- Index_Stroke - Acute_Death_Stroke

      Recurrent_MI     <- S2 * p$p_rMI
      Recurrent_Stroke <- S3 * p$p_rStroke
      Death_Re_MI     <- Recurrent_MI * p$CFR_MI
      Death_Re_Stroke <- Recurrent_Stroke * p$CFR_Stroke

      No_Rec_MI     <- S2 - Recurrent_MI
      No_Rec_Stroke <- S3 - Recurrent_Stroke
      Death_post_MI     <- No_Rec_MI * p$p_ex_MI
      Death_post_Stroke <- No_Rec_Stroke * p$p_ex_Stroke

      Background_EF <- S1 - Index_MI - Index_Stroke
      BG_Death_EF <- Background_EF * p_bg
      BG_Death_Post_MI     <- (S2 - Death_Re_MI - Death_post_MI) * p_bg
      BG_Death_Post_Stroke <- (S3 - Death_Re_Stroke - Death_post_Stroke) * p_bg

      tr[t+1, 1] <- Background_EF - BG_Death_EF
      tr[t+1, 2] <- S2 - Death_Re_MI - Death_post_MI - BG_Death_Post_MI + Index_MI_surv
      tr[t+1, 3] <- S3 - Death_Re_Stroke - Death_post_Stroke - BG_Death_Post_Stroke + Index_Stroke_surv
      tr[t+1, 4] <- S4 + BG_Death_EF + Death_post_Stroke + Death_post_MI + Death_Re_Stroke +
                    Death_Re_MI + Acute_Death_Stroke + Acute_Death_MI + BG_Death_Post_MI + BG_Death_Post_Stroke

      S1_hcc <- (S1 + tr[t+1, 1]) / 2
      S2_hcc <- (S2 + tr[t+1, 2]) / 2
      S3_hcc <- (S3 + tr[t+1, 3]) / 2

      # ── Disutility weighting: the parameter under test ──
      if (convention == "survivor") {
        w_index_MI     <- Index_MI_surv       # S1 * p_MI * (1 - CFR_MI)
        w_index_Stroke <- Index_Stroke_surv
        w_recur_MI     <- Recurrent_MI * (1 - p$CFR_MI)
        w_recur_Stroke <- Recurrent_Stroke * (1 - p$CFR_Stroke)
      } else {
        w_index_MI     <- Index_MI            # total event probability, no survivor adjustment
        w_index_Stroke <- Index_Stroke
        w_recur_MI     <- Recurrent_MI
        w_recur_Stroke <- Recurrent_Stroke
      }

      q_cyc[t] <- S1_hcc * u_NM + S2_hcc * u_pMI + S3_hcc * u_pSt -
                  w_index_MI * abs(p$du_MI) -
                  w_index_Stroke * abs(p$du_Stroke) -
                  w_recur_MI * abs(p$du_MI) -
                  w_recur_Stroke * abs(p$du_Stroke)

      c_int_t <- if (t == 1) c_int else 0
      c_cyc[t] <- S1_hcc * (c_int_t + c_annNM) +
                  S1 * p_MI * (c_int_t + p$c_index_MI) +
                  S1 * p_Stroke * (c_int_t + p$c_index_Stroke) +
                  S2_hcc * (c_int_t + p$c_annTx_pMI) +
                  S2 * p$p_rMI * (c_int_t + p$c_recur_MI) +
                  S3_hcc * (c_int_t + p$c_annTx_pSt) +
                  S3 * p$p_rStroke * (c_int_t + p$c_recur_Stroke)
    }

    disc_c <- 1 / (1 + opts$dr_costs)^((1:n_cyc) - 1)
    disc_q <- 1 / (1 + opts$dr_qalys)^((1:n_cyc) - 1)
    list(cost = sum(c_cyc * disc_c) * opts$n_cohort,
         qaly = sum(q_cyc * disc_q) * opts$n_cohort)
  }

  ig <- run_arm(is_ig = TRUE)
  uc <- run_arm(is_ig = FALSE)
  inc_cost <- ig$cost - uc$cost
  inc_qaly <- ig$qaly - uc$qaly

  list(cost = c(IG = ig$cost, UC = uc$cost),
       qaly = c(IG = ig$qaly, UC = uc$qaly),
       inc_cost = inc_cost,
       inc_qaly = inc_qaly,
       icer = inc_cost / inc_qaly)
}

# ── Step 0: validate that convention = "survivor" reproduces production exactly ──
prod_10yr <- run_model_baseR(BP, modifyList(OPTS, list(n_cycles = 10)), OPTS$hcc_method, psa = FALSE)
test_10yr <- run_disutility_variant(BP, modifyList(OPTS, list(n_cycles = 10)), convention = "survivor")

diff_icer_10yr <- abs(prod_10yr$base$incr$IG_vs_UC$icer - test_10yr$icer)
cat(sprintf("Step 0 validation (10-year, survivor convention vs. production): ICER diff = %.6e\n",
            diff_icer_10yr))
if (diff_icer_10yr > 1e-6) {
  stop("Validation FAILED: survivor-convention reimplementation does not match production engine. ",
       "Do not trust the sensitivity results below until this is fixed.")
}
cat("Validation PASSED — reimplementation matches production exactly.\n\n")

# ── Step 1: run both conventions at both horizons ────────────────────────────
horizons <- list(
  ten_year = modifyList(OPTS, list(n_cycles = 10)),
  lifetime = modifyList(OPTS, list(n_cycles = 120 - OPTS$age_start))
)

results <- data.frame(
  horizon = character(), convention = character(),
  inc_cost = numeric(), inc_qaly = numeric(), icer = numeric()
)

for (h_name in names(horizons)) {
  for (conv in c("survivor", "total")) {
    r <- run_disutility_variant(BP, horizons[[h_name]], convention = conv)
    results <- rbind(results, data.frame(
      horizon = h_name, convention = conv,
      inc_cost = r$inc_cost, inc_qaly = r$inc_qaly, icer = r$icer
    ))
  }
}

cat("=== Disutility convention sensitivity — results ===\n")
print(results, row.names = FALSE)

# ── Step 2: summarise % change, survivor (base case) -> total (alternative) ──
cat("\n=== % change in ICER, survivor-probability (base case) -> total-probability (alternative) ===\n")
for (h_name in names(horizons)) {
  icer_surv  <- results$icer[results$horizon == h_name & results$convention == "survivor"]
  icer_total <- results$icer[results$horizon == h_name & results$convention == "total"]
  pct_change <- (icer_total - icer_surv) / abs(icer_surv) * 100
  cat(sprintf("%-10s: survivor ICER = %.2f, total ICER = %.2f, change = %+.2f%%\n",
              h_name, icer_surv, icer_total, pct_change))
}

cat("\nManuscript-reported comparison figures (for reference, pre-numbers-regeneration run): ",
    "10-year +0.72%, lifetime -0.25%. Re-run this script after any base-case parameter change ",
    "(e.g. the recurrent-MI probability correction) and update Supplementary Appendix S1.4 with ",
    "the refreshed percentages before submission.\n")

# ── Save results — this script only printed to console before; nothing was
# persisted to outputs/, so a rerun after a parameter change left no artifact
# to point to. ──────────────────────────────────────────────────────────────
out_dir <- here::here("outputs", "validation")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
pct_change_df <- do.call(rbind, lapply(names(horizons), function(h_name) {
  icer_surv  <- results$icer[results$horizon == h_name & results$convention == "survivor"]
  icer_total <- results$icer[results$horizon == h_name & results$convention == "total"]
  data.frame(horizon = h_name, icer_survivor = icer_surv, icer_total = icer_total,
             pct_change = (icer_total - icer_surv) / abs(icer_surv) * 100)
}))
writexl::write_xlsx(
  list(results = results, pct_change = pct_change_df),
  file.path(out_dir, "disutility_convention_sensitivity.xlsx")
)
cat("\nResults saved to", file.path(out_dir, "disutility_convention_sensitivity.xlsx"), "\n")
