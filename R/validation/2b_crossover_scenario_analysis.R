# ==============================================================================
# PROLIFIC CUA — 2b_crossover_scenario_analysis.R
# ==============================================================================
# RUN ORDER: independent script. No prerequisite — can be run any time, in any
# order relative to the other R/validation/2*.R scripts. Does NOT require
# 1_run_precompute.R to have been run first (sources everything it needs itself).
#
# PURPOSE
#   Settle the direction of bias introduced by the base model's omission of
#   cross-event transitions (stroke in post-MI patients; MI in post-stroke
#   patients).
#
#   The published limitation says these are omitted "to avoid model complexity".
#   Two competing claims about the consequence:
#     (a) both arms share the simplification, so the incremental effect is small
#     (b) usual care occupies post-event states more/earlier, so the omitted
#         events fall disproportionately on UC, making the omission CONSERVATIVE
#         with respect to the intervention
#   This script measures which is true.
#
# STRUCTURE OF THE EXTENSION
#   post-MI  + stroke -> moves to Post-Stroke (worse utility, higher annual cost)
#   post-stroke + MI  -> stays in Post-Stroke (avoids implausibly "improving"
#                        by having an MI; incurs acute MI cost + disutility)
#   Cross-over events are drawn from those who did NOT have a recurrent event
#   in the same cycle, consistent with the model's nested cascade.
#
# SCENARIOS
#   risk basis : arm-specific  (IG and UC each use their own event probability)
#                pooled        (both arms use the UC probability) -- isolates the
#                              pure state-occupancy effect from the treatment effect
#   multiplier : cross-over risk as a multiple of the event-free first-event
#                probability (1.0 = same risk as event-free; higher = post-event
#                patients are higher risk, which is clinically expected)
#
# This is a diagnostic script. It does NOT modify the production engine.
# ==============================================================================

suppressMessages({
  source(here::here("setup_project.R"))
  source(here::here("R", "config.R"))
  source(here::here("R", "engines", "engine_baseR.R"))
})

# ── Cross-over-enabled deterministic model ───────────────────────────────────
# xover = FALSE reproduces the production model exactly (validated below).
run_xover <- function(p, opts, xover = TRUE, mult = 1.0, pooled = FALSE) {

  n_cyc <- opts$n_cycles
  v_p_bg <- p$get_mort_bg(opts$age_start + (1:n_cyc))

  # Cross-over probabilities
  if (!xover) {
    xSt_IG <- 0; xSt_UC <- 0; xMI_IG <- 0; xMI_UC <- 0
  } else if (pooled) {
    xSt_IG <- xSt_UC <- p$p_Stroke_UC * mult
    xMI_IG <- xMI_UC <- p$p_MI_UC     * mult
  } else {
    xSt_IG <- p$p_Stroke_IG * mult; xSt_UC <- p$p_Stroke_UC * mult
    xMI_IG <- p$p_MI_IG     * mult; xMI_UC <- p$p_MI_UC     * mult
  }

  tr <- list(
    IG = matrix(0, n_cyc + 1, 4),
    UC = matrix(0, n_cyc + 1, 4)
  )
  tr$IG[1, ] <- c(1, 0, 0, 0)
  tr$UC[1, ] <- c(1, 0, 0, 0)

  q <- list(IG = numeric(n_cyc), UC = numeric(n_cyc))
  cst <- list(IG = numeric(n_cyc), UC = numeric(n_cyc))
  # event counters (undiscounted, per unit cohort)
  ev <- list(
    IG = c(idxMI = 0, idxSt = 0, recMI = 0, recSt = 0, xMI = 0, xSt = 0),
    UC = c(idxMI = 0, idxSt = 0, recMI = 0, recSt = 0, xMI = 0, xSt = 0)
  )

  for (t in 1:n_cyc) {
    p_bg <- v_p_bg[t]

    for (arm in c("UC", "IG")) {
      ig <- arm == "IG"
      S1 <- tr[[arm]][t, 1]; S2 <- tr[[arm]][t, 2]
      S3 <- tr[[arm]][t, 3]; S4 <- tr[[arm]][t, 4]

      pMI  <- if (ig) p$p_MI_IG     else p$p_MI_UC
      pSt  <- if (ig) p$p_Stroke_IG else p$p_Stroke_UC
      pxSt <- if (ig) xSt_IG        else xSt_UC
      pxMI <- if (ig) xMI_IG        else xMI_UC
      u_NM <- if (ig) p$u_NM_IG  else p$u_NM_UC
      u_MI <- if (ig) p$u_pMI_IG else p$u_pMI_UC
      u_St <- if (ig) p$u_pSt_IG else p$u_pSt_UC
      c_int <- if (t == 1) (if (ig) p$c_int_IG else p$c_int_UC) else 0
      c_annNM <- if (ig) p$c_annTx_NM_IG else p$c_annTx_NM_UC

      # ── S1: index events (unchanged from production model) ──
      idxMI <- S1 * pMI
      idxSt <- S1 * pSt
      dAcMI <- idxMI * p$CFR_MI
      dAcSt <- idxSt * p$CFR_Stroke
      idxMI_s <- idxMI - dAcMI
      idxSt_s <- idxSt - dAcSt

      bgEF_pool <- S1 - idxMI - idxSt
      dBG_EF <- bgEF_pool * p_bg
      S1n <- bgEF_pool - dBG_EF

      # ── S2 (post-MI): recurrence, then cross-over stroke ──
      recMI <- S2 * p$p_rMI
      dRecMI <- recMI * p$CFR_MI
      noRecMI <- S2 - recMI

      xSt   <- noRecMI * pxSt              # cross-over stroke
      dXSt  <- xSt * p$CFR_Stroke
      xSt_s <- xSt - dXSt                  # survivors transfer to S3

      noEvMI <- noRecMI - xSt
      dExMI  <- noEvMI * p$p_ex_MI

      aliveS2 <- S2 - dRecMI - dXSt - dExMI - xSt_s
      dBG_S2  <- aliveS2 * p_bg
      dBG_xfer <- xSt_s * p_bg
      xSt_to_S3 <- xSt_s - dBG_xfer
      S2n <- (aliveS2 - dBG_S2) + idxMI_s

      # ── S3 (post-stroke): recurrence, then cross-over MI (stays in S3) ──
      recSt <- S3 * p$p_rStroke
      dRecSt <- recSt * p$CFR_Stroke
      noRecSt <- S3 - recSt

      xMI  <- noRecSt * pxMI               # cross-over MI
      dXMI <- xMI * p$CFR_MI

      noEvSt <- noRecSt - xMI
      dExSt  <- noEvSt * p$p_ex_Stroke

      aliveS3 <- S3 - dRecSt - dXMI - dExSt
      dBG_S3  <- aliveS3 * p_bg
      S3n <- (aliveS3 - dBG_S3) + idxSt_s + xSt_to_S3

      dTot <- dAcMI + dAcSt + dBG_EF +
              dRecMI + dXSt + dExMI + dBG_S2 + dBG_xfer +
              dRecSt + dXMI + dExSt + dBG_S3

      tr[[arm]][t+1, ] <- c(S1n, S2n, S3n, S4 + dTot)

      # ── payoffs (selective HCC; survivor-probability disutility) ──
      S1h <- (S1 + S1n) / 2; S2h <- (S2 + S2n) / 2; S3h <- (S3 + S3n) / 2

      q[[arm]][t] <- S1h * u_NM + S2h * u_MI + S3h * u_St -
        (idxMI * (1 - p$CFR_MI))     * abs(p$du_MI) -
        (idxSt * (1 - p$CFR_Stroke)) * abs(p$du_Stroke) -
        (recMI * (1 - p$CFR_MI))     * abs(p$du_MI) -
        (recSt * (1 - p$CFR_Stroke)) * abs(p$du_Stroke) -
        (xSt   * (1 - p$CFR_Stroke)) * abs(p$du_Stroke) -
        (xMI   * (1 - p$CFR_MI))     * abs(p$du_MI)

      cst[[arm]][t] <-
        S1h * (c_int + c_annNM) +
        idxMI * (c_int + p$c_index_MI) +
        idxSt * (c_int + p$c_index_Stroke) +
        S2h * (c_int + p$c_annTx_pMI) +
        recMI * (c_int + p$c_recur_MI) +
        S3h * (c_int + p$c_annTx_pSt) +
        recSt * (c_int + p$c_recur_Stroke) +
        xSt * p$c_index_Stroke +      # first stroke for a post-MI patient
        xMI * p$c_index_MI            # first MI for a post-stroke patient

      ev[[arm]] <- ev[[arm]] + c(idxMI, idxSt, recMI, recSt, xMI, xSt)
    }
  }

  disc_c <- 1 / (1 + opts$dr_costs)^((1:n_cyc) - 1)
  disc_q <- 1 / (1 + opts$dr_qalys)^((1:n_cyc) - 1)
  N <- opts$n_cohort

  # cohort conservation assertion
  for (arm in c("IG", "UC")) {
    dev <- max(abs(rowSums(tr[[arm]]) - 1))
    if (dev > 1e-9) stop(sprintf("cohort not conserved in %s: %.3e", arm, dev))
  }

  list(
    cost = c(IG = sum(cst$IG * disc_c) * N, UC = sum(cst$UC * disc_c) * N),
    qaly = c(IG = sum(q$IG   * disc_q) * N, UC = sum(q$UC   * disc_q) * N),
    events = list(IG = ev$IG * N, UC = ev$UC * N)
  )
}

summarise <- function(r) {
  ic <- unname(r$cost["IG"] - r$cost["UC"])
  ie <- unname(r$qaly["IG"] - r$qaly["UC"])
  list(inc_cost = ic, inc_qaly = ie, icer = ic / ie,
       ev_IG = sum(r$events$IG), ev_UC = sum(r$events$UC))
}

# ── 0. Verify xover=FALSE reproduces the production engine ───────────────────
cat("\n=====================================================================\n")
cat("STEP 0 — verify the cross-over code reproduces production when disabled\n")
cat("=====================================================================\n")
for (H in c(10, 80)) {
  o <- OPTS; o$n_cycles <- H
  prod <- run_model_baseR(BP, o, "life-table", psa = FALSE)
  test <- run_xover(BP, o, xover = FALSE)
  d <- c(abs(prod$base$cost["IG"] - test$cost["IG"]),
         abs(prod$base$cost["UC"] - test$cost["UC"]),
         abs(prod$base$qaly["IG"] - test$qaly["IG"]),
         abs(prod$base$qaly["UC"] - test$qaly["UC"]))
  cat(sprintf("  %2d-cycle horizon: max abs diff vs production = %.3e  [%s]\n",
              H, max(d), ifelse(max(d) < 1e-6, "MATCH", "MISMATCH")))
}

# ── 1. Main scenario grid ────────────────────────────────────────────────────
cat("\n=====================================================================\n")
cat("STEP 1 — effect of ADDING cross-over events, by horizon and assumption\n")
cat("=====================================================================\n")

grid <- expand.grid(
  horizon = c(10, 80),
  basis   = c("arm-specific", "pooled"),
  mult    = c(1.0, 1.5, 2.0),
  stringsAsFactors = FALSE
)

rows <- list()
for (i in seq_len(nrow(grid))) {
  g <- grid[i, ]
  o <- OPTS; o$n_cycles <- g$horizon
  base <- summarise(run_xover(BP, o, xover = FALSE))
  xo   <- summarise(run_xover(BP, o, xover = TRUE, mult = g$mult,
                              pooled = (g$basis == "pooled")))
  rows[[i]] <- data.frame(
    horizon   = ifelse(g$horizon == 10, "10-yr", "lifetime"),
    basis     = g$basis,
    mult      = g$mult,
    dEv_IG    = xo$ev_IG - base$ev_IG,
    dEv_UC    = xo$ev_UC - base$ev_UC,
    inc_cost_base = base$inc_cost,
    inc_cost_xo   = xo$inc_cost,
    inc_qaly_base = base$inc_qaly,
    inc_qaly_xo   = xo$inc_qaly,
    icer_base = base$icer,
    icer_xo   = xo$icer
  )
}
res <- do.call(rbind, rows)

cat("\n--- Added events per 100,000 (how many cross-over events each arm gains) ---\n")
print(within(
  res[, c("horizon","basis","mult","dEv_IG","dEv_UC")],
  { extra_in_UC <- round(dEv_UC - dEv_IG, 1)
    dEv_IG <- round(dEv_IG, 1); dEv_UC <- round(dEv_UC, 1) }
), row.names = FALSE)

cat("\n--- Effect on the INCREMENTAL result ---\n")
out <- data.frame(
  horizon = res$horizon, basis = res$basis, mult = res$mult,
  d_incQALY = round(res$inc_qaly_xo - res$inc_qaly_base, 2),
  d_incCost = round(res$inc_cost_xo - res$inc_cost_base, 0),
  icer_base = round(res$icer_base, 0),
  icer_xo   = round(res$icer_xo, 0)
)
out$favours <- ifelse(res$inc_qaly_xo > res$inc_qaly_base,
                      "INTERVENTION", "usual care")
print(out, row.names = FALSE)

cat("\n=====================================================================\n")
cat("INTERPRETATION\n")
cat("=====================================================================\n")
n_fav <- sum(out$favours == "INTERVENTION")
cat(sprintf("Scenarios where adding cross-over events INCREASES the incremental\n"))
cat(sprintf("QALY gain of the intervention: %d of %d\n", n_fav, nrow(out)))
cat(sprintf("Scenarios where usual care gains more cross-over events than the\n"))
cat(sprintf("intervention arm: %d of %d\n",
            sum(res$dEv_UC > res$dEv_IG), nrow(res)))

# ── Save results — this script only printed to console before; nothing was
# persisted to outputs/, so a rerun after a parameter change left no artifact
# to point to. ──────────────────────────────────────────────────────────────
out_dir <- here::here("outputs", "validation")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
writexl::write_xlsx(
  list(added_events = res[, c("horizon","basis","mult","dEv_IG","dEv_UC")],
       incremental_effect = out),
  file.path(out_dir, "crossover_scenario_analysis.xlsx")
)
cat("\nResults saved to", file.path(out_dir, "crossover_scenario_analysis.xlsx"), "\n")
