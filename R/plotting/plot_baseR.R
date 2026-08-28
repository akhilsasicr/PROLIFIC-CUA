# ==============================================================================
# PROLIFIC CUA — plot_baseR.R
# ==============================================================================
# CE-plane and CEAC plots for the active baseR engine's PSA output.
# Uses dampack (already a project dependency, via R/engines/voi.R) rather than
# hand-rolling — dampack's make_psa_obj()/plot.psa()/ceac()/plot.ceac() are the
# same functions voi.R already uses for EVPI/EVPPI, so this reuses that bridge
# rather than introducing a second way of representing PSA output.
#
# Previously, 1_run_precompute.R produced OWSA tornado diagrams (fig2) and
# EVPI/EVPPI (fig5/fig6), but no CE-plane or CEAC plot existed anywhere in the
# pipeline for the baseR engine (only heemod had one, in plot_heemod.R, not
# sourced by 1_run_precompute.R). This fills that gap.
# ==============================================================================

suppressMessages(library(dampack))

# ── Build a dampack psa object from a baseR engine result ──────────────────
make_baseR_psa_obj <- function(psa_res) {
  make_psa_obj(
    cost = data.frame(IG = psa_res$psa$cost_IG, UC = psa_res$psa$cost_UC),
    effectiveness = data.frame(IG = psa_res$psa$qaly_IG, UC = psa_res$psa$qaly_UC),
    parameters = if (!is.null(psa_res$psa_params)) psa_res$psa_params
                 else data.frame(dummy = rep(1, nrow(psa_res$psa))),
    strategies = c("IG", "UC")
  )
}

# ── CE-plane (dampack's plot.psa: per-iteration scatter, strategy means, ellipses) ──
plot_ce_plane_baseR <- function(psa_res, title_suffix = "") {
  psa_obj <- make_baseR_psa_obj(psa_res)
  plot(psa_obj) +
    ggplot2::labs(title = paste0("Cost-Effectiveness Plane - ", title_suffix))
}

# ── CEAC (dampack's ceac()/plot.ceac(): Pr[strategy optimal] vs WTP) ────────
plot_ceac_baseR <- function(psa_res, wtp_range = seq(0, 1000000, by = 10000),
                             title_suffix = "") {
  psa_obj <- make_baseR_psa_obj(psa_res)
  ceac_obj <- ceac(wtp_range, psa_obj)
  plot(ceac_obj) +
    ggplot2::labs(title = paste0("CEAC - ", title_suffix))
}

# ── Incremental CE-plane (Delta-cost vs Delta-QALY per PSA draw, IG vs UC) ──
# dampack's plot.psa() shows each strategy's own absolute cost/effectiveness
# cloud, not the incremental comparison — the standard plot for a two-strategy
# CEA (quadrants around the origin, WTP threshold line, % of draws
# cost-effective). Hand-rolled since dampack has no built-in for this.
plot_ce_plane_incremental_baseR <- function(psa_res, wtp = OPTS$wtp, title_suffix = "") {
  inc_cost <- psa_res$psa$cost_IG - psa_res$psa$cost_UC
  inc_qaly <- psa_res$psa$qaly_IG - psa_res$psa$qaly_UC
  df <- data.frame(inc_cost = inc_cost, inc_qaly = inc_qaly)
  pct_ce <- 100 * mean(inc_cost <= wtp * inc_qaly)

  xr <- range(c(df$inc_qaly, 0))
  yr <- range(c(df$inc_cost, 0))

  ggplot2::ggplot(df, ggplot2::aes(x = inc_qaly, y = inc_cost)) +
    ggplot2::geom_point(alpha = 0.25, size = 0.7, colour = "steelblue") +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
    ggplot2::geom_abline(slope = wtp, intercept = 0, colour = "firebrick", linewidth = 0.8) +
    ggplot2::annotate("point", x = mean(inc_qaly), y = mean(inc_cost),
                       colour = "black", fill = "gold", shape = 21, size = 4) +
    ggplot2::labs(
      title = paste0("Incremental CE-Plane - ", title_suffix),
      subtitle = sprintf("IG vs UC | WTP = INR %s/QALY | %.1f%% of draws cost-effective",
                          format(wtp, big.mark = ","), pct_ce),
      x = "Incremental QALYs (IG - UC)",
      y = "Incremental Cost, INR (IG - UC)"
    ) +
    ggplot2::theme_bw(base_size = 12)
}
