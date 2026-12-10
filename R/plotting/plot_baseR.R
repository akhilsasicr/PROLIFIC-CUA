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
# BUG FIX (2026-08-24): dampack's `currency` argument defaults to "$" and was
# never set — every CEAC/CE-plane axis label showed "$" even though this
# entire model is in INR. Explicitly set to "INR" (dampack's currency field
# is a plain text label, not a real unit-conversion — no numeric values
# change, only the axis/legend text).
make_baseR_psa_obj <- function(psa_res) {
  make_psa_obj(
    cost = data.frame(IG = psa_res$psa$cost_IG, UC = psa_res$psa$cost_UC),
    effectiveness = data.frame(IG = psa_res$psa$qaly_IG, UC = psa_res$psa$qaly_UC),
    parameters = if (!is.null(psa_res$psa_params)) psa_res$psa_params
                 else data.frame(dummy = rep(1, nrow(psa_res$psa))),
    strategies = c("IG", "UC"),
    currency = "INR"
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
#
# BUG FIX (2026-08-24): previously had no legend at all — the gold mean-point
# marker and the red WTP-threshold line were only explained in the subtitle
# text, not visually. Colours/shapes now mapped through aes() to named
# factors so ggplot generates a real legend for both, matching the other
# plots in this file (which get theirs for free from dampack).
# 2026-12-10: restyled to match the NPY project's incremental CE plane
# (NIE/NPY/github_release/script/03_plots.R): points coloured by whether they
# fall below the WTP line, 95% ellipse, PSA-mean diamond labelled with its
# ICER, dashed WTP line. Values are per person (PSA stores cohort totals).
plot_ce_plane_incremental_baseR <- function(psa_res, wtp = OPTS$wtp, title_suffix = "",
                                            n_cohort = 100000) {
  d_cost <- (psa_res$psa$cost_IG - psa_res$psa$cost_UC) / n_cohort
  d_qaly <- (psa_res$psa$qaly_IG - psa_res$psa$qaly_UC) / n_cohort
  below_wtp <- (wtp * d_qaly - d_cost) > 0
  df <- data.frame(d_qaly = d_qaly, d_cost = d_cost,
                   CostEffective = ifelse(below_wtp, "Below WTP (cost-effective)",
                                          "Above WTP (not cost-effective)"))
  c_one <- data.frame(d_qaly = mean(d_qaly), d_cost = mean(d_cost))
  c_one$icer_label <- paste0("INR ", scales::comma(round(c_one$d_cost / c_one$d_qaly)))

  # Axes always include the origin; WTP label placed near the left of the line,
  # angled along it (NPY published version, script/functions_plots.R)
  x_range <- range(c(0, d_qaly)); y_range <- range(c(0, d_cost))
  wtp_label_x <- x_range[1] + 0.01 * diff(x_range)
  wtp_label_y <- wtp * wtp_label_x + 0.05 * diff(y_range)
  wtp_angle   <- atan(wtp / (diff(y_range) / diff(x_range))) * 180 / pi
  # Okabe-Ito colour-blind-safe: blue circles below WTP, vermillion triangles above
  ce_cols   <- c("Below WTP (cost-effective)" = "#0072B2", "Above WTP (not cost-effective)" = "#D55E00")
  ce_shapes <- c("Below WTP (cost-effective)" = 16,        "Above WTP (not cost-effective)" = 17)

  ggplot2::ggplot(df, ggplot2::aes(x = d_qaly, y = d_cost, colour = CostEffective, shape = CostEffective)) +
    ggplot2::geom_point(alpha = 0.7, size = 1.1) +
    ggplot2::scale_colour_manual(values = ce_cols, drop = FALSE) +
    ggplot2::scale_shape_manual(values = ce_shapes, drop = FALSE) +
    # type = "norm": bivariate-normal 95% ellipse (ggplot2's default "t" holds fewer draws)
    # Ellipse and WTP line are mapped to `linetype`, and the mean diamond to
    # `alpha`, only so that each gets its own entry in the legend
    suppressWarnings(ggplot2::stat_ellipse(ggplot2::aes(x = d_qaly, y = d_cost, group = 1,
                                                        linetype = "95% confidence ellipse"),
                                           data = df, inherit.aes = FALSE, type = "norm",
                                           level = 0.95, linewidth = 0.8, colour = "grey20",
                                           na.rm = TRUE)) +
    ggplot2::geom_point(data = c_one, ggplot2::aes(x = d_qaly, y = d_cost, alpha = "PSA mean (ICER)"),
                        size = 2.6, shape = 18, colour = "black", inherit.aes = FALSE) +
    ggplot2::geom_text(data = c_one, ggplot2::aes(x = d_qaly, y = d_cost, label = icer_label),
                       colour = "black", size = 3.5, fontface = "bold", vjust = -1.2,
                       inherit.aes = FALSE) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    ggplot2::geom_abline(ggplot2::aes(slope = wtp, intercept = 0, linetype = "WTP threshold"),
                         colour = "black", linewidth = 0.6, key_glyph = "path") +
    ggplot2::scale_linetype_manual(name = NULL,
                                   values = c("95% confidence ellipse" = "solid",
                                              "WTP threshold" = "dashed")) +
    ggplot2::scale_alpha_manual(name = NULL, values = c("PSA mean (ICER)" = 1)) +
    ggplot2::annotate("text", x = wtp_label_x, y = wtp_label_y,
                      label = paste0("WTP=", scales::comma(wtp)),
                      angle = wtp_angle, size = 3.2, vjust = 0.5, hjust = 0) +
    ggplot2::coord_cartesian(xlim = x_range, ylim = y_range) +
    ggplot2::scale_y_continuous(labels = scales::comma) +
    ggplot2::labs(x = "Incremental QALYs", y = "Incremental cost (INR)",
                  colour = NULL, shape = NULL) +
    ggplot2::guides(colour   = ggplot2::guide_legend(order = 1, override.aes = list(size = 2.5)),
                    shape    = ggplot2::guide_legend(order = 1),
                    alpha    = ggplot2::guide_legend(order = 2, override.aes = list(shape = 18, size = 3.5)),
                    linetype = ggplot2::guide_legend(order = 3,
                                                     override.aes = list(colour = c("grey20", "black")))) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), legend.position = "bottom",
                   legend.key.width = grid::unit(1.6, "lines"))
}
