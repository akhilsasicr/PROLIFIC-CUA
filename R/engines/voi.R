# ==============================================================================
# PROLIFIC CUA — voi.R
# ==============================================================================
# Value of Information Analysis: EVPI and EVPPI via dampack.
# Requires PSA results from engine output (res$psa + res$psa_params).
# ==============================================================================

library(dampack)

# ── Compute EVPI ─────────────────────────────────────────────────────────────
compute_evpi <- function(psa_res, wtp_range = seq(0, 1000000, by = 10000)) {
  # Bridge to dampack format
  cost <- data.frame(
    IG = psa_res$psa$cost_IG,
    UC = psa_res$psa$cost_UC
  )
  effect <- data.frame(
    IG = psa_res$psa$qaly_IG,
    UC = psa_res$psa$qaly_UC
  )
  
  psa_obj <- make_psa_obj(
    cost = cost,
    effectiveness = effect,
    parameters = if (!is.null(psa_res$psa_params)) psa_res$psa_params else data.frame(dummy = rep(1, nrow(cost))),
    strategies = c("IG", "UC"),
    currency = "INR"
  )

  evpi_res <- calc_evpi(psa = psa_obj, wtp = wtp_range)
  
  list(
    evpi = evpi_res,
    psa_obj = psa_obj,
    wtp_range = wtp_range
  )
}

# ── Compute EVPPI ────────────────────────────────────────────────────────────
compute_evppi <- function(psa_res, wtp, 
                          param_groups = NULL) {
  
  if (is.null(psa_res$psa_params)) {
    warning("VOI: No parameter draws available (psa_params is NULL). Cannot compute EVPPI.")
    return(NULL)
  }
  
  # Default parameter groups for PROLIFIC model
  if (is.null(param_groups)) {
    param_groups <- list(
      "First-event probabilities" = c("p_MI_IG", "p_MI_UC", "p_Stroke_IG", "p_Stroke_UC"),
      "Post-event costs"          = c("c_index_MI", "c_index_Stroke", "c_recur_MI", "c_recur_Stroke",
                                      "c_annTx_pMI", "c_annTx_pSt"),
      "Utilities"                 = c("u_NM_IG", "u_NM_UC", "u_pMI_IG", "u_pMI_UC", 
                                      "u_pSt_IG", "u_pSt_UC", "du_MI", "du_Stroke")
    )
  }
  
  # Bridge to dampack format
  cost <- data.frame(
    IG = psa_res$psa$cost_IG,
    UC = psa_res$psa$cost_UC
  )
  effect <- data.frame(
    IG = psa_res$psa$qaly_IG,
    UC = psa_res$psa$qaly_UC
  )
  
  psa_obj <- make_psa_obj(
    cost = cost,
    effectiveness = effect,
    parameters = psa_res$psa_params,
    strategies = c("IG", "UC"),
    currency = "INR"
  )

  # Compute EVPPI for each parameter group
  evppi_results <- list()
  for (group_name in names(param_groups)) {
    group_params <- param_groups[[group_name]]
    # Only include params that exist in psa_params
    valid_params <- intersect(group_params, names(psa_res$psa_params))
    
    if (length(valid_params) == 0) {
      warning(sprintf("VOI: No valid parameters for group '%s', skipping.", group_name))
      next
    }
    
    tryCatch({
      evppi_res <- calc_evppi(
        psa = psa_obj,
        wtp = wtp,
        params = valid_params,
        outcome = "nmb",
        type = "gam",
        poly.order = 2
      )
      evppi_results[[group_name]] <- list(
        evppi = evppi_res,
        params = valid_params
      )
    }, error = function(e) {
      warning(sprintf("VOI: EVPPI failed for group '%s': %s", group_name, e$message))
    })
  }
  
  list(
    evppi_results = evppi_results,
    psa_obj = psa_obj,
    wtp = wtp
  )
}

# ── EVPI Plot ────────────────────────────────────────────────────────────────
plot_evpi <- function(evpi_res) {
  library(ggplot2)
  
  df <- evpi_res$evpi
  
  p <- ggplot(df, aes(x = WTP, y = EVPI)) +
    geom_line(color = "#7c3aed", linewidth = 1.2) +
    geom_area(fill = "#7c3aed", alpha = 0.15) +
    scale_x_continuous(labels = scales::comma) +
    scale_y_continuous(labels = scales::comma) +
    labs(
      title = "Expected Value of Perfect Information (EVPI)",
      subtitle = "Population-level value of eliminating all parameter uncertainty (cohort of 1,00,000)",
      x = "Willingness-to-Pay Threshold (INR/QALY)",
      y = "EVPI (INR, cohort of 1,00,000)"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(color = "#64748b"),
      panel.grid.minor = element_blank()
    )
  
  p
}

# ── EVPPI Bar Plot ───────────────────────────────────────────────────────────
plot_evppi <- function(evppi_res) {
  library(ggplot2)
  
  if (is.null(evppi_res) || length(evppi_res$evppi_results) == 0) {
    message("No EVPPI results to plot.")
    return(NULL)
  }
  
  # Extract EVPPI values
  df <- data.frame(
    group = character(0),
    evppi = numeric(0),
    stringsAsFactors = FALSE
  )
  
  for (group_name in names(evppi_res$evppi_results)) {
    ev <- evppi_res$evppi_results[[group_name]]$evppi
    # dampack returns EVPPI as an object of class 'evppi' containing $df_evppi
    evppi_val <- if (inherits(ev, "evppi")) {
      ev$df_evppi$EVPPI[1]
    } else if (is.data.frame(ev)) {
      ev$evppi[1]
    } else if (is.list(ev) && "df_evppi" %in% names(ev)) {
      ev$df_evppi$EVPPI[1]
    } else if (is.list(ev) && "evppi" %in% names(ev)) {
      ev$evppi
    } else {
      ev
    }
    df <- rbind(df, data.frame(group = group_name, evppi = evppi_val, stringsAsFactors = FALSE))
  }
  
  df$group <- factor(df$group, levels = df$group[order(df$evppi)])

  # BUG FIX (2026-08-24): when every group's EVPPI is exactly 0 (which is
  # mathematically forced whenever population EVPI is already 0 at this WTP -
  # EVPPI can never exceed EVPI), `geom_col()` on all-zero bars combined with
  # ggplot's default axis-expansion produces a degenerate near-zero x-axis
  # range (e.g. -0.05 to 0.05) with no visible bars at all - reads as a
  # broken/empty plot rather than a real, meaningful "zero decision
  # uncertainty" result. Detected explicitly and given its own clear
  # annotation and a sensible fixed axis range instead.
  all_zero <- all(abs(df$evppi) < 1e-6)

  p <- ggplot(df, aes(x = group, y = evppi, fill = group)) +
    geom_col(width = 0.6, show.legend = FALSE) +
    scale_fill_manual(values = c("#3b82f6", "#059669", "#f97316", "#8b5cf6", "#ef4444")) +
    scale_y_continuous(labels = scales::comma,
                        limits = if (all_zero) c(0, 1) else NULL) +
    coord_flip() +
    labs(
      title = "Expected Value of Partial Perfect Information (EVPPI)",
      subtitle = paste0("At WTP = ", format(evppi_res$wtp, big.mark = ","),
                        " INR/QALY (cohort of 1,00,000)"),
      x = NULL,
      y = "EVPPI (INR, cohort of 1,00,000)"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(color = "#64748b"),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank()
    )

  if (all_zero) {
    p <- p + annotate("text", x = mean(seq_along(levels(df$group))), y = 0.5,
                       label = "All group EVPPI = INR 0\n(population EVPI is already 0 at this WTP -\nno decision uncertainty remains to resolve)",
                       hjust = 0.5, size = 3.8, color = "#475569", fontface = "italic")
  }

  p
}
