# ==============================================================================
# PROLIFIC CUA — dsa_baseR.R
# ==============================================================================
# One-way Deterministic Sensitivity Analysis (DSA) with tornado output.
# Runs the base R engine with ±20% perturbation on each parameter.
# ==============================================================================

run_dsa <- function(params, opts, hcc_method,
                    pct_change = 0.20,
                    wtp = opts$wtp) {

  # Build DSA parameter list dynamically from BP — no hardcoding
  # Discount rates (dr_costs, dr_qalys) are NOT in `params` — they live in
  # `opts`, so they were never actually reachable by this loop even though
  # "discount_outcome"/"discount_cost" appeared in the old exclude list
  # below (dead code — those names don't exist in `params` either way).
  # BUG FIX (2026-08-24): Excel's "OWSA" sheet DOES vary both discount rates
  # (flat ±20%, matching every other cost/probability parameter) and
  # includes them in its own tornado ranking — R's DSA was silently missing
  # them entirely. Handled as two special-case rows below, varying
  # `opts$dr_costs`/`opts$dr_qalys` directly instead of `params`.
  exclude_params <- c("age_start", "get_mort_bg")

  dsa_params <- lapply(
    setdiff(names(params)[sapply(params, is.numeric)], exclude_params),
    function(nm) list(name = nm, label = nm)
  )
  
  # Run base case first
  base_res <- run_model_baseR(params, opts, hcc_method, psa = FALSE)
  base_icer <- base_res$base$incr$IG_vs_UC$icer
  base_nmb  <- base_res$base$incr$IG_vs_UC$nmb
  base_ic   <- base_res$base$incr$IG_vs_UC$inc_cost
  base_ie   <- base_res$base$incr$IG_vs_UC$inc_qaly
  
  # Results storage
  results <- data.frame(
    parameter   = character(0),
    label       = character(0),
    base_value  = numeric(0),
    low_value   = numeric(0),
    high_value  = numeric(0),
    icer_low    = numeric(0),
    icer_high   = numeric(0),
    nmb_low     = numeric(0),
    nmb_high    = numeric(0),
    ic_low      = numeric(0),
    ic_high     = numeric(0),
    ie_low      = numeric(0),
    ie_high     = numeric(0),
    stringsAsFactors = FALSE
  )
  
  for (dp in dsa_params) {
    pname <- dp$name
    base_val <- params[[pname]]
    
    if (is.null(base_val) || !is.numeric(base_val) || is.na(base_val)) {
      warning(sprintf("DSA: Parameter '%s' not found or not numeric, skipping.", pname))
      next
    }
    
    # Compute bounds based on parameter type — matching Excel convention
    if (grepl("^du_", pname)) {
      # Disutility: vary absolute magnitude ±20%
      low_val  <- base_val * (1 + pct_change)  # less negative = lower magnitude
      high_val <- base_val * (1 - pct_change)  # more negative = higher magnitude
    } else if (grepl("^u_", pname)) {
      # Utility: vary distance from 1 (complement method)
      low_val  <- base_val - (1 - base_val) * pct_change
      high_val <- base_val + (1 - base_val) * pct_change
      high_val <- min(high_val, 0.9999)
    } else if (grepl("^p_|^CFR_", pname)) {
      # Probability: ±20% clamped to [0,1]
      low_val  <- max(0, base_val * (1 - pct_change))
      high_val <- min(1, base_val * (1 + pct_change))
    } else {
      # Costs and other: ±20%
      low_val  <- max(0, base_val * (1 - pct_change))
      high_val <- base_val * (1 + pct_change)
    }
    
    # Run LOW
    p_low <- params
    p_low[[pname]] <- low_val
    res_low <- run_model_baseR(p_low, opts, hcc_method, psa = FALSE)
    
    # Run HIGH
    p_high <- params
    p_high[[pname]] <- high_val
    res_high <- run_model_baseR(p_high, opts, hcc_method, psa = FALSE)
    
    results <- rbind(results, data.frame(
      parameter  = pname,
      label      = dp$label,
      base_value = base_val,
      low_value  = low_val,
      high_value = high_val,
      icer_low   = res_low$base$incr$IG_vs_UC$icer,
      icer_high  = res_high$base$incr$IG_vs_UC$icer,
      nmb_low    = res_low$base$incr$IG_vs_UC$nmb,
      nmb_high   = res_high$base$incr$IG_vs_UC$nmb,
      ic_low     = res_low$base$incr$IG_vs_UC$inc_cost,
      ic_high    = res_high$base$incr$IG_vs_UC$inc_cost,
      ie_low     = res_low$base$incr$IG_vs_UC$inc_qaly,
      ie_high    = res_high$base$incr$IG_vs_UC$inc_qaly,
      stringsAsFactors = FALSE
    ))
  }
  
  # ── Discount rates (opts$dr_costs / opts$dr_qalys) — vary directly on opts, ──
  # not via `params`, since they live outside the parameter list. Flat ±20%,
  # matching Excel's "OWSA" sheet convention for discount_cost/discount_outcome.
  discount_specs <- list(
    list(field = "dr_costs", label = "discount_cost"),
    list(field = "dr_qalys", label = "discount_outcome")
  )
  for (ds in discount_specs) {
    base_val <- opts[[ds$field]]
    low_val  <- base_val * (1 - pct_change)
    high_val <- base_val * (1 + pct_change)

    opts_low <- opts; opts_low[[ds$field]] <- low_val
    res_low  <- run_model_baseR(params, opts_low, hcc_method, psa = FALSE)

    opts_high <- opts; opts_high[[ds$field]] <- high_val
    res_high  <- run_model_baseR(params, opts_high, hcc_method, psa = FALSE)

    results <- rbind(results, data.frame(
      parameter  = ds$field,
      label      = ds$label,
      base_value = base_val,
      low_value  = low_val,
      high_value = high_val,
      icer_low   = res_low$base$incr$IG_vs_UC$icer,
      icer_high  = res_high$base$incr$IG_vs_UC$icer,
      nmb_low    = res_low$base$incr$IG_vs_UC$nmb,
      nmb_high   = res_high$base$incr$IG_vs_UC$nmb,
      ic_low     = res_low$base$incr$IG_vs_UC$inc_cost,
      ic_high    = res_high$base$incr$IG_vs_UC$inc_cost,
      ie_low     = res_low$base$incr$IG_vs_UC$inc_qaly,
      ie_high    = res_high$base$incr$IG_vs_UC$inc_qaly,
      stringsAsFactors = FALSE
    ))
  }

  # Sort by ICER range (largest swing at top)
  results$icer_range <- abs(results$icer_high - results$icer_low)
  results$nmb_range  <- abs(results$nmb_high - results$nmb_low)
  results <- results[order(-results$icer_range), ]
  
  list(
    dsa_table  = results,
    base_icer  = base_icer,
    base_nmb   = base_nmb,
    base_ic    = base_ic,
    base_ie    = base_ie,
    pct_change = pct_change,
    wtp        = wtp
  )
}

# ── Tornado plot generator ───────────────────────────────────────────────────
plot_tornado <- function(dsa_res, metric = "icer", top_n = 12) {
  library(ggplot2)
  
  df <- dsa_res$dsa_table
  
  if (metric == "icer") {
    df$low_val  <- df$icer_low
    df$high_val <- df$icer_high
    base_val    <- dsa_res$base_icer
    x_label     <- "ICER (INR/QALY)"
    title_text  <- "Tornado Diagram — ICER"
  } else {
    df$low_val  <- df$nmb_low
    df$high_val <- df$nmb_high
    base_val    <- dsa_res$base_nmb
    x_label     <- "Net Monetary Benefit (INR)"
    title_text  <- paste0("Tornado Diagram — NMB (WTP = ", 
                          format(dsa_res$wtp, big.mark = ","), " INR/QALY)")
  }
  
  # Sort by range and take top_n
  df$range <- abs(df$high_val - df$low_val)
  df <- df[order(df$range), ]
  df <- tail(df, top_n)
  df$label <- factor(df$label, levels = df$label)
  
  # Determine which end is low vs high
  df$bar_min <- pmin(df$low_val, df$high_val)
  df$bar_max <- pmax(df$low_val, df$high_val)
  
  # Create left/right bars around base case
  df$left_min  <- pmin(df$bar_min, base_val)
  df$left_max  <- base_val
  df$right_min <- base_val
  df$right_max <- pmax(df$bar_max, base_val)
  
  p <- ggplot(df) +
    # Low bar (orange)
    geom_rect(aes(ymin = as.numeric(label) - 0.35, 
                  ymax = as.numeric(label) + 0.35,
                  xmin = left_min, xmax = left_max),
              fill = "#f97316", alpha = 0.85) +
    # High bar (blue)
    geom_rect(aes(ymin = as.numeric(label) - 0.35, 
                  ymax = as.numeric(label) + 0.35,
                  xmin = right_min, xmax = right_max),
              fill = "#3b82f6", alpha = 0.85) +
    # Base case line
    geom_vline(xintercept = base_val, linetype = "dashed", color = "#1e293b", linewidth = 0.7) +
    # Labels
    scale_y_continuous(breaks = seq_along(df$label), labels = df$label) +
    scale_x_continuous(labels = scales::comma) +
    labs(
      title = title_text,
      subtitle = paste0("Base case: ", format(round(base_val), big.mark = ",")),
      x = x_label,
      y = NULL
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(color = "#64748b"),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text.y = element_text(size = 10)
    )
  
  p
}
