# ==============================================================================
# PROLIFIC CUA — dsa_baseR.R
# ==============================================================================
# One-way Deterministic Sensitivity Analysis (DSA) with tornado output.
# Runs the base R engine with ±20% perturbation on each parameter.
# ==============================================================================

# Internal short name -> Excel display name, for tornado plot labels.
# Verbatim from the alias block in R/config.R's load_base_parameters() (the
# short names on the right there are what `params`/`BP` actually stores;
# the Excel names on the left are what's shown here, matching Excel's own
# "OWSA" sheet row labels so the two tornado diagrams read the same way).
dsa_excel_labels <- c(
  CFR_MI = "Mortality_MI", CFR_Stroke = "Mortality_Stroke",
  p_MI_IG = "annual_probability_MI_IG", p_MI_UC = "annual_probability_MI_UC",
  p_Stroke_IG = "annual_probability_Stroke_IG", p_Stroke_UC = "annual_probability_Stroke_UC",
  p_rMI = "annual_probability_recurrent_MI", p_rStroke = "annual_probability_recurrent_Stroke",
  p_ex_MI = "annual_excess_mortality_post_MI", p_ex_Stroke = "Annual_excess_mortality_post_Stroke",
  c_int_IG = "Cost_IG", c_int_UC = "Cost_UC",
  c_annTx_NM_IG = "Cost_annualTx_No_MACE_IG", c_annTx_NM_UC = "Cost_annualTx_No_MACE_UC",
  c_annTx_pMI = "Cost_annualTx_post_MI", c_annTx_pSt = "Cost_annualTx_post_stroke",
  c_index_MI = "Cost_index_MI", c_index_Stroke = "Cost_index_Stroke",
  c_recur_MI = "Cost_recurrent_MI", c_recur_Stroke = "Cost_recurrent_Stroke",
  u_NM_IG = "Utility_IG", u_NM_UC = "Utility_UC",
  u_pMI_IG = "Utility_post_MI_IG", u_pMI_UC = "Utility_post_MI_UC",
  u_pSt_IG = "Utility_post_Stroke_IG", u_pSt_UC = "Utility_post_Stroke_UC",
  du_MI = "Disutility_MI", du_Stroke = "Disutility_Stroke"
)

# Readable tornado labels, keyed by the Excel/model name. Identical to the
# OWSALabel() function in Excel's paired RunOWSA macro (vba/RunOWSA_paired.bas),
# so the R and Excel tornado diagrams read the same. Names not listed are
# shown unchanged.
dsa_readable_labels <- c(
  age_start = "Starting age",
  discount_outcome = "Discount rate, outcomes",
  discount_cost = "Discount rate, costs",
  annual_probability_recurrent_MI = "Annual probability of recurrent MI",
  annual_probability_recurrent_Stroke = "Annual probability of recurrent stroke",
  Mortality_MI = "MI case fatality",
  Mortality_Stroke = "Stroke case fatality",
  annual_excess_mortality_post_MI = "Annual mortality, post-MI",
  Annual_excess_mortality_post_Stroke = "Annual mortality, post-stroke",
  Cost_index_MI = "Cost of MI episode",
  Cost_recurrent_MI = "Cost of recurrent MI episode",
  Cost_index_Stroke = "Cost of stroke episode",
  Cost_recurrent_Stroke = "Cost of recurrent stroke episode",
  Cost_annualTx_post_MI = "Annual cost, post-MI state",
  Cost_annualTx_post_stroke = "Annual cost, post-stroke state",
  Disutility_MI = "Acute disutility, MI",
  Disutility_Stroke = "Acute disutility, stroke"
)
dsa_readable <- function(x) {
  out <- unname(dsa_readable_labels[x])
  ifelse(is.na(out), x, out)
}

# ── Paired IG/UC parameters (2026-12-03) ────────────────────────────────────
# The same 7 pairs that the PSA links (draw_psa_params() in engine_baseR.R and
# Excel's RunPSA): IG = UC x fixed ratio (probabilities, costs) or
# UC + fixed difference (utilities). Varying one arm alone in the OWSA changes
# the between-arm gap far beyond anything observed (e.g. +/-20% of the IG
# baseline utility = about 8x the IG-UC difference), so each pair is instead
# varied as two scenarios, mirroring Excel's paired RunOWSA macro:
#   "(both arms)"         UC to its usual +/-20% bound, IG keeps the base
#                         ratio/difference                        -> level
#   "(IG-UC difference)"  UC at base, IG-UC gap x (1 -/+ pct_change) -> effect
dsa_pairs <- list(
  list(ig = "p_MI_IG",       uc = "p_MI_UC",       ratio = TRUE,  label = "MI probability"),
  list(ig = "p_Stroke_IG",   uc = "p_Stroke_UC",   ratio = TRUE,  label = "Stroke probability"),
  list(ig = "c_int_IG",      uc = "c_int_UC",      ratio = TRUE,  label = "Intervention cost"),
  list(ig = "c_annTx_NM_IG", uc = "c_annTx_NM_UC", ratio = TRUE,  label = "Annual background treatment cost"),
  list(ig = "u_NM_IG",       uc = "u_NM_UC",       ratio = FALSE, label = "Event-free state utility"),
  list(ig = "u_pMI_IG",      uc = "u_pMI_UC",      ratio = FALSE, label = "Post-MI utility"),
  list(ig = "u_pSt_IG",      uc = "u_pSt_UC",      ratio = FALSE, label = "Post-stroke utility")
)

# Lower/upper bounds for one parameter, matching Excel's Inputs col K / col L.
dsa_bounds <- function(pname, base_val, pct_change) {
  if (grepl("^du_", pname)) {
    # Disutility: vary absolute magnitude ±20%
    c(base_val * (1 + pct_change), base_val * (1 - pct_change))
  } else if (grepl("^u_", pname)) {
    # Utility: vary distance from 1 (complement method)
    c(base_val - (1 - base_val) * pct_change,
      min(base_val + (1 - base_val) * pct_change, 0.9999))
  } else if (grepl("^p_|^CFR_", pname)) {
    # Probability: ±20% clamped to [0,1]
    c(max(0, base_val * (1 - pct_change)), min(1, base_val * (1 + pct_change)))
  } else {
    # Costs and other: ±20%
    c(max(0, base_val * (1 - pct_change)), base_val * (1 + pct_change))
  }
}

# Set a parameter under its short name and, if present, its Excel-name alias,
# so both copies in `params` stay identical.
dsa_set <- function(p, nm, value) {
  p[[nm]] <- value
  alias <- unname(dsa_excel_labels[nm])
  if (!is.na(alias) && !is.null(p[[alias]])) p[[alias]] <- value
  p
}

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
  # Paired parameters (short names and their Excel-name aliases) are handled
  # by the paired loop further down, not one at a time.
  pair_names <- unlist(lapply(dsa_pairs, function(pr) c(pr$ig, pr$uc)))
  exclude_params <- c(exclude_params, pair_names,
                      unname(dsa_excel_labels[pair_names]))

  dsa_params <- lapply(
    setdiff(names(params)[sapply(params, is.numeric)], exclude_params),
    function(nm) list(name = nm, label = dsa_readable(if (nm %in% names(dsa_excel_labels)) dsa_excel_labels[[nm]] else nm))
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
    bnd <- dsa_bounds(pname, base_val, pct_change)
    low_val  <- bnd[1]
    high_val <- bnd[2]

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
  
  # ── Paired IG/UC parameters: "(both arms)" and "(IG-UC difference)" ─────────
  for (pr in dsa_pairs) {
    g_ig <- params[[pr$ig]]
    g_uc <- params[[pr$uc]]
    link_ig <- function(uc_val) {
      if (pr$ratio) uc_val * g_ig / g_uc else min(1, uc_val + (g_ig - g_uc))
    }

    # Level: UC to its usual bound, IG follows with the base ratio/difference
    uc_bnd <- dsa_bounds(pr$uc, g_uc, pct_change)
    # Effect: UC at base, gap x (1 -/+ pct_change)
    gap_lo <- (g_ig - g_uc) * (1 - pct_change)
    gap_hi <- (g_ig - g_uc) * (1 + pct_change)
    cap <- function(v) if (pr$ratio) v else min(1, v)

    scen <- list(
      list(suffix = " (both arms)", base = g_uc,
           lo = c(uc = uc_bnd[1], ig = link_ig(uc_bnd[1]), shown = uc_bnd[1]),
           hi = c(uc = uc_bnd[2], ig = link_ig(uc_bnd[2]), shown = uc_bnd[2])),
      list(suffix = " (IG-UC difference)", base = g_ig - g_uc,
           lo = c(uc = g_uc, ig = cap(g_uc + gap_lo), shown = gap_lo),
           hi = c(uc = g_uc, ig = cap(g_uc + gap_hi), shown = gap_hi))
    )

    for (sc in scen) {
      p_low  <- dsa_set(dsa_set(params, pr$uc, sc$lo[["uc"]]), pr$ig, sc$lo[["ig"]])
      p_high <- dsa_set(dsa_set(params, pr$uc, sc$hi[["uc"]]), pr$ig, sc$hi[["ig"]])
      res_low  <- run_model_baseR(p_low,  opts, hcc_method, psa = FALSE)
      res_high <- run_model_baseR(p_high, opts, hcc_method, psa = FALSE)

      results <- rbind(results, data.frame(
        parameter  = paste0(pr$ig, "|", pr$uc, sc$suffix),
        label      = paste0(pr$label, sc$suffix),
        base_value = sc$base,
        low_value  = sc$lo[["shown"]],
        high_value = sc$hi[["shown"]],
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
      label      = dsa_readable(ds$label),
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
    # Per person, matching Excel's OWSA tornado (the DSA table is per cohort)
    n_cohort    <- 100000
    df$low_val  <- df$nmb_low / n_cohort
    df$high_val <- df$nmb_high / n_cohort
    base_val    <- dsa_res$base_nmb / n_cohort
    x_label     <- "Incremental net monetary benefit per person (INR)"
    title_text  <- paste0("Tornado Diagram — NMB (WTP = ", 
                          format(dsa_res$wtp, big.mark = ","), " INR/QALY)")
  }
  
  # Sort by range and take top_n
  df$range <- abs(df$high_val - df$low_val)
  df <- df[order(df$range), ]
  df <- tail(df, top_n)
  df$label <- factor(df$label, levels = df$label)

  # BUG FIX (2026-08-24): colour by SCENARIO (Lower/Upper), matching Excel's
  # "OWSA" tornado convention, not by which side of the base case the bar
  # happens to land on. Previously the bar extending left of base_val was
  # always orange and the one extending right always blue, regardless of
  # whether that was the low-parameter-value or high-parameter-value
  # scenario — so for parameters where increasing the value *decreases* the
  # ICER (e.g. UC-side costs/probabilities), the colours read backwards
  # relative to Excel's own chart. Reshaped into long format (one row per
  # scenario per parameter) so ggplot can map fill to an explicit factor and
  # produce a real legend, which the previous version also didn't have.
  df_long <- rbind(
    data.frame(label = df$label, scenario = "Lower Scenario",
               val = df$low_val, stringsAsFactors = FALSE),
    data.frame(label = df$label, scenario = "Upper Scenario",
               val = df$high_val, stringsAsFactors = FALSE)
  )
  df_long$scenario <- factor(df_long$scenario, levels = c("Lower Scenario", "Upper Scenario"))
  df_long$bar_min <- pmin(df_long$val, base_val)
  df_long$bar_max <- pmax(df_long$val, base_val)

  p <- ggplot(df_long) +
    geom_rect(aes(ymin = as.numeric(label) - 0.35,
                  ymax = as.numeric(label) + 0.35,
                  xmin = bar_min, xmax = bar_max, fill = scenario),
              alpha = 0.85) +
    scale_fill_manual(values = c("Lower Scenario" = "#3b82f6", "Upper Scenario" = "#f97316"),
                       name = NULL) +
    # Base case line
    geom_vline(xintercept = base_val, linetype = "dashed", color = "#1e293b", linewidth = 0.7) +
    # Labels
    scale_y_continuous(breaks = seq_along(levels(df$label)), labels = levels(df$label)) +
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
      legend.position = "bottom",
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text.y = element_text(size = 10, colour = "black"),
      axis.text.x = element_text(colour = "black")
    )
  
  p
}
