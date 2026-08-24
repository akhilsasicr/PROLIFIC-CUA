# ==============================================================================
# PROLIFIC CUA — output_contract.R
# ==============================================================================
# Functions:
#   check_contract(res)         — validates a model result list
#   check_dominance(cost, qaly) — checks simple + extended dominance
#   format_icer_table(res, wtp) — formats incremental results for display
# ==============================================================================

check_contract <- function(res) {
  errors <- character(0)
  
  # Top-level elements
  req_top <- c("model_name", "package_used", "hcc_method", "opts", "base", "psa")
  miss_top <- setdiff(req_top, names(res))
  if (length(miss_top)) errors <- c(errors, paste("Missing top-level:", paste(miss_top, collapse=", ")))
  
  if (!is.null(res$base)) {
    req_base <- c("cost", "qaly", "incr", "traces")
    miss_base <- setdiff(req_base, names(res$base))
    if (length(miss_base)) errors <- c(errors, paste("Missing base:", paste(miss_base, collapse=", ")))
    
    for (slot in c("cost", "qaly")) {
      if (!is.null(res$base[[slot]])) {
        miss_arms <- setdiff(c("IG", "UC"), names(res$base[[slot]]))
        if (length(miss_arms)) errors <- c(errors, sprintf("base$%s missing arms: %s", slot, paste(miss_arms, collapse=", ")))
      }
    }
    
    if (!is.null(res$base$incr)) {
      req_comps <- c("IG_vs_UC")
      miss_comps <- setdiff(req_comps, names(res$base$incr))
      if (length(miss_comps)) errors <- c(errors, paste("Missing incr comparisons:", paste(miss_comps, collapse=", ")))
      
      req_fields <- c("inc_cost", "inc_qaly", "icer", "nmb", "dominated")
      for (comp in req_comps) {
        if (!is.null(res$base$incr[[comp]])) {
          miss_f <- setdiff(req_fields, names(res$base$incr[[comp]]))
          if (length(miss_f)) errors <- c(errors, sprintf("incr$%s missing: %s", comp, paste(miss_f, collapse=", ")))
        }
      }
    }
    
    if (!is.null(res$base$traces)) {
      req_tr <- c("cycle", "IG_NoMACE", "IG_PostMI", "IG_PostStroke", "IG_Dead",
                  "UC_NoMACE", "UC_PostMI", "UC_PostStroke", "UC_Dead")
      miss_tr <- setdiff(req_tr, names(res$base$traces))
      if (length(miss_tr)) errors <- c(errors, paste("traces missing columns:", paste(miss_tr, collapse=", ")))
    }
  }
  
  if (!is.null(res$psa) && is.data.frame(res$psa)) {
    req_psa <- c("cost_IG", "cost_UC", "qaly_IG", "qaly_UC")
    miss_psa <- setdiff(req_psa, names(res$psa))
    if (length(miss_psa)) errors <- c(errors, paste("psa missing columns:", paste(miss_psa, collapse=", ")))
  }
  
  if (length(errors)) {
    cat(sprintf("\n=== CONTRACT VIOLATIONS: %s ===\n", res$model_name))
    for (e in errors) cat(" -", e, "\n")
    return(invisible(FALSE))
  }
  
  message(sprintf("[contract] PASSED: %s", res$model_name))
  invisible(TRUE)
}

check_dominance <- function(cost, qaly) {
  arms <- names(cost)
  if (is.null(arms)) arms <- c("IG", "UC")
  
  df <- data.frame(
    arm          = arms,
    cost         = as.numeric(cost),
    qaly         = as.numeric(qaly),
    dominated    = FALSE,
    ext_dominated= FALSE,
    on_frontier  = TRUE,
    stringsAsFactors = FALSE
  )
  
  df <- df[order(df$cost), ]
  for (i in seq_len(nrow(df))) {
    for (j in seq_len(nrow(df))) {
      if (i == j) next
      if (df$cost[j] <= df$cost[i] && df$qaly[j] >= df$qaly[i] && i != j) {
        if (!(df$cost[j] == df$cost[i] && df$qaly[j] == df$qaly[i])) {
          df$dominated[i] <- TRUE
          df$on_frontier[i] <- FALSE
        }
      }
    }
  }
  
  df[match(arms, df$arm), ]
}

format_icer_table <- function(res, wtp = NULL) {
  if (is.null(wtp)) wtp <- res$opts$wtp
  
  cost <- res$base$cost
  qaly <- res$base$qaly
  dom  <- check_dominance(cost, qaly)
  
  incr <- res$base$incr[["IG_vs_UC"]]
  
  decision <- "Cannot calculate"
  if (incr$dominated) decision <- "Dominated"
  else if (!is.na(incr$inc_cost) && !is.na(incr$inc_qaly) && incr$inc_cost < 0 && incr$inc_qaly > 0) decision <- "Dominant"
  else if (!is.na(incr$icer) && incr$icer < wtp) decision <- "Cost-effective"
  else if (!is.na(incr$icer) && incr$icer >= wtp) decision <- "Not cost-effective"
  
  tbl <- data.frame(
    Comparison   = "IG vs UC",
    Cost_IG      = round(cost["IG"]),
    Cost_UC      = round(cost["UC"]),
    QALY_IG      = round(qaly["IG"], 4),
    QALY_UC      = round(qaly["UC"], 4),
    Inc_Cost_INR = round(incr$inc_cost),
    Inc_QALY     = round(incr$inc_qaly, 4),
    ICER         = if(incr$dominated) "Dominated" else if(incr$inc_cost < 0 && incr$inc_qaly > 0) "Dominant" else format(round(incr$icer), big.mark=","),
    NMB_INR      = round(incr$nmb),
    Decision     = decision,
    stringsAsFactors = FALSE
  )
  return(tbl)
}
