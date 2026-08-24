# ==============================================================================
# PROLIFIC CUA — engine_baseR.R
# ==============================================================================
# Full base R matrix-algebra Markov engine for cross-validation.
# Explicit matrix multiplication — no package dependencies.
# ==============================================================================

# ── PSA distribution helpers — SE-based (matches Excel ±20% method of moments) ──

mom_beta_se <- function(mean, se) {
  var <- se^2
  if (var >= mean * (1 - mean)) var <- mean * (1 - mean) * 0.95
  alpha <- mean * (mean * (1 - mean) / var - 1)
  beta  <- (1 - mean) * (mean * (1 - mean) / var - 1)
  list(alpha = max(alpha, 0.1), beta = max(beta, 0.1))
}

mom_gamma_se <- function(mean, se) {
  shape <- (mean / se)^2
  rate  <- mean / se^2
  list(shape = max(shape, 0.1), rate = max(rate, 1e-6))
}

se_prob <- function(mean, pct = 0.20) {
  upper <- min(1, mean * (1 + pct))
  lower <- max(0, mean * (1 - pct))
  (upper - lower) / 3.92
}

se_util <- function(mean, pct = 0.20) {
  upper <- min(0.9999, mean + (1 - mean) * pct)
  lower <- mean - (1 - mean) * pct
  (upper - lower) / 3.92
}

se_cost <- function(mean, pct = 0.20) {
  upper <- mean * (1 + pct)
  lower <- max(0, mean * (1 - pct))
  (upper - lower) / 3.92
}

se_disutil <- function(mean, pct = 0.20) {
  upper <- abs(mean) * (1 + pct)
  lower <- abs(mean) * (1 - pct)
  (upper - lower) / 3.92
}

draw_psa_params <- function(bp, n) {
  # Pre-compute fixed ratios and increments for correlated IG parameters
  ratio_MI     <- bp$p_MI_IG      / bp$p_MI_UC
  ratio_Stroke <- bp$p_Stroke_IG  / bp$p_Stroke_UC
  ratio_cIntIG <- bp$c_int_IG     / bp$c_int_UC
  ratio_cAnnIG <- bp$c_annTx_NM_IG / bp$c_annTx_NM_UC
  diff_uNM     <- bp$u_NM_IG     - bp$u_NM_UC
  diff_upMI    <- bp$u_pMI_IG    - bp$u_pMI_UC
  diff_upSt    <- bp$u_pSt_IG    - bp$u_pSt_UC
  
  # Pre-compute distribution parameters
  d_pMI_UC    <- mom_beta_se(bp$p_MI_UC,       se_prob(bp$p_MI_UC))
  d_pSt_UC    <- mom_beta_se(bp$p_Stroke_UC,   se_prob(bp$p_Stroke_UC))
  d_CFR_MI    <- mom_beta_se(bp$CFR_MI,        se_prob(bp$CFR_MI))
  d_CFR_St    <- mom_beta_se(bp$CFR_Stroke,    se_prob(bp$CFR_Stroke))
  d_prMI      <- mom_beta_se(bp$p_rMI,         se_prob(bp$p_rMI))
  d_prSt      <- mom_beta_se(bp$p_rStroke,     se_prob(bp$p_rStroke))
  d_pexMI     <- mom_beta_se(bp$p_ex_MI,       se_prob(bp$p_ex_MI))
  d_pexSt     <- mom_beta_se(bp$p_ex_Stroke,   se_prob(bp$p_ex_Stroke))
  d_uNM_UC    <- mom_beta_se(bp$u_NM_UC,       se_util(bp$u_NM_UC))
  d_upMI_UC   <- mom_beta_se(bp$u_pMI_UC,      se_util(bp$u_pMI_UC))
  d_upSt_UC   <- mom_beta_se(bp$u_pSt_UC,      se_util(bp$u_pSt_UC))
  d_duMI      <- mom_beta_se(abs(bp$du_MI),    se_disutil(bp$du_MI))
  d_duSt      <- mom_beta_se(abs(bp$du_Stroke),se_disutil(bp$du_Stroke))
  d_cIntUC    <- mom_gamma_se(bp$c_int_UC,       se_cost(bp$c_int_UC))
  d_cAnnNM_UC <- mom_gamma_se(bp$c_annTx_NM_UC,  se_cost(bp$c_annTx_NM_UC))
  d_cAnnpMI   <- mom_gamma_se(bp$c_annTx_pMI,    se_cost(bp$c_annTx_pMI))
  d_cAnnpSt   <- mom_gamma_se(bp$c_annTx_pSt,    se_cost(bp$c_annTx_pSt))
  d_cIdxMI    <- mom_gamma_se(bp$c_index_MI,      se_cost(bp$c_index_MI))
  d_cIdxSt    <- mom_gamma_se(bp$c_index_Stroke,  se_cost(bp$c_index_Stroke))
  d_cRecMI    <- mom_gamma_se(bp$c_recur_MI,      se_cost(bp$c_recur_MI))
  d_cRecSt    <- mom_gamma_se(bp$c_recur_Stroke,  se_cost(bp$c_recur_Stroke))
  
  draws <- vector("list", n)
  
  for (i in seq_len(n)) {
    p <- bp
    
    # Step 1 — Sample UC and shared parameters independently
    p$p_MI_UC     <- rbeta(1, d_pMI_UC$alpha,   d_pMI_UC$beta)
    p$p_Stroke_UC <- rbeta(1, d_pSt_UC$alpha,   d_pSt_UC$beta)
    p$CFR_MI      <- rbeta(1, d_CFR_MI$alpha,   d_CFR_MI$beta)
    p$CFR_Stroke  <- rbeta(1, d_CFR_St$alpha,   d_CFR_St$beta)
    p$p_rMI       <- rbeta(1, d_prMI$alpha,     d_prMI$beta)
    p$p_rStroke   <- rbeta(1, d_prSt$alpha,     d_prSt$beta)
    p$p_ex_MI     <- rbeta(1, d_pexMI$alpha,    d_pexMI$beta)
    p$p_ex_Stroke <- rbeta(1, d_pexSt$alpha,    d_pexSt$beta)
    p$u_NM_UC     <- rbeta(1, d_uNM_UC$alpha,   d_uNM_UC$beta)
    p$u_pMI_UC    <- rbeta(1, d_upMI_UC$alpha,  d_upMI_UC$beta)
    p$u_pSt_UC    <- rbeta(1, d_upSt_UC$alpha,  d_upSt_UC$beta)
    p$du_MI       <- -rbeta(1, d_duMI$alpha,    d_duMI$beta)
    p$du_Stroke   <- -rbeta(1, d_duSt$alpha,    d_duSt$beta)
    p$c_int_UC      <- rgamma(1, d_cIntUC$shape,    rate = d_cIntUC$rate)
    p$c_annTx_NM_UC <- rgamma(1, d_cAnnNM_UC$shape, rate = d_cAnnNM_UC$rate)
    p$c_annTx_pMI   <- rgamma(1, d_cAnnpMI$shape,   rate = d_cAnnpMI$rate)
    p$c_annTx_pSt   <- rgamma(1, d_cAnnpSt$shape,   rate = d_cAnnpSt$rate)
    p$c_index_MI    <- rgamma(1, d_cIdxMI$shape,     rate = d_cIdxMI$rate)
    p$c_index_Stroke <- rgamma(1, d_cIdxSt$shape,    rate = d_cIdxSt$rate)
    p$c_recur_MI    <- rgamma(1, d_cRecMI$shape,     rate = d_cRecMI$rate)
    p$c_recur_Stroke <- rgamma(1, d_cRecSt$shape,    rate = d_cRecSt$rate)
    
    # Step 2 — Derive correlated IG parameters from UC
    p$p_MI_IG       <- p$p_MI_UC      * ratio_MI
    p$p_Stroke_IG   <- p$p_Stroke_UC  * ratio_Stroke
    p$c_int_IG      <- p$c_int_UC     * ratio_cIntIG
    p$c_annTx_NM_IG <- p$c_annTx_NM_UC * ratio_cAnnIG
    p$u_NM_IG       <- pmin(1, p$u_NM_UC  + diff_uNM)
    p$u_pMI_IG      <- pmin(1, p$u_pMI_UC + diff_upMI)
    p$u_pSt_IG      <- pmin(1, p$u_pSt_UC + diff_upSt)
    
    draws[[i]] <- p
  }
  
  draws
}

# ── Core deterministic model ─────────────────────────────────────────────────
run_model_baseR <- function(params, opts, hcc_method, psa = FALSE) {
  
  run_det <- function(p) {
    n_cyc <- opts$n_cycles
    
    # Precompute background mortality vector
    v_p_bg <- p$get_mort_bg(opts$age_start + (1:n_cyc))
    
    # Initialize traces (proportions, not counts)
    tr_IG <- matrix(0, nrow = n_cyc + 1, ncol = 4)
    tr_UC <- matrix(0, nrow = n_cyc + 1, ncol = 4)
    tr_IG[1, ] <- c(1, 0, 0, 0)
    tr_UC[1, ] <- c(1, 0, 0, 0)
    
    q_cyc_IG <- numeric(n_cyc); q_cyc_UC <- numeric(n_cyc)
    c_cyc_IG <- numeric(n_cyc); c_cyc_UC <- numeric(n_cyc)
    
    # Transition loop
    for (t in 1:n_cyc) {
      p_bg <- v_p_bg[t]
      
      # ─── UC Transitions ───
      S1_uc <- tr_UC[t, 1]
      S2_uc <- tr_UC[t, 2]
      S3_uc <- tr_UC[t, 3]
      S4_uc <- tr_UC[t, 4]
      
      Index_MI_uc <- S1_uc * p$p_MI_UC
      Index_Stroke_uc <- S1_uc * p$p_Stroke_UC
      Acute_Death_MI_uc <- Index_MI_uc * p$CFR_MI
      Acute_Death_Stroke_uc <- Index_Stroke_uc * p$CFR_Stroke
      Index_MI_surv_uc <- Index_MI_uc - Acute_Death_MI_uc
      Index_Stroke_surv_uc <- Index_Stroke_uc - Acute_Death_Stroke_uc
      
      Recurrent_MI_uc <- S2_uc * p$p_rMI
      Recurrent_Stroke_uc <- S3_uc * p$p_rStroke
      Death_Re_MI_uc <- Recurrent_MI_uc * p$CFR_MI
      Death_Re_Stroke_uc <- Recurrent_Stroke_uc * p$CFR_Stroke
      
      No_Rec_MI_uc <- S2_uc - Recurrent_MI_uc
      No_Rec_Stroke_uc <- S3_uc - Recurrent_Stroke_uc
      Death_post_MI_uc <- No_Rec_MI_uc * p$p_ex_MI
      Death_post_Stroke_uc <- No_Rec_Stroke_uc * p$p_ex_Stroke
      
      Background_EF_uc <- S1_uc - Index_MI_uc - Index_Stroke_uc
      BG_Death_EF_uc <- Background_EF_uc * p_bg
      
      BG_Death_Post_MI_uc <- (S2_uc - Death_Re_MI_uc - Death_post_MI_uc) * p_bg
      BG_Death_Post_Stroke_uc <- (S3_uc - Death_Re_Stroke_uc - Death_post_Stroke_uc) * p_bg
      
      tr_UC[t+1, 1] <- Background_EF_uc - BG_Death_EF_uc
      tr_UC[t+1, 2] <- S2_uc - Death_Re_MI_uc - Death_post_MI_uc - BG_Death_Post_MI_uc + Index_MI_surv_uc
      tr_UC[t+1, 3] <- S3_uc - Death_Re_Stroke_uc - Death_post_Stroke_uc - BG_Death_Post_Stroke_uc + Index_Stroke_surv_uc
      tr_UC[t+1, 4] <- S4_uc + BG_Death_EF_uc + Death_post_Stroke_uc + Death_post_MI_uc + Death_Re_Stroke_uc + Death_Re_MI_uc + Acute_Death_Stroke_uc + Acute_Death_MI_uc + BG_Death_Post_MI_uc + BG_Death_Post_Stroke_uc
      
      # ─── IG Transitions ───
      S1_ig <- tr_IG[t, 1]
      S2_ig <- tr_IG[t, 2]
      S3_ig <- tr_IG[t, 3]
      S4_ig <- tr_IG[t, 4]
      
      Index_MI_ig <- S1_ig * p$p_MI_IG
      Index_Stroke_ig <- S1_ig * p$p_Stroke_IG
      Acute_Death_MI_ig <- Index_MI_ig * p$CFR_MI
      Acute_Death_Stroke_ig <- Index_Stroke_ig * p$CFR_Stroke
      Index_MI_surv_ig <- Index_MI_ig - Acute_Death_MI_ig
      Index_Stroke_surv_ig <- Index_Stroke_ig - Acute_Death_Stroke_ig
      
      Recurrent_MI_ig <- S2_ig * p$p_rMI
      Recurrent_Stroke_ig <- S3_ig * p$p_rStroke
      Death_Re_MI_ig <- Recurrent_MI_ig * p$CFR_MI
      Death_Re_Stroke_ig <- Recurrent_Stroke_ig * p$CFR_Stroke
      
      No_Rec_MI_ig <- S2_ig - Recurrent_MI_ig
      No_Rec_Stroke_ig <- S3_ig - Recurrent_Stroke_ig
      Death_post_MI_ig <- No_Rec_MI_ig * p$p_ex_MI
      Death_post_Stroke_ig <- No_Rec_Stroke_ig * p$p_ex_Stroke
      
      Background_EF_ig <- S1_ig - Index_MI_ig - Index_Stroke_ig
      BG_Death_EF_ig <- Background_EF_ig * p_bg
      
      BG_Death_Post_MI_ig <- (S2_ig - Death_Re_MI_ig - Death_post_MI_ig) * p_bg
      BG_Death_Post_Stroke_ig <- (S3_ig - Death_Re_Stroke_ig - Death_post_Stroke_ig) * p_bg
      
      tr_IG[t+1, 1] <- Background_EF_ig - BG_Death_EF_ig
      tr_IG[t+1, 2] <- S2_ig - Death_Re_MI_ig - Death_post_MI_ig - BG_Death_Post_MI_ig + Index_MI_surv_ig
      tr_IG[t+1, 3] <- S3_ig - Death_Re_Stroke_ig - Death_post_Stroke_ig - BG_Death_Post_Stroke_ig + Index_Stroke_surv_ig
      tr_IG[t+1, 4] <- S4_ig + BG_Death_EF_ig + Death_post_Stroke_ig + Death_post_MI_ig + Death_Re_Stroke_ig + Death_Re_MI_ig + Acute_Death_Stroke_ig + Acute_Death_MI_ig + BG_Death_Post_MI_ig + BG_Death_Post_Stroke_ig
      
      # ─── PAYOFFS (Life-table HCC for all states, all cycles) ───
      S1_uc_hcc <- (S1_uc + tr_UC[t+1, 1]) / 2
      S2_uc_hcc <- (S2_uc + tr_UC[t+1, 2]) / 2
      S3_uc_hcc <- (S3_uc + tr_UC[t+1, 3]) / 2
      
      S1_ig_hcc <- (S1_ig + tr_IG[t+1, 1]) / 2
      S2_ig_hcc <- (S2_ig + tr_IG[t+1, 2]) / 2
      S3_ig_hcc <- (S3_ig + tr_IG[t+1, 3]) / 2
      
      # ─── UC QALYs ───
      # Acute event disutilities use SURVIVOR probability (total × (1-CFR)), not total
      # probability — corrected 2026-07-31. Disutility magnitudes are empirically measured
      # in survivor populations (TTO/EQ-5D); applying them to non-survivors double-counts
      # the mortality QALY loss already captured by the transition to Dead. Matches the
      # corresponding Excel correction (M Trace IG/UC, columns BH-BK).
      q_cyc_UC[t] <- S1_uc_hcc * p$u_NM_UC +
                     S2_uc_hcc * p$u_pMI_UC +
                     S3_uc_hcc * p$u_pSt_UC -
                     (S1_uc * p$p_MI_UC * (1 - p$CFR_MI)) * abs(p$du_MI) -
                     (S1_uc * p$p_Stroke_UC * (1 - p$CFR_Stroke)) * abs(p$du_Stroke) -
                     (Recurrent_MI_uc * (1 - p$CFR_MI)) * abs(p$du_MI) -
                     (Recurrent_Stroke_uc * (1 - p$CFR_Stroke)) * abs(p$du_Stroke)
      
      # ─── IG QALYs ───
      # Same survivor-probability convention as UC above.
      q_cyc_IG[t] <- S1_ig_hcc * p$u_NM_IG +
                     S2_ig_hcc * p$u_pMI_IG +
                     S3_ig_hcc * p$u_pSt_IG -
                     (S1_ig * p$p_MI_IG * (1 - p$CFR_MI)) * abs(p$du_MI) -
                     (S1_ig * p$p_Stroke_IG * (1 - p$CFR_Stroke)) * abs(p$du_Stroke) -
                     (Recurrent_MI_ig * (1 - p$CFR_MI)) * abs(p$du_MI) -
                     (Recurrent_Stroke_ig * (1 - p$CFR_Stroke)) * abs(p$du_Stroke)
      
      # ─── UC Costs ───
      # Intervention cost: only applied to cohort in cycle 1
      c_int_uc <- if (t == 1) p$c_int_UC else 0
      c_cyc_UC[t] <-
        S1_uc_hcc * (c_int_uc + p$c_annTx_NM_UC) +
        S1_uc * p$p_MI_UC * (c_int_uc + p$c_index_MI) +
        S1_uc * p$p_Stroke_UC * (c_int_uc + p$c_index_Stroke) +
        S2_uc_hcc * (c_int_uc + p$c_annTx_pMI) +
        S2_uc * p$p_rMI * (c_int_uc + p$c_recur_MI) +
        S3_uc_hcc * (c_int_uc + p$c_annTx_pSt) +
        S3_uc * p$p_rStroke * (c_int_uc + p$c_recur_Stroke)
      
      # ─── IG Costs ───
      c_int_ig <- if (t == 1) p$c_int_IG else 0
      c_cyc_IG[t] <-
        S1_ig_hcc * (c_int_ig + p$c_annTx_NM_IG) +
        S1_ig * p$p_MI_IG * (c_int_ig + p$c_index_MI) +
        S1_ig * p$p_Stroke_IG * (c_int_ig + p$c_index_Stroke) +
        S2_ig_hcc * (c_int_ig + p$c_annTx_pMI) +
        S2_ig * p$p_rMI * (c_int_ig + p$c_recur_MI) +
        S3_ig_hcc * (c_int_ig + p$c_annTx_pSt) +
        S3_ig * p$p_rStroke * (c_int_ig + p$c_recur_Stroke)
      }
    
    # Discount vectors (first cycle undiscounted)
    disc_c <- 1 / (1 + opts$dr_costs)^( (1:n_cyc) - 1 )
    disc_q <- 1 / (1 + opts$dr_qalys)^( (1:n_cyc) - 1 )
    
    total_c_IG <- sum(c_cyc_IG * disc_c) * opts$n_cohort
    total_c_UC <- sum(c_cyc_UC * disc_c) * opts$n_cohort
    total_q_IG <- sum(q_cyc_IG * disc_q) * opts$n_cohort
    total_q_UC <- sum(q_cyc_UC * disc_q) * opts$n_cohort
    
    list(
      cost = c(IG = total_c_IG, UC = total_c_UC),
      qaly = c(IG = total_q_IG, UC = total_q_UC),
      traces = list(IG = tr_IG, UC = tr_UC)
    )
  }
  
  # Run Deterministic
  det <- run_det(params)
  
  ic <- det$cost["IG"] - det$cost["UC"]
  ie <- det$qaly["IG"] - det$qaly["UC"]
  
  res <- list(
    model_name = "PROLIFIC_BaseR",
    package_used = "base",
    hcc_method = hcc_method,
    opts = opts,
    base = list(
      cost = det$cost,
      qaly = det$qaly,
      incr = list(
        IG_vs_UC = list(
          inc_cost = unname(ic),
          inc_qaly = unname(ie),
          icer = unname(ic / ie),
          nmb = unname(ie * opts$wtp - ic),
          dominated = (ic > 0 && ie < 0)
        )
      ),
      traces = data.frame(
        cycle = 0:opts$n_cycles,
        IG_NoMACE = det$traces$IG[,1] * opts$n_cohort,
        IG_PostMI = det$traces$IG[,2] * opts$n_cohort,
        IG_PostStroke = det$traces$IG[,3] * opts$n_cohort,
        IG_Dead = det$traces$IG[,4] * opts$n_cohort,
        UC_NoMACE = det$traces$UC[,1] * opts$n_cohort,
        UC_PostMI = det$traces$UC[,2] * opts$n_cohort,
        UC_PostStroke = det$traces$UC[,3] * opts$n_cohort,
        UC_Dead = det$traces$UC[,4] * opts$n_cohort
      )
    ),
    psa = NULL
  )
  
  # ── PSA with proper distributions ──
  if (psa) {
    n <- opts$n_psa
    if (!is.null(opts$psa_seed)) set.seed(opts$psa_seed)
    psa_draws <- draw_psa_params(params, n)
    
    psa_res <- data.frame(
      cost_IG = numeric(n), cost_UC = numeric(n),
      qaly_IG = numeric(n), qaly_UC = numeric(n)
    )
    
    # Store parameter draws for VOI analysis
    psa_param_matrix <- data.frame(
      p_MI_IG = numeric(n), p_MI_UC = numeric(n),
      p_Stroke_IG = numeric(n), p_Stroke_UC = numeric(n),
      CFR_MI = numeric(n), CFR_Stroke = numeric(n),
      p_rMI = numeric(n), p_rStroke = numeric(n),
      p_ex_MI = numeric(n), p_ex_Stroke = numeric(n),
      u_NM_IG = numeric(n), u_NM_UC = numeric(n),
      u_pMI_IG = numeric(n), u_pMI_UC = numeric(n),
      u_pSt_IG = numeric(n), u_pSt_UC = numeric(n),
      du_MI = numeric(n), du_Stroke = numeric(n),
      c_int_IG = numeric(n), c_int_UC = numeric(n),
      c_annTx_NM_IG = numeric(n), c_annTx_NM_UC = numeric(n),
      c_annTx_pMI = numeric(n), c_annTx_pSt = numeric(n),
      c_index_MI = numeric(n), c_index_Stroke = numeric(n),
      c_recur_MI = numeric(n), c_recur_Stroke = numeric(n)
    )
    
    for (i in seq_len(n)) {
      p_draw <- psa_draws[[i]]
      run_i <- run_det(p_draw)
      
      psa_res$cost_IG[i] <- run_i$cost["IG"]
      psa_res$cost_UC[i] <- run_i$cost["UC"]
      psa_res$qaly_IG[i] <- run_i$qaly["IG"]
      psa_res$qaly_UC[i] <- run_i$qaly["UC"]
      
      # Store draws
      psa_param_matrix$p_MI_IG[i]     <- p_draw$p_MI_IG
      psa_param_matrix$p_MI_UC[i]     <- p_draw$p_MI_UC
      psa_param_matrix$p_Stroke_IG[i] <- p_draw$p_Stroke_IG
      psa_param_matrix$p_Stroke_UC[i] <- p_draw$p_Stroke_UC
      psa_param_matrix$CFR_MI[i]      <- p_draw$CFR_MI
      psa_param_matrix$CFR_Stroke[i]  <- p_draw$CFR_Stroke
      psa_param_matrix$p_rMI[i]       <- p_draw$p_rMI
      psa_param_matrix$p_rStroke[i]   <- p_draw$p_rStroke
      psa_param_matrix$p_ex_MI[i]     <- p_draw$p_ex_MI
      psa_param_matrix$p_ex_Stroke[i] <- p_draw$p_ex_Stroke
      psa_param_matrix$u_NM_IG[i]     <- p_draw$u_NM_IG
      psa_param_matrix$u_NM_UC[i]     <- p_draw$u_NM_UC
      psa_param_matrix$u_pMI_IG[i]    <- p_draw$u_pMI_IG
      psa_param_matrix$u_pMI_UC[i]    <- p_draw$u_pMI_UC
      psa_param_matrix$u_pSt_IG[i]    <- p_draw$u_pSt_IG
      psa_param_matrix$u_pSt_UC[i]    <- p_draw$u_pSt_UC
      psa_param_matrix$du_MI[i]       <- p_draw$du_MI
      psa_param_matrix$du_Stroke[i]   <- p_draw$du_Stroke
      psa_param_matrix$c_int_IG[i]    <- p_draw$c_int_IG
      psa_param_matrix$c_int_UC[i]    <- p_draw$c_int_UC
      psa_param_matrix$c_annTx_NM_IG[i] <- p_draw$c_annTx_NM_IG
      psa_param_matrix$c_annTx_NM_UC[i] <- p_draw$c_annTx_NM_UC
      psa_param_matrix$c_annTx_pMI[i] <- p_draw$c_annTx_pMI
      psa_param_matrix$c_annTx_pSt[i] <- p_draw$c_annTx_pSt
      psa_param_matrix$c_index_MI[i]  <- p_draw$c_index_MI
      psa_param_matrix$c_index_Stroke[i] <- p_draw$c_index_Stroke
      psa_param_matrix$c_recur_MI[i]  <- p_draw$c_recur_MI
      psa_param_matrix$c_recur_Stroke[i] <- p_draw$c_recur_Stroke
    }
    
    res$psa <- psa_res
    res$psa_params <- psa_param_matrix
  }
  
  return(res)
}
