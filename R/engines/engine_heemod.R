# ==============================================================================
# PROLIFIC CUA — engine_heemod.R
# ==============================================================================
# Real heemod Markov engine using native heemod functions:
#   define_parameters(), define_transition(), define_state(),
#   run_model(), define_psa(), run_psa()
# ==============================================================================

library(heemod)

# ── PSA helpers — SE-based, matching engine_baseR.R's actual convention ──────
# BUG FIX (2026-08-24): this used to be a flat cv=0.25 (25% of the mean) for
# ALL Beta-distributed parameters, including utilities with means near 1
# (e.g. u_NM_IG ~ 0.90). For a mean that close to 1, a 25%-of-mean SD is
# far too wide for a Beta distribution to represent with a sensible shape:
# it produces alpha,beta < 1 ("bathtub"/U-shaped, mass piled up near 0 AND
# 1), not a normal-ish distribution centred near the mean. Running the PSA
# with this actually in effect (previously blocked by the define_psa()
# scoping bug above, so never before exposed) produced wildly wrong PSA
# means (mean QALY collapsing far below the deterministic value, sometimes
# flipping which arm looks better). The project's own documented PSA
# convention (README "Uncertainty analysis"; engine_baseR.R, which is
# validated exact vs Excel) is SE-based: ±20% of the mean, divided by
# 3.92 (95% CI half-width under approximate normality) for probabilities
# and costs, and "20% of the distance remaining to 1" for utilities
# specifically (so the upper bound can never exceed 1 even for utilities
# already close to 1). Reproduced verbatim here so heemod's PSA uses the
# same convention as the validated baseR engine, instead of its own
# unrelated ad-hoc cv=0.25.
se_prob_heemod <- function(mean, pct = 0.20) {
  upper <- min(1, mean * (1 + pct))
  lower <- max(0, mean * (1 - pct))
  (upper - lower) / 3.92
}

se_util_heemod <- function(mean, pct = 0.20) {
  upper <- min(0.9999, mean + (1 - mean) * pct)
  lower <- mean - (1 - mean) * pct
  (upper - lower) / 3.92
}

se_cost_heemod <- function(mean, pct = 0.20) {
  upper <- mean * (1 + pct)
  lower <- max(0, mean * (1 - pct))
  (upper - lower) / 3.92
}

se_disutil_heemod <- function(mean, pct = 0.20) {
  upper <- abs(mean) * (1 + pct)
  lower <- abs(mean) * (1 - pct)
  (upper - lower) / 3.92
}

mom_beta_heemod <- function(mean, se) {
  if (mean <= 0 || mean >= 1 || se <= 0) return(list(alpha = 100 * mean, beta = 100 * (1 - mean)))
  var <- se^2
  if (var >= mean * (1 - mean)) var <- mean * (1 - mean) * 0.95
  alpha <- mean * (mean * (1 - mean) / var - 1)
  beta  <- (1 - mean) * (mean * (1 - mean) / var - 1)
  list(alpha = max(alpha, 0.1), beta = max(beta, 0.1))
}

mom_gamma_heemod <- function(mean, se) {
  if (mean <= 0 || se <= 0) return(list(mean = max(mean, 1), sd = max(mean, 1) * 0.1))
  list(mean = mean, sd = se)
}

# ==============================================================================
# Main engine function
# ==============================================================================
run_model_heemod <- function(params, opts, hcc_method, psa = FALSE) {

  # ── Map HCC method to heemod terms ──
  hcc_heemod <- switch(
    hcc_method,
    "life-table" = "life-table",
    "half-cycle" = "life-table",
    "beginning"  = "beginning",
    "end"        = "end",
    "life-table"
  )

  # ── Define parameters ──
  # All arm-specific values use dispatch_strategy().
  # model_time is used (NOT state_time) for year-1 intervention cost.
  # Background mortality is looked up via params$get_mort_bg().
  par <- define_parameters(
    # Time / age
    age       = opts$age_start + model_time - 1,
    p_mort_bg = params$get_mort_bg(age),

    # Discount rates (for use in state value discount())
    dr_cost = opts$dr_costs,
    dr_qaly = opts$dr_qalys,

    # Arm-specific event probabilities
    p_MI     = dispatch_strategy(IG = params$p_MI_IG,     UC = params$p_MI_UC),
    p_Stroke = dispatch_strategy(IG = params$p_Stroke_IG, UC = params$p_Stroke_UC),

    # Shared clinical probabilities
    v_CFR_MI      = params$CFR_MI,
    v_CFR_Stroke  = params$CFR_Stroke,
    v_p_rMI       = params$p_rMI,
    v_p_rStroke   = params$p_rStroke,
    v_p_ex_MI     = params$p_ex_MI,
    v_p_ex_Stroke = params$p_ex_Stroke,

    # Costs — arm-specific
    c_int = dispatch_strategy(
      IG = ifelse(model_time == 1, params$c_int_IG, 0),
      UC = ifelse(model_time == 1, params$c_int_UC, 0)
    ),
    c_annTx = dispatch_strategy(IG = params$c_annTx_NM_IG, UC = params$c_annTx_NM_UC),

    # Shared costs
    v_c_index_MI      = params$c_index_MI,
    v_c_index_Stroke  = params$c_index_Stroke,
    v_c_annTx_pMI     = params$c_annTx_pMI,
    v_c_annTx_pSt     = params$c_annTx_pSt,
    v_c_recur_MI      = params$c_recur_MI,
    v_c_recur_Stroke  = params$c_recur_Stroke,

    # Utilities — arm-specific
    u_NM  = dispatch_strategy(IG = params$u_NM_IG,  UC = params$u_NM_UC),
    u_pMI = dispatch_strategy(IG = params$u_pMI_IG, UC = params$u_pMI_UC),
    u_pSt = dispatch_strategy(IG = params$u_pSt_IG, UC = params$u_pSt_UC),

    # Shared disutilities
    v_du_MI     = params$du_MI,
    v_du_Stroke = params$du_Stroke,

    # Derived transition probabilities
    p_enter_pMI = p_MI     * (1 - v_CFR_MI),
    p_enter_pSt = p_Stroke * (1 - v_CFR_Stroke),

    p_death_NoMACE = pmin(
      1 - p_enter_pMI - p_enter_pSt,
      p_MI * v_CFR_MI + p_Stroke * v_CFR_Stroke +
        (1 - p_MI - p_Stroke) * p_mort_bg
    ),
    p_death_PostMI = pmin(
      1,
      v_p_rMI * v_CFR_MI + (1 - v_p_rMI) * v_p_ex_MI +
        (1 - v_p_rMI * v_CFR_MI - (1 - v_p_rMI) * v_p_ex_MI) * p_mort_bg
    ),
    p_death_PostSt = pmin(
      1,
      v_p_rStroke * v_CFR_Stroke + (1 - v_p_rStroke) * v_p_ex_Stroke +
        (1 - v_p_rStroke * v_CFR_Stroke - (1 - v_p_rStroke) * v_p_ex_Stroke) * p_mort_bg
    )
  )

  # ── Transition matrix (4×4) ──
  mat <- define_transition(
    state_names = c("NoMACE", "PostMI", "PostStroke", "Dead"),
    C, p_enter_pMI, p_enter_pSt, p_death_NoMACE,
    0, C,           0,           p_death_PostMI,
    0, 0,           C,           p_death_PostSt,
    0, 0,           0,           1
  )

  # ── State definitions (cost & qaly with discounting) ──
  state_NoMACE <- define_state(
    cost = discount(
      c_annTx + c_int +
        p_MI * v_c_index_MI +
        p_Stroke * v_c_index_Stroke,
      r = dr_cost
    ),
    qaly = discount(
      u_NM -
        p_MI * (1 - v_CFR_MI) * abs(v_du_MI) -
        p_Stroke * (1 - v_CFR_Stroke) * abs(v_du_Stroke),
      r = dr_qaly
    )
  )

  state_PostMI <- define_state(
    cost = discount(
      v_c_annTx_pMI + v_p_rMI * v_c_recur_MI,
      r = dr_cost
    ),
    qaly = discount(
      u_pMI - v_p_rMI * (1 - v_CFR_MI) * abs(v_du_MI),
      r = dr_qaly
    )
  )

  state_PostSt <- define_state(
    cost = discount(
      v_c_annTx_pSt + v_p_rStroke * v_c_recur_Stroke,
      r = dr_cost
    ),
    qaly = discount(
      u_pSt - v_p_rStroke * (1 - v_CFR_Stroke) * abs(v_du_Stroke),
      r = dr_qaly
    )
  )

  state_Dead <- define_state(
    cost = 0,
    qaly = 0
  )

  # ── Define strategies ──
  strat_IG <- define_strategy(
    transition = mat,
    NoMACE     = state_NoMACE,
    PostMI     = state_PostMI,
    PostStroke = state_PostSt,
    Dead       = state_Dead
  )

  strat_UC <- define_strategy(
    transition = mat,
    NoMACE     = state_NoMACE,
    PostMI     = state_PostMI,
    PostStroke = state_PostSt,
    Dead       = state_Dead
  )

  # ── Run model ──
  res_mod <- run_model(
    IG         = strat_IG,
    UC         = strat_UC,
    parameters = par,
    init       = c(opts$n_cohort, 0, 0, 0),
    cycles     = opts$n_cycles,
    method     = hcc_heemod,
    cost       = cost,
    effect     = qaly
  )

  # ── Extract base-case results ──
  summ <- summary(res_mod)

  # Get total cost and QALY per strategy from summary
  # summary(res_model) returns a list with $res_values
  res_values <- summ$res_values
  # res_values is a data.frame with columns like: cost, qaly per strategy

  # Extract costs and QALYs from the summary results
  # heemod summary structure: res_values has columns .strategy_names, cost, qaly, etc.
  cost_IG <- res_values$cost[res_values$.strategy_names == "IG"]
  cost_UC <- res_values$cost[res_values$.strategy_names == "UC"]
  qaly_IG <- res_values$qaly[res_values$.strategy_names == "IG"]
  qaly_UC <- res_values$qaly[res_values$.strategy_names == "UC"]

  # ── Extract Markov traces ──
  counts_raw <- heemod::get_counts(res_mod)
  # get_counts returns a data.frame with columns:
  #   .strategy_names, markov_cycle, state_names, count

  # Pivot to wide format
  traces_list <- list()
  for (strat in c("IG", "UC")) {
    sub <- counts_raw[counts_raw$.strategy_names == strat, ]
    states <- c("NoMACE", "PostMI", "PostStroke", "Dead")
    m <- matrix(NA, nrow = length(unique(sub$model_time)), ncol = 4)
    colnames(m) <- paste0(strat, "_", states)
    cycles_vec <- sort(unique(sub$model_time))
    for (j in seq_along(states)) {
      s_sub <- sub[sub$state_names == states[j], ]
      s_sub <- s_sub[order(s_sub$model_time), ]
      m[, j] <- s_sub$count
    }
    # Prepend cycle 0 row
    cycle_0_row <- c(opts$n_cohort, 0, 0, 0)
    m_full <- rbind(cycle_0_row, m)
    traces_list[[strat]] <- data.frame(cycle = c(0, cycles_vec), m_full, check.names = FALSE)
  }

  traces_df <- merge(traces_list[["IG"]], traces_list[["UC"]], by = "cycle")

  # ── Incrementals ──
  ic <- cost_IG - cost_UC
  ie <- qaly_IG - qaly_UC
  icer_val <- if (ie != 0) ic / ie else NA_real_
  nmb_val  <- ie * opts$wtp - ic
  dominated <- (ic > 0 && ie < 0)

  # ── Build output contract ──
  res <- list(
    model_name   = "PROLIFIC_heemod",
    package_used = "heemod",
    hcc_method   = hcc_method,
    opts         = opts,
    base = list(
      cost = c(IG = unname(cost_IG), UC = unname(cost_UC)),
      qaly = c(IG = unname(qaly_IG), UC = unname(qaly_UC)),
      incr = list(
        IG_vs_UC = list(
          inc_cost  = unname(ic),
          inc_qaly  = unname(ie),
          icer      = unname(icer_val),
          nmb       = unname(nmb_val),
          dominated = dominated
        )
      ),
      traces = traces_df
    ),
    psa        = NULL,
    psa_params = NULL
  )

  # ── PSA ──
  if (psa) {
    n_psa <- opts$n_psa
    if (!is.null(opts$psa_seed)) set.seed(opts$psa_seed)

    # Compute distribution parameters for define_psa()
    # Probabilities → Beta(shape1, shape2), SE = se_prob_heemod (±20% of mean / 3.92)
    d_pMI_IG  <- mom_beta_heemod(params$p_MI_IG,     se_prob_heemod(params$p_MI_IG))
    d_pMI_UC  <- mom_beta_heemod(params$p_MI_UC,     se_prob_heemod(params$p_MI_UC))
    d_pSt_IG  <- mom_beta_heemod(params$p_Stroke_IG, se_prob_heemod(params$p_Stroke_IG))
    d_pSt_UC  <- mom_beta_heemod(params$p_Stroke_UC, se_prob_heemod(params$p_Stroke_UC))
    d_CFR_MI  <- mom_beta_heemod(params$CFR_MI,      se_prob_heemod(params$CFR_MI))
    d_CFR_St  <- mom_beta_heemod(params$CFR_Stroke,  se_prob_heemod(params$CFR_Stroke))
    d_prMI    <- mom_beta_heemod(params$p_rMI,       se_prob_heemod(params$p_rMI))
    d_prSt    <- mom_beta_heemod(params$p_rStroke,   se_prob_heemod(params$p_rStroke))
    d_pexMI   <- mom_beta_heemod(params$p_ex_MI,     se_prob_heemod(params$p_ex_MI))
    d_pexSt   <- mom_beta_heemod(params$p_ex_Stroke, se_prob_heemod(params$p_ex_Stroke))

    # Utilities → Beta(shape1, shape2), SE = se_util_heemod (20% of distance remaining to 1, / 3.92)
    d_uNM_IG  <- mom_beta_heemod(params$u_NM_IG,  se_util_heemod(params$u_NM_IG))
    d_uNM_UC  <- mom_beta_heemod(params$u_NM_UC,  se_util_heemod(params$u_NM_UC))
    d_upMI_IG <- mom_beta_heemod(params$u_pMI_IG, se_util_heemod(params$u_pMI_IG))
    d_upMI_UC <- mom_beta_heemod(params$u_pMI_UC, se_util_heemod(params$u_pMI_UC))
    d_upSt_IG <- mom_beta_heemod(params$u_pSt_IG, se_util_heemod(params$u_pSt_IG))
    d_upSt_UC <- mom_beta_heemod(params$u_pSt_UC, se_util_heemod(params$u_pSt_UC))
    d_duMI    <- mom_beta_heemod(abs(params$du_MI),     se_disutil_heemod(params$du_MI))
    d_duSt    <- mom_beta_heemod(abs(params$du_Stroke), se_disutil_heemod(params$du_Stroke))

    # Costs → Gamma(mean, sd), SE = se_cost_heemod (±20% of mean / 3.92)
    d_cIntIG    <- mom_gamma_heemod(params$c_int_IG,        se_cost_heemod(params$c_int_IG))
    d_cIntUC    <- mom_gamma_heemod(params$c_int_UC,        se_cost_heemod(params$c_int_UC))
    d_cAnnNM_IG <- mom_gamma_heemod(params$c_annTx_NM_IG,   se_cost_heemod(params$c_annTx_NM_IG))
    d_cAnnNM_UC <- mom_gamma_heemod(params$c_annTx_NM_UC,   se_cost_heemod(params$c_annTx_NM_UC))
    d_cAnnpMI   <- mom_gamma_heemod(params$c_annTx_pMI,     se_cost_heemod(params$c_annTx_pMI))
    d_cAnnpSt   <- mom_gamma_heemod(params$c_annTx_pSt,     se_cost_heemod(params$c_annTx_pSt))
    d_cIdxMI    <- mom_gamma_heemod(params$c_index_MI,      se_cost_heemod(params$c_index_MI))
    d_cIdxSt    <- mom_gamma_heemod(params$c_index_Stroke,  se_cost_heemod(params$c_index_Stroke))
    d_cRecMI    <- mom_gamma_heemod(params$c_recur_MI,      se_cost_heemod(params$c_recur_MI))
    d_cRecSt    <- mom_gamma_heemod(params$c_recur_Stroke,  se_cost_heemod(params$c_recur_Stroke))

    # Build define_psa() — heemod uses formula syntax:
    #   param ~ distribution(args)
    # beta(shape1, shape2) for probabilities/utilities
    # gamma(mean, sd) for costs
    #
    # For dispatched parameters, we define PSA on the underlying
    # IG/UC-suffixed param names. We must re-define parameters to use
    # these PSA-varied names so dispatch_strategy picks them up.
    #
    # BUG FIX (2026-08-24): heemod's internal run_psa()/eval_resample() does
    # NOT preserve the calling environment for the formulas' RHS expressions
    # when it re-evaluates them per-draw (confirmed via traceback:
    # eval_resample -> mapply -> qbeta() errors "object 'd_pMI_IG' not
    # found" even though d_pMI_IG was in scope at define_psa() call time).
    # This means variable references like `d_pMI_IG$alpha` inside the
    # formulas silently fail at PSA-run time, not at definition time -- this
    # PSA path had apparently never been successfully run before. Fixed by
    # building each formula with the literal numeric alpha/beta/mean/sd
    # values already substituted in as constants, so nothing needs to be
    # looked up in any environment when heemod re-evaluates the formula.
    psa_formula <- function(varname, distname, arg1, arg2) {
      stats::as.formula(sprintf("%s ~ %s(%.15g, %.15g)", varname, distname, arg1, arg2))
    }

    # BUG FIX (2026-08-24), correlation structure: previously BOTH p_MI_IG_psa
    # and p_MI_UC_psa (and the other IG/UC pairs) had their own INDEPENDENT
    # Beta/Gamma distributions here -- meaning every PSA draw randomly
    # resampled IG and UC with no relationship between them at all. This
    # doesn't match the project's own validated PSA convention: baseR's
    # draw_psa_params() (engine_baseR.R) samples only the UC-side parameters
    # independently, then derives each IG-side parameter as a FIXED
    # ratio/difference of that same draw's UC value (preserving the trial's
    # observed relative treatment effect in every iteration; also confirmed
    # to match the Excel oracle's own RunPSA() VBA macro -- see
    # Supplementary Appendix S1.6). Independent IG/UC sampling instead lets
    # the treatment effect wash out or even reverse at random in a large
    # fraction of draws -- this was the root cause of the wildly-inflated
    # PSA CI and the ~38% of draws showing usual care "better" than the
    # intervention, which should essentially never happen given the model's
    # fixed relative effect. Fixed by removing the IG-side formulas below
    # entirely (only *_UC_psa keeps its own independent distribution) and
    # deriving p_MI/p_Stroke/c_int/c_annTx/u_NM/u_pMI/u_pSt for the IG arm
    # from the matching UC draw via the fixed ratio/difference in par_psa
    # below, exactly mirroring draw_psa_params()'s Step 1/Step 2 structure.
    psa_def <- do.call(define_psa, list(
      # ── Probabilities (Beta) — UC only; IG derived from UC via fixed ratio ──
      psa_formula("p_MI_UC_psa",     "beta", d_pMI_UC$alpha,  d_pMI_UC$beta),
      psa_formula("p_Stroke_UC_psa", "beta", d_pSt_UC$alpha,  d_pSt_UC$beta),
      psa_formula("v_CFR_MI",        "beta", d_CFR_MI$alpha,  d_CFR_MI$beta),
      psa_formula("v_CFR_Stroke",    "beta", d_CFR_St$alpha,  d_CFR_St$beta),
      psa_formula("v_p_rMI",         "beta", d_prMI$alpha,    d_prMI$beta),
      psa_formula("v_p_rStroke",     "beta", d_prSt$alpha,    d_prSt$beta),
      psa_formula("v_p_ex_MI",       "beta", d_pexMI$alpha,   d_pexMI$beta),
      psa_formula("v_p_ex_Stroke",   "beta", d_pexSt$alpha,   d_pexSt$beta),

      # ── Utilities (Beta) — UC only; IG derived from UC via fixed difference ──
      psa_formula("u_NM_UC_psa",     "beta", d_uNM_UC$alpha,  d_uNM_UC$beta),
      psa_formula("u_pMI_UC_psa",    "beta", d_upMI_UC$alpha, d_upMI_UC$beta),
      psa_formula("u_pSt_UC_psa",    "beta", d_upSt_UC$alpha, d_upSt_UC$beta),
      psa_formula("v_du_MI_abs",     "beta", d_duMI$alpha,    d_duMI$beta),
      psa_formula("v_du_Stroke_abs", "beta", d_duSt$alpha,    d_duSt$beta),

      # ── Costs (Gamma) — UC only; IG derived from UC via fixed ratio ──
      psa_formula("c_int_UC_psa",     "gamma", d_cIntUC$mean,    d_cIntUC$sd),
      psa_formula("c_annTx_UC_psa",   "gamma", d_cAnnNM_UC$mean, d_cAnnNM_UC$sd),
      psa_formula("v_c_annTx_pMI",    "gamma", d_cAnnpMI$mean,   d_cAnnpMI$sd),
      psa_formula("v_c_annTx_pSt",    "gamma", d_cAnnpSt$mean,   d_cAnnpSt$sd),
      psa_formula("v_c_index_MI",     "gamma", d_cIdxMI$mean,    d_cIdxMI$sd),
      psa_formula("v_c_index_Stroke", "gamma", d_cIdxSt$mean,    d_cIdxSt$sd),
      psa_formula("v_c_recur_MI",     "gamma", d_cRecMI$mean,    d_cRecMI$sd),
      psa_formula("v_c_recur_Stroke", "gamma", d_cRecSt$mean,    d_cRecSt$sd)
    ))

    # Fixed ratios/differences for correlated IG parameters, computed once
    # from the base-case values — identical pattern to draw_psa_params()
    # (engine_baseR.R lines 49-56).
    ratio_MI_h     <- params$p_MI_IG      / params$p_MI_UC
    ratio_Stroke_h <- params$p_Stroke_IG  / params$p_Stroke_UC
    ratio_cIntIG_h <- params$c_int_IG     / params$c_int_UC
    ratio_cAnnIG_h <- params$c_annTx_NM_IG / params$c_annTx_NM_UC
    diff_uNM_h     <- params$u_NM_IG     - params$u_NM_UC
    diff_upMI_h    <- params$u_pMI_IG    - params$u_pMI_UC
    diff_upSt_h    <- params$u_pSt_IG    - params$u_pSt_UC

    # For PSA, we need parameters that reference the PSA-varied values.
    # Redefine parameters so dispatched values use the *_psa draws.
    par_psa <- define_parameters(
      age       = opts$age_start + model_time - 1,
      p_mort_bg = params$get_mort_bg(age),

      dr_cost = opts$dr_costs,
      dr_qaly = opts$dr_qalys,

      # PSA-varied event probabilities, dispatched — IG derived from the
      # matching UC draw via the fixed ratio (correlation-structure fix,
      # see psa_def above), not independently PSA-varied.
      p_MI_UC_psa     = params$p_MI_UC,
      p_Stroke_UC_psa = params$p_Stroke_UC,

      p_MI     = dispatch_strategy(IG = p_MI_UC_psa * ratio_MI_h,     UC = p_MI_UC_psa),
      p_Stroke = dispatch_strategy(IG = p_Stroke_UC_psa * ratio_Stroke_h, UC = p_Stroke_UC_psa),

      v_CFR_MI      = params$CFR_MI,
      v_CFR_Stroke  = params$CFR_Stroke,
      v_p_rMI       = params$p_rMI,
      v_p_rStroke   = params$p_rStroke,
      v_p_ex_MI     = params$p_ex_MI,
      v_p_ex_Stroke = params$p_ex_Stroke,

      # PSA-varied costs, dispatched — IG derived from the matching UC draw
      # via the fixed ratio, not independently PSA-varied.
      c_int_UC_psa   = params$c_int_UC,
      c_annTx_UC_psa = params$c_annTx_NM_UC,

      c_int = dispatch_strategy(
        IG = ifelse(model_time == 1, c_int_UC_psa * ratio_cIntIG_h, 0),
        UC = ifelse(model_time == 1, c_int_UC_psa, 0)
      ),
      c_annTx = dispatch_strategy(IG = c_annTx_UC_psa * ratio_cAnnIG_h, UC = c_annTx_UC_psa),

      v_c_annTx_pMI    = params$c_annTx_pMI,
      v_c_annTx_pSt    = params$c_annTx_pSt,
      v_c_index_MI     = params$c_index_MI,
      v_c_index_Stroke = params$c_index_Stroke,
      v_c_recur_MI     = params$c_recur_MI,
      v_c_recur_Stroke = params$c_recur_Stroke,

      # PSA-varied utilities, dispatched — IG derived from the matching UC
      # draw via the fixed difference (capped at 1), not independently
      # PSA-varied.
      u_NM_UC_psa  = params$u_NM_UC,
      u_pMI_UC_psa = params$u_pMI_UC,
      u_pSt_UC_psa = params$u_pSt_UC,

      u_NM  = dispatch_strategy(IG = pmin(1, u_NM_UC_psa  + diff_uNM_h),  UC = u_NM_UC_psa),
      u_pMI = dispatch_strategy(IG = pmin(1, u_pMI_UC_psa + diff_upMI_h), UC = u_pMI_UC_psa),
      u_pSt = dispatch_strategy(IG = pmin(1, u_pSt_UC_psa + diff_upSt_h), UC = u_pSt_UC_psa),

      # Disutilities (absolute value for PSA, sign applied in state)
      v_du_MI_abs     = abs(params$du_MI),
      v_du_Stroke_abs = abs(params$du_Stroke),
      v_du_MI         = -v_du_MI_abs,
      v_du_Stroke     = -v_du_Stroke_abs,

      # Derived
      p_enter_pMI = p_MI * (1 - v_CFR_MI),
      p_enter_pSt = p_Stroke * (1 - v_CFR_Stroke),

      p_death_NoMACE = pmin(
        1 - p_enter_pMI - p_enter_pSt,
        p_MI * v_CFR_MI + p_Stroke * v_CFR_Stroke +
          (1 - p_MI - p_Stroke) * p_mort_bg
      ),
      p_death_PostMI = pmin(
        1,
        v_p_rMI * v_CFR_MI + (1 - v_p_rMI) * v_p_ex_MI +
          (1 - v_p_rMI * v_CFR_MI - (1 - v_p_rMI) * v_p_ex_MI) * p_mort_bg
      ),
      p_death_PostSt = pmin(
        1,
        v_p_rStroke * v_CFR_Stroke + (1 - v_p_rStroke) * v_p_ex_Stroke +
          (1 - v_p_rStroke * v_CFR_Stroke - (1 - v_p_rStroke) * v_p_ex_Stroke) * p_mort_bg
      )
    )

    # Re-run model with PSA parameter set
    res_mod_psa <- run_model(
      IG         = strat_IG,
      UC         = strat_UC,
      parameters = par_psa,
      init       = c(opts$n_cohort, 0, 0, 0),
      cycles     = opts$n_cycles,
      method     = hcc_heemod,
      cost       = cost,
      effect     = qaly
    )

    # Run PSA
    res_psa <- run_psa(
      model = res_mod_psa,
      psa   = psa_def,
      N     = n_psa
    )

    # Extract PSA cost/QALY results
    # run_psa returns an object; use summary to get per-iteration results
    # The $psa slot contains a data.frame with columns:
    #   .strategy_names, .n_sim (iteration), cost, qaly, ...
    psa_raw <- res_psa$psa

    psa_out <- data.frame(
      cost_IG = psa_raw$cost[psa_raw$.strategy_names == "IG"],
      cost_UC = psa_raw$cost[psa_raw$.strategy_names == "UC"],
      qaly_IG = psa_raw$qaly[psa_raw$.strategy_names == "IG"],
      qaly_UC = psa_raw$qaly[psa_raw$.strategy_names == "UC"]
    )

    # Extract parameter draws
    # run_psa stores the drawn parameter values in res_psa$psa
    # Each PSA-varied parameter is a column in the psa data.frame
    psa_param_cols <- intersect(
      c("p_MI_IG_psa", "p_MI_UC_psa", "p_Stroke_IG_psa", "p_Stroke_UC_psa",
        "v_CFR_MI", "v_CFR_Stroke", "v_p_rMI", "v_p_rStroke",
        "v_p_ex_MI", "v_p_ex_Stroke",
        "u_NM_IG_psa", "u_NM_UC_psa", "u_pMI_IG_psa", "u_pMI_UC_psa",
        "u_pSt_IG_psa", "u_pSt_UC_psa",
        "v_du_MI_abs", "v_du_Stroke_abs",
        "c_int_IG_psa", "c_int_UC_psa",
        "c_annTx_IG_psa", "c_annTx_UC_psa",
        "v_c_annTx_pMI", "v_c_annTx_pSt",
        "v_c_index_MI", "v_c_index_Stroke",
        "v_c_recur_MI", "v_c_recur_Stroke"),
      names(psa_raw)
    )

    # Build psa_params from draws — take one row per iteration (IG rows)
    psa_ig <- psa_raw[psa_raw$.strategy_names == "IG", ]

    # IG columns: reconstructed from the matching UC draw via the fixed
    # ratio/difference (correlation-structure fix above) rather than read
    # directly from psa_raw, since p_MI_IG_psa etc. are no longer
    # independently PSA-varied columns — this reflects what was actually
    # applied to the IG arm in each iteration, not a constant fallback.
    psa_params_df <- data.frame(
      p_MI_IG     = if ("p_MI_UC_psa"     %in% names(psa_ig)) psa_ig$p_MI_UC_psa * ratio_MI_h     else rep(params$p_MI_IG, n_psa),
      p_MI_UC     = if ("p_MI_UC_psa"     %in% names(psa_ig)) psa_ig$p_MI_UC_psa     else rep(params$p_MI_UC, n_psa),
      p_Stroke_IG = if ("p_Stroke_UC_psa" %in% names(psa_ig)) psa_ig$p_Stroke_UC_psa * ratio_Stroke_h else rep(params$p_Stroke_IG, n_psa),
      p_Stroke_UC = if ("p_Stroke_UC_psa" %in% names(psa_ig)) psa_ig$p_Stroke_UC_psa else rep(params$p_Stroke_UC, n_psa),
      CFR_MI      = if ("v_CFR_MI"        %in% names(psa_ig)) psa_ig$v_CFR_MI        else rep(params$CFR_MI, n_psa),
      CFR_Stroke  = if ("v_CFR_Stroke"    %in% names(psa_ig)) psa_ig$v_CFR_Stroke    else rep(params$CFR_Stroke, n_psa),
      p_rMI       = if ("v_p_rMI"         %in% names(psa_ig)) psa_ig$v_p_rMI         else rep(params$p_rMI, n_psa),
      p_rStroke   = if ("v_p_rStroke"     %in% names(psa_ig)) psa_ig$v_p_rStroke     else rep(params$p_rStroke, n_psa),
      p_ex_MI     = if ("v_p_ex_MI"       %in% names(psa_ig)) psa_ig$v_p_ex_MI       else rep(params$p_ex_MI, n_psa),
      p_ex_Stroke = if ("v_p_ex_Stroke"   %in% names(psa_ig)) psa_ig$v_p_ex_Stroke   else rep(params$p_ex_Stroke, n_psa),
      u_NM_IG     = if ("u_NM_UC_psa"     %in% names(psa_ig)) pmin(1, psa_ig$u_NM_UC_psa + diff_uNM_h)   else rep(params$u_NM_IG, n_psa),
      u_NM_UC     = if ("u_NM_UC_psa"     %in% names(psa_ig)) psa_ig$u_NM_UC_psa     else rep(params$u_NM_UC, n_psa),
      u_pMI_IG    = if ("u_pMI_UC_psa"    %in% names(psa_ig)) pmin(1, psa_ig$u_pMI_UC_psa + diff_upMI_h) else rep(params$u_pMI_IG, n_psa),
      u_pMI_UC    = if ("u_pMI_UC_psa"    %in% names(psa_ig)) psa_ig$u_pMI_UC_psa    else rep(params$u_pMI_UC, n_psa),
      u_pSt_IG    = if ("u_pSt_UC_psa"    %in% names(psa_ig)) pmin(1, psa_ig$u_pSt_UC_psa + diff_upSt_h) else rep(params$u_pSt_IG, n_psa),
      u_pSt_UC    = if ("u_pSt_UC_psa"    %in% names(psa_ig)) psa_ig$u_pSt_UC_psa    else rep(params$u_pSt_UC, n_psa),
      du_MI       = if ("v_du_MI_abs"     %in% names(psa_ig)) -psa_ig$v_du_MI_abs     else rep(params$du_MI, n_psa),
      du_Stroke   = if ("v_du_Stroke_abs" %in% names(psa_ig)) -psa_ig$v_du_Stroke_abs else rep(params$du_Stroke, n_psa),
      c_int_IG      = if ("c_int_UC_psa"    %in% names(psa_ig)) psa_ig$c_int_UC_psa * ratio_cIntIG_h  else rep(params$c_int_IG, n_psa),
      c_int_UC      = if ("c_int_UC_psa"    %in% names(psa_ig)) psa_ig$c_int_UC_psa    else rep(params$c_int_UC, n_psa),
      c_annTx_NM_IG = if ("c_annTx_UC_psa"  %in% names(psa_ig)) psa_ig$c_annTx_UC_psa * ratio_cAnnIG_h else rep(params$c_annTx_NM_IG, n_psa),
      c_annTx_NM_UC = if ("c_annTx_UC_psa"  %in% names(psa_ig)) psa_ig$c_annTx_UC_psa  else rep(params$c_annTx_NM_UC, n_psa),
      c_annTx_pMI   = if ("v_c_annTx_pMI"   %in% names(psa_ig)) psa_ig$v_c_annTx_pMI   else rep(params$c_annTx_pMI, n_psa),
      c_annTx_pSt   = if ("v_c_annTx_pSt"   %in% names(psa_ig)) psa_ig$v_c_annTx_pSt   else rep(params$c_annTx_pSt, n_psa),
      c_index_MI    = if ("v_c_index_MI"     %in% names(psa_ig)) psa_ig$v_c_index_MI     else rep(params$c_index_MI, n_psa),
      c_index_Stroke= if ("v_c_index_Stroke" %in% names(psa_ig)) psa_ig$v_c_index_Stroke else rep(params$c_index_Stroke, n_psa),
      c_recur_MI    = if ("v_c_recur_MI"     %in% names(psa_ig)) psa_ig$v_c_recur_MI     else rep(params$c_recur_MI, n_psa),
      c_recur_Stroke= if ("v_c_recur_Stroke" %in% names(psa_ig)) psa_ig$v_c_recur_Stroke else rep(params$c_recur_Stroke, n_psa)
    )

    res$psa        <- psa_out
    res$psa_params <- psa_params_df
  }

  return(res)
}
