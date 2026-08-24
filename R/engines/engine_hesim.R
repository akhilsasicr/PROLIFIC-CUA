# ==============================================================================
# PROLIFIC CUA — engine_hesim.R
# ==============================================================================
# Real hesim-based Markov engine for the PROLIFIC CUA model.
# Uses hesim::CohortDtstm with tparams_transprobs() and stateval_tbl().
# Manual life-table half-cycle correction applied to state probabilities.
# ==============================================================================

library(hesim)
library(data.table)

# ── Internal helper: build a single hesim model and extract results ──────────
.build_and_run_hesim <- function(p, opts, hcc_method) {

  n_cycles <- opts$n_cycles

  # ── 1. hesim_data structure ────────────────────────────────────────────────
  strategies_dt <- data.table(strategy_id = 1:2,
                              strategy_name = c("IG", "UC"))
  patients_dt   <- data.table(patient_id = 1L)
  states_dt     <- data.table(state_id = 1:3,
                              state_name = c("NoMACE", "PostMI", "PostStroke"))
  hesim_dat <- hesim_data(strategies = strategies_dt,
                          patients   = patients_dt,
                          states     = states_dt)

  # ── 2. Build time-varying transition probability arrays ────────────────────
  #    4 states: NoMACE(1), PostMI(2), PostStroke(3), Dead(4)
  #    Dimensions: [4, 4, n_strategies * n_cycles]
  n_tp   <- 2L * n_cycles
  tp_arr <- array(0, dim = c(4L, 4L, n_tp))
  id_list <- vector("list", n_tp)
  idx <- 1L

  for (s in 1:2) {
    if (s == 1L) {
      v_pMI <- p$p_MI_IG;  v_pSt <- p$p_Stroke_IG
    } else {
      v_pMI <- p$p_MI_UC;  v_pSt <- p$p_Stroke_UC
    }

    for (t in seq_len(n_cycles)) {
      p_bg <- p$get_mort_bg(opts$age_start + t - 1)

      # --- NoMACE row ---
      pe_pMI <- v_pMI * (1 - p$CFR_MI)           # survive MI → PostMI
      pe_pSt <- v_pSt * (1 - p$CFR_Stroke)       # survive Stroke → PostStroke
      p_death_NM <- pmin(1 - pe_pMI - pe_pSt,
                         v_pMI * p$CFR_MI + v_pSt * p$CFR_Stroke + p_bg)

      P <- matrix(0, 4, 4)
      P[1, 2] <- pe_pMI
      P[1, 3] <- pe_pSt
      P[1, 4] <- p_death_NM
      P[1, 1] <- max(0, 1 - sum(P[1, 2:4]))

      # --- PostMI row ---
      P[2, 4] <- min(1, p$p_rMI * p$CFR_MI + p$p_ex_MI + p_bg)
      P[2, 2] <- max(0, 1 - P[2, 4])

      # --- PostStroke row ---
      P[3, 4] <- min(1, p$p_rStroke * p$CFR_Stroke + p$p_ex_Stroke + p_bg)
      P[3, 3] <- max(0, 1 - P[3, 4])

      # --- Dead row (absorbing) ---
      P[4, 4] <- 1

      tp_arr[, , idx] <- P
      id_list[[idx]]  <- data.table(
        sample      = 1L,
        strategy_id = as.integer(s),
        patient_id  = 1L,
        time_id     = as.integer(t),
        time_start  = t - 1L,
        time_stop   = as.integer(t)
      )
      idx <- idx + 1L
    }
  }

  tp_id   <- rbindlist(id_list)
  tparams <- tparams_transprobs(tp_arr, tpmatrix_id = tp_id)
  transmod <- CohortDtstmTrans$new(params = tparams)

  # ── 3. Utility state-value table ───────────────────────────────────────────
  #    Disutilities for index/recurrent events are baked into NoMACE utility
  #    (approximation matching the plotting code). Uses survivor probability
  #    (total × (1-CFR)) — corrected 2026-07-31, matches engine_baseR.R / Excel.
  u_tbl <- data.table(
    strategy_id = rep(1:2, each = 3),
    state_id    = rep(1:3, 2),
    est = c(
      # IG utilities
      p$u_NM_IG - p$p_MI_IG * (1 - p$CFR_MI) * abs(p$du_MI) - p$p_Stroke_IG * (1 - p$CFR_Stroke) * abs(p$du_Stroke),
      p$u_pMI_IG - p$p_rMI * (1 - p$CFR_MI) * abs(p$du_MI),
      p$u_pSt_IG - p$p_rStroke * (1 - p$CFR_Stroke) * abs(p$du_Stroke),
      # UC utilities
      p$u_NM_UC - p$p_MI_UC * (1 - p$CFR_MI) * abs(p$du_MI) - p$p_Stroke_UC * (1 - p$CFR_Stroke) * abs(p$du_Stroke),
      p$u_pMI_UC - p$p_rMI * (1 - p$CFR_MI) * abs(p$du_MI),
      p$u_pSt_UC - p$p_rStroke * (1 - p$CFR_Stroke) * abs(p$du_Stroke)
    )
  )
  utilmod <- create_StateVals(stateval_tbl(u_tbl, dist = "fixed"),
                              n = 1, hesim_data = hesim_dat)

  # ── 4. Cost state-value table ──────────────────────────────────────────────
  #    Two time intervals: [0,1) includes intervention cost; [1,Inf) does not.
  c_tbl <- data.table(
    strategy_id = rep(rep(1:2, each = 3), 2),
    state_id    = rep(rep(1:3, 2), 2),
    time_start  = rep(c(0, 1), each = 6),
    time_stop   = rep(c(1, Inf), each = 6),
    est = c(
      # --- time [0, 1): year 1 WITH intervention cost ---
      # IG
      p$c_annTx_NM_IG + p$c_int_IG +
        p$p_MI_IG * p$c_index_MI + p$p_Stroke_IG * p$c_index_Stroke,
      p$c_annTx_pMI + p$p_rMI * p$c_recur_MI,
      p$c_annTx_pSt + p$p_rStroke * p$c_recur_Stroke,
      # UC
      p$c_annTx_NM_UC + p$c_int_UC +
        p$p_MI_UC * p$c_index_MI + p$p_Stroke_UC * p$c_index_Stroke,
      p$c_annTx_pMI + p$p_rMI * p$c_recur_MI,
      p$c_annTx_pSt + p$p_rStroke * p$c_recur_Stroke,

      # --- time [1, Inf): year 2+ WITHOUT intervention cost ---
      # IG
      p$c_annTx_NM_IG +
        p$p_MI_IG * p$c_index_MI + p$p_Stroke_IG * p$c_index_Stroke,
      p$c_annTx_pMI + p$p_rMI * p$c_recur_MI,
      p$c_annTx_pSt + p$p_rStroke * p$c_recur_Stroke,
      # UC
      p$c_annTx_NM_UC +
        p$p_MI_UC * p$c_index_MI + p$p_Stroke_UC * p$c_index_Stroke,
      p$c_annTx_pMI + p$p_rMI * p$c_recur_MI,
      p$c_annTx_pSt + p$p_rStroke * p$c_recur_Stroke
    )
  )
  costmod <- create_StateVals(stateval_tbl(c_tbl, dist = "fixed"),
                              n = 1, hesim_data = hesim_dat)

  # ── 5. Assemble economic model ────────────────────────────────────────────
  econmod <- CohortDtstm$new(
    trans_model  = transmod,
    utility_model = utilmod,
    cost_models  = list(tx = costmod)
  )

  # ── 6. Simulate state probabilities ───────────────────────────────────────
  econmod$sim_stateprobs(n_cycles = n_cycles)

  # ── 7. Apply manual half-cycle correction (life-table method) ─────────────
  if (hcc_method == "life-table") {
    stprobs <- copy(econmod$stateprobs_)
    setorderv(stprobs, c("strategy_id", "state_id", "t"))
    stprobs[, prob := (prob + shift(prob, n = 1L, type = "lag",
                                    fill = first(prob))) / 2,
            by = .(strategy_id, state_id)]
    # Preserve class and attributes so hesim recognises it
    for (a in names(attributes(econmod$stateprobs_))) {
      if (!a %in% c("names", "row.names", "class", ".internal.selfref"))
        attr(stprobs, a) <- attr(econmod$stateprobs_, a)
    }
    class(stprobs) <- class(econmod$stateprobs_)
    econmod$stateprobs_ <- stprobs
  }

  # ── 8. Simulate QALYs and costs (uses HCC-adjusted stateprobs_) ──────────
  #    integrate_method = "riemann_right" is required here: the manual
  #    life-table correction in step 7 already collapses each row t into
  #    the trapezoidal average of raw cycle (t-1) and t (i.e. row t IS the
  #    fully-averaged representative value for cycle t). hesim's default
  #    integrate_method ("trapz") would then average row t with row (t+1)
  #    AGAIN when integrating over [t, t+1), double-smoothing the trace and
  #    materially distorting costs/QALYs (verified: default trapz on top of
  #    the pre-averaged trace inflated the 10-year ICER by >3x). "riemann_right"
  #    attributes the whole interval (t-1, t] to the single, already-correct
  #    value at t, with no further blending, matching the life-table HCC
  #    convention and Base R's cycle-by-cycle costing exactly.
  econmod$sim_qalys(dr = opts$dr_qalys, integrate_method = "riemann_right")
  econmod$sim_costs(dr = opts$dr_costs, integrate_method = "riemann_right")

  # ── 9. Extract totals ────────────────────────────────────────────────────
  qaly_dt <- econmod$qalys_
  cost_dt <- econmod$costs_

  # Total discounted QALYs per strategy (hesim works per-patient proportion)
  total_q <- qaly_dt[, .(qaly = sum(qalys)), by = strategy_id]
  total_c <- cost_dt[, .(cost = sum(costs)), by = strategy_id]

  total_q_IG <- total_q[strategy_id == 1, qaly] * opts$n_cohort
  total_q_UC <- total_q[strategy_id == 2, qaly] * opts$n_cohort
  total_c_IG <- total_c[strategy_id == 1, cost] * opts$n_cohort
  total_c_UC <- total_c[strategy_id == 2, cost] * opts$n_cohort

  # ── 10. Build trace data.frame ────────────────────────────────────────────
  #     hesim stateprobs_ has columns: sample, strategy_id, state_id, t, prob
  #     Dead = 1 - sum(prob across living states)
  sp <- econmod$stateprobs_

  # Pivot wider: one row per (strategy_id, t)
  trace_wide <- dcast(sp, strategy_id + t ~ state_id,
                       value.var = "prob", fun.aggregate = sum)
  if ("4" %in% colnames(trace_wide)) {
    setnames(trace_wide, c("1", "2", "3", "4"),
             c("NoMACE", "PostMI", "PostStroke", "Dead"))
  } else {
    setnames(trace_wide, c("1", "2", "3"),
             c("NoMACE", "PostMI", "PostStroke"))
    trace_wide[, Dead := 1 - (NoMACE + PostMI + PostStroke)]
  }

  # NOTE: no manual "cycle 0" row is added here. hesim's sim_stateprobs()
  # already evaluates state probabilities at times = seq(0, n_cycles, ...),
  # i.e. it ALREADY emits a t = 0 row (100% NoMACE) as the first row per
  # strategy/state. Previously this code unconditionally prepended an
  # extra synthetic t = 0 row on top of that real one, producing a
  # duplicate-t=0 / (n_cycles + 2)-row trace instead of the correct
  # (n_cycles + 1) rows. Any positional comparison against Base R's trace
  # (which has exactly n_cycles + 1 rows) then looked like every hesim
  # cycle N showed what should have been cycle N-1's values -- a full
  # 1-cycle lag caused purely by the duplicated row, not by the transition
  # matrices or sim_stateprobs() itself (both were verified correct).
  setorderv(trace_wide, c("strategy_id", "t"))

  ig_tr <- trace_wide[strategy_id == 1]
  uc_tr <- trace_wide[strategy_id == 2]

  traces_df <- data.frame(
    cycle         = ig_tr$t,
    IG_NoMACE     = ig_tr$NoMACE   * opts$n_cohort,
    IG_PostMI     = ig_tr$PostMI   * opts$n_cohort,
    IG_PostStroke = ig_tr$PostStroke * opts$n_cohort,
    IG_Dead       = ig_tr$Dead      * opts$n_cohort,
    UC_NoMACE     = uc_tr$NoMACE   * opts$n_cohort,
    UC_PostMI     = uc_tr$PostMI   * opts$n_cohort,
    UC_PostStroke = uc_tr$PostStroke * opts$n_cohort,
    UC_Dead       = uc_tr$Dead      * opts$n_cohort
  )

  list(
    cost   = c(IG = total_c_IG, UC = total_c_UC),
    qaly   = c(IG = total_q_IG, UC = total_q_UC),
    traces = traces_df
  )
}


# ── Public entry point ───────────────────────────────────────────────────────
run_model_hesim <- function(params, opts, hcc_method, psa = FALSE) {

  # ── Deterministic base case ────────────────────────────────────────────────
  det <- .build_and_run_hesim(params, opts, hcc_method)

  ic <- unname(det$cost["IG"] - det$cost["UC"])
  ie <- unname(det$qaly["IG"] - det$qaly["UC"])

  res <- list(
    model_name   = "PROLIFIC_hesim",
    package_used = "hesim",
    hcc_method   = hcc_method,
    opts         = opts,
    base = list(
      cost = det$cost,
      qaly = det$qaly,
      incr = list(
        IG_vs_UC = list(
          inc_cost  = ic,
          inc_qaly  = ie,
          icer      = ic / ie,
          nmb       = ie * opts$wtp - ic,
          dominated = (ic > 0 && ie < 0)
        )
      ),
      traces = det$traces
    ),
    psa        = NULL,
    psa_params = NULL
  )

  # ── PSA ────────────────────────────────────────────────────────────────────
  if (psa) {
    n <- opts$n_psa
    if (!is.null(opts$psa_seed)) set.seed(opts$psa_seed)
    psa_draws <- draw_psa_params(params, n)

    psa_res <- data.frame(
      cost_IG = numeric(n), cost_UC = numeric(n),
      qaly_IG = numeric(n), qaly_UC = numeric(n)
    )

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
      run_i  <- .build_and_run_hesim(p_draw, opts, hcc_method)

      psa_res$cost_IG[i] <- run_i$cost["IG"]
      psa_res$cost_UC[i] <- run_i$cost["UC"]
      psa_res$qaly_IG[i] <- run_i$qaly["IG"]
      psa_res$qaly_UC[i] <- run_i$qaly["UC"]

      # Store parameter draws
      psa_param_matrix$p_MI_IG[i]       <- p_draw$p_MI_IG
      psa_param_matrix$p_MI_UC[i]       <- p_draw$p_MI_UC
      psa_param_matrix$p_Stroke_IG[i]   <- p_draw$p_Stroke_IG
      psa_param_matrix$p_Stroke_UC[i]   <- p_draw$p_Stroke_UC
      psa_param_matrix$CFR_MI[i]        <- p_draw$CFR_MI
      psa_param_matrix$CFR_Stroke[i]    <- p_draw$CFR_Stroke
      psa_param_matrix$p_rMI[i]         <- p_draw$p_rMI
      psa_param_matrix$p_rStroke[i]     <- p_draw$p_rStroke
      psa_param_matrix$p_ex_MI[i]       <- p_draw$p_ex_MI
      psa_param_matrix$p_ex_Stroke[i]   <- p_draw$p_ex_Stroke
      psa_param_matrix$u_NM_IG[i]       <- p_draw$u_NM_IG
      psa_param_matrix$u_NM_UC[i]       <- p_draw$u_NM_UC
      psa_param_matrix$u_pMI_IG[i]      <- p_draw$u_pMI_IG
      psa_param_matrix$u_pMI_UC[i]      <- p_draw$u_pMI_UC
      psa_param_matrix$u_pSt_IG[i]      <- p_draw$u_pSt_IG
      psa_param_matrix$u_pSt_UC[i]      <- p_draw$u_pSt_UC
      psa_param_matrix$du_MI[i]         <- p_draw$du_MI
      psa_param_matrix$du_Stroke[i]     <- p_draw$du_Stroke
      psa_param_matrix$c_int_IG[i]      <- p_draw$c_int_IG
      psa_param_matrix$c_int_UC[i]      <- p_draw$c_int_UC
      psa_param_matrix$c_annTx_NM_IG[i] <- p_draw$c_annTx_NM_IG
      psa_param_matrix$c_annTx_NM_UC[i] <- p_draw$c_annTx_NM_UC
      psa_param_matrix$c_annTx_pMI[i]   <- p_draw$c_annTx_pMI
      psa_param_matrix$c_annTx_pSt[i]   <- p_draw$c_annTx_pSt
      psa_param_matrix$c_index_MI[i]    <- p_draw$c_index_MI
      psa_param_matrix$c_index_Stroke[i] <- p_draw$c_index_Stroke
      psa_param_matrix$c_recur_MI[i]    <- p_draw$c_recur_MI
      psa_param_matrix$c_recur_Stroke[i] <- p_draw$c_recur_Stroke
    }

    res$psa        <- psa_res
    res$psa_params <- psa_param_matrix
  }

  return(res)
}
