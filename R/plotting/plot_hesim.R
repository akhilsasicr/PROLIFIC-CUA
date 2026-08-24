# ============================================================================
# PROLIFIC CUA — R/plotting/plot_hesim.R
# Generate native hesim plots (Markov trace)
# ============================================================================

source("setup_project.R")
source("R/config.R")
library(hesim)
library(data.table)

cat("\n=== [hesim Plotting] Running hesim Base Case ===\n")

strategies_dt <- data.table(strategy_id = 1:2, strategy_name = c("IG","UC"))
patients_dt   <- data.table(patient_id = 1L)
states_dt     <- data.table(state_id = 1:3,
                            state_name = c("NoMACE","PostMI","PostStroke"))
hesim_dat <- hesim_data(strategies = strategies_dt, patients = patients_dt, states = states_dt)

n_cycles <- 80

# Create transition matrix across time
tp_arr <- array(0, dim=c(4, 4, 2 * n_cycles))
id_list <- vector("list", 2 * n_cycles)
idx <- 1

for (s in 1:2) {
  if (s == 1) {
    v_pMI <- BP$p_MI_IG; v_pSt <- BP$p_Stroke_IG
  } else {
    v_pMI <- BP$p_MI_UC; v_pSt <- BP$p_Stroke_UC
  }
  for (t in seq_len(n_cycles)) {
    p_bg <- BP$get_mort_bg(OPTS$age_start + t - 1)
    
    # Constrain transitions
    pe_pMI_i <- v_pMI * (1 - BP$CFR_MI)
    pe_pSt_i <- v_pSt * (1 - BP$CFR_Stroke)
    p_death_NoMACE_i <- pmin(1 - pe_pMI_i - pe_pSt_i, v_pMI*BP$CFR_MI + v_pSt*BP$CFR_Stroke + p_bg)
    
    P <- matrix(0, 4, 4)
    P[1,2] <- pe_pMI_i
    P[1,3] <- pe_pSt_i
    P[1,4] <- p_death_NoMACE_i
    P[1,1] <- max(0, 1-sum(P[1,2:4]))
    
    P[2,4] <- min(1, BP$p_rMI*BP$CFR_MI + BP$p_ex_MI + p_bg)
    P[2,2] <- max(0, 1-P[2,4])
    
    P[3,4] <- min(1, BP$p_rStroke*BP$CFR_Stroke + BP$p_ex_Stroke + p_bg)
    P[3,3] <- max(0, 1-P[3,4])
    
    P[4,4] <- 1
    
    tp_arr[, , idx] <- P
    id_list[[idx]] <- data.table(
      sample=1L, strategy_id=s, patient_id=1L, time_id=t, time_start=t-1, time_stop=t)
    idx <- idx + 1
  }
}

tp_id  <- rbindlist(id_list)
tparams <- tparams_transprobs(tp_arr, tpmatrix_id = tp_id)
transmod <- CohortDtstmTrans$new(params = tparams)

pe_pMI_IG <- BP$p_MI_IG * (1 - BP$CFR_MI)
pe_pSt_IG <- BP$p_Stroke_IG * (1 - BP$CFR_Stroke)
pe_pMI_UC <- BP$p_MI_UC * (1 - BP$CFR_MI)
pe_pSt_UC <- BP$p_Stroke_UC * (1 - BP$CFR_Stroke)

u_tbl <- data.table(
  strategy_id = rep(1:2, each=3), state_id = rep(1:3, 2),
  est = c(
    BP$u_NM_IG - pe_pMI_IG * abs(BP$du_MI) - pe_pSt_IG * abs(BP$du_Stroke),
    BP$u_pMI_IG - BP$p_rMI * (1 - BP$CFR_MI) * abs(BP$du_MI),
    BP$u_pSt_IG - BP$p_rStroke * (1 - BP$CFR_Stroke) * abs(BP$du_Stroke),
    BP$u_NM_UC - pe_pMI_UC * abs(BP$du_MI) - pe_pSt_UC * abs(BP$du_Stroke),
    BP$u_pMI_UC - BP$p_rMI * (1 - BP$CFR_MI) * abs(BP$du_MI),
    BP$u_pSt_UC - BP$p_rStroke * (1 - BP$CFR_Stroke) * abs(BP$du_Stroke)
  ))
utilmod <- create_StateVals(stateval_tbl(u_tbl, dist="fixed"), n = 1, hesim_data=hesim_dat)

c_tbl <- data.table(
  strategy_id = rep(rep(1:2, each = 3), 2),
  state_id    = rep(rep(1:3, 2), 2),
  time_start  = rep(c(0, 1), each = 6),
  time_stop   = rep(c(1, Inf), each = 6),
  est         = c(
    BP$c_annTx_NM_IG + BP$c_int_IG + BP$p_MI_IG*BP$c_index_MI + BP$p_Stroke_IG*BP$c_index_Stroke,
    BP$c_annTx_pMI + BP$p_rMI*BP$c_recur_MI, BP$c_annTx_pSt + BP$p_rStroke*BP$c_recur_Stroke,
    BP$c_annTx_NM_UC + BP$c_int_UC + BP$p_MI_UC*BP$c_index_MI + BP$p_Stroke_UC*BP$c_index_Stroke,
    BP$c_annTx_pMI + BP$p_rMI*BP$c_recur_MI, BP$c_annTx_pSt + BP$p_rStroke*BP$c_recur_Stroke,
    BP$c_annTx_NM_IG + BP$p_MI_IG*BP$c_index_MI + BP$p_Stroke_IG*BP$c_index_Stroke,
    BP$c_annTx_pMI + BP$p_rMI*BP$c_recur_MI, BP$c_annTx_pSt + BP$p_rStroke*BP$c_recur_Stroke,
    BP$c_annTx_NM_UC + BP$p_MI_UC*BP$c_index_MI + BP$p_Stroke_UC*BP$c_index_Stroke,
    BP$c_annTx_pMI + BP$p_rMI*BP$c_recur_MI, BP$c_annTx_pSt + BP$p_rStroke*BP$c_recur_Stroke
  )
)
costmod <- create_StateVals(stateval_tbl(c_tbl, dist="fixed"), n = 1, hesim_data=hesim_dat)

econmod <- CohortDtstm$new(trans_model = transmod,
                           utility_model = utilmod,
                           cost_models = list(tx = costmod))

econmod$sim_stateprobs(n_cycles = n_cycles)
# Apply manual HCC for plotting (hesim autoplot looks at stateprobs_)
stprobs <- econmod$stateprobs_
stprobs_hcc <- stprobs %>%
  arrange(strategy_id, state_id, t) %>%
  group_by(strategy_id, state_id) %>%
  mutate(prob = (prob + lag(prob, default = first(prob))) / 2) %>%
  ungroup()
for (a in names(attributes(stprobs))) {
  if (!a %in% c("names", "row.names", "class")) attr(stprobs_hcc, a) <- attr(stprobs, a)
}
class(stprobs_hcc) <- class(stprobs)
econmod$stateprobs_ <- stprobs_hcc

cat("  Plotting native hesim Markov Trace...\n")
p_trace <- autoplot(econmod$stateprobs_, labels = list(strategy_id = c("1" = "IG", "2" = "UC"))) +
  labs(title = "Native hesim Plot: Markov Trace")
ggsave(here::here("outputs", "figures", "hesim_trace.png"), p_trace, width = 8, height = 5)
cat("  Saved outputs/figures/hesim_trace.png\n")

cat("\n=== hesim Plotting complete ===\n")
