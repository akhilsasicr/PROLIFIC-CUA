# ============================================================================
# PROLIFIC CUA — R/plotting/plot_heemod.R
# Generate native heemod plots (Markov trace and PSA)
# ============================================================================

source("setup_project.R")
source("R/config.R")
library(heemod)

cat("\n=== [heemod Plotting] Running heemod Base Case & PSA ===\n")

# Translate hcc_method to heemod terms
hcc_heemod <- "life-table"

par <- define_parameters(
  age       = OPTS$age_start + model_time - 1,
  p_mort_bg = BP$get_mort_bg(age),
  p_MI = dispatch_strategy(IG = BP$p_MI_IG, UC = BP$p_MI_UC),
  p_Stroke = dispatch_strategy(IG = BP$p_Stroke_IG, UC = BP$p_Stroke_UC),
  v_CFR_MI = BP$CFR_MI, v_CFR_Stroke = BP$CFR_Stroke,
  v_p_rMI = BP$p_rMI, v_p_rStroke = BP$p_rStroke,
  v_p_ex_MI = BP$p_ex_MI, v_p_ex_Stroke = BP$p_ex_Stroke,
  
  c_int = dispatch_strategy(
    IG = ifelse(model_time == 1, BP$c_int_IG, 0),
    UC = ifelse(model_time == 1, BP$c_int_UC, 0)),
  c_annTx = dispatch_strategy(IG = BP$c_annTx_NM_IG, UC = BP$c_annTx_NM_UC),
  
  u_NM  = dispatch_strategy(IG = BP$u_NM_IG, UC = BP$u_NM_UC),
  u_pMI = dispatch_strategy(IG = BP$u_pMI_IG, UC = BP$u_pMI_UC),
  u_pSt = dispatch_strategy(IG = BP$u_pSt_IG, UC = BP$u_pSt_UC),
  
  p_enter_pMI = p_MI * (1 - v_CFR_MI),
  p_enter_pSt = p_Stroke * (1 - v_CFR_Stroke),
  
  p_death_NoMACE = pmin(1 - p_enter_pMI - p_enter_pSt, p_MI*v_CFR_MI + p_Stroke*v_CFR_Stroke + p_mort_bg),
  p_death_PostMI = pmin(1, v_p_rMI*v_CFR_MI + v_p_ex_MI + p_mort_bg),
  p_death_PostSt = pmin(1, v_p_rStroke*v_CFR_Stroke + v_p_ex_Stroke + p_mort_bg)
)

mat <- define_transition(
  state_names = c("NoMACE", "PostMI", "PostStroke", "Dead"),
  C, p_enter_pMI, p_enter_pSt, p_death_NoMACE,
  0, C,           0,           p_death_PostMI,
  0, 0,           C,           p_death_PostSt,
  0, 0,           0,           1
)

state_NoMACE <- define_state(
  cost = c_annTx + c_int + p_MI*BP$c_index_MI + p_Stroke*BP$c_index_Stroke,
  qaly = u_NM - p_enter_pMI*abs(BP$du_MI) - p_enter_pSt*abs(BP$du_Stroke)
)
state_PostMI <- define_state(
  cost = BP$c_annTx_pMI + v_p_rMI*BP$c_recur_MI,
  qaly = u_pMI - v_p_rMI*(1 - v_CFR_MI)*abs(BP$du_MI)
)
state_PostSt <- define_state(
  cost = BP$c_annTx_pSt + v_p_rStroke*BP$c_recur_Stroke,
  qaly = u_pSt - v_p_rStroke*(1 - v_CFR_Stroke)*abs(BP$du_Stroke)
)
state_Dead <- define_state(cost = 0, qaly = 0)

strat_IG <- define_strategy(transition = mat, NoMACE = state_NoMACE, PostMI = state_PostMI, PostStroke = state_PostSt, Dead = state_Dead)
strat_UC <- define_strategy(transition = mat, NoMACE = state_NoMACE, PostMI = state_PostMI, PostStroke = state_PostSt, Dead = state_Dead)

res_mod <- run_model(
  IG = strat_IG, UC = strat_UC,
  parameters = par,
  init       = c(OPTS$n_cohort, 0, 0, 0),
  cycles     = 80,
  method     = hcc_heemod,
  cost       = cost,
  effect     = qaly
)

cat("  Plotting native heemod Markov Trace...\n")
p_trace <- plot(res_mod) + 
  labs(title = "Native heemod Plot: Markov Trace")
ggsave(here::here("outputs", "figures", "heemod_trace.png"), p_trace, width = 8, height = 5)
cat("  Saved outputs/figures/heemod_trace.png\n")

# Native PSA
cat("\n=== Running heemod Native PSA ===\n")
psa_dist <- define_psa(
  p_MI_IG ~ normal(mean = BP$p_MI_IG, sd = BP$p_MI_IG*0.1),
  c_int_IG ~ normal(mean = BP$c_int_IG, sd = BP$c_int_IG*0.1)
)

res_psa <- run_psa(res_mod, psa = psa_dist, N = 100)

cat("  Plotting native heemod CE Plane...\n")
p_ce <- plot(res_psa, type = "ce") + labs(title = "Native heemod Plot: CE Plane")
ggsave(here::here("outputs", "figures", "heemod_ceplane.png"), p_ce, width = 8, height = 5)

cat("  Plotting native heemod CEAC...\n")
p_ceac <- plot(res_psa, type = "ac") + labs(title = "Native heemod Plot: CEAC")
ggsave(here::here("outputs", "figures", "heemod_ceac.png"), p_ceac, width = 8, height = 5)
cat("  Saved outputs/figures/heemod_ceplane.png and heemod_ceac.png\n")
cat("\n=== heemod Plotting complete ===\n")
