# ==============================================================================
# PROLIFIC CUA — config.R
# ==============================================================================

library(dplyr)
library(readxl)
library(here)

GLOBAL_CONFIG <- list(
  active_engine = "baseR",
  horizon       = "10yr",
  hcc_method    = "life-table",
  n_psa         = 5000,
  psa_seed      = 20260731,
  wtp           = 234859,
  dr_costs      = 0.03,
  dr_qalys      = 0.03,
  age_start     = 40,
  owsa_range    = 0.20
)

load_base_parameters <- function(filepath = here::here("data", "inputs", "Model_input_parameters.xlsx")) {
  if (!file.exists(filepath)) stop(paste("Parameter file not found at:", filepath))
  
  raw <- readxl::read_excel(filepath, col_names = FALSE)
  names(raw)[1:2] <- c("variable", "value")
  
  param_df <- raw %>%
    dplyr::filter(
      !is.na(value),
      !variable %in% c("r_variable_name",
                       "Blue = editable input  |  Column A = exact variable name")
    ) %>%
    dplyr::mutate(value = suppressWarnings(as.numeric(value))) %>%
    dplyr::filter(!is.na(value))
  
  mort_rows  <- param_df %>% dplyr::filter(grepl("^Age_", variable))
  other_rows <- param_df %>% dplyr::filter(!grepl("^Age_", variable))
  
  bp <- setNames(as.list(other_rows$value), other_rows$variable)
  
  # Parse mortality age bands
  mort_table <- mort_rows %>%
    dplyr::mutate(
      age_lo = suppressWarnings(as.integer(gsub("^Age_([0-9]+).*$", "\\1", variable))),
      age_hi = suppressWarnings(dplyr::case_when(
        grepl("^Age_[0-9]+_[0-9]+$", variable) ~
          as.integer(gsub("^Age_[0-9]+_([0-9]+)$", "\\1", variable)),
        grepl("^Age_[0-9]+$", variable) ~
          as.integer(gsub("^Age_([0-9]+)$", "\\1", variable)),
        TRUE ~ NA_integer_
      ))
    ) %>%
    dplyr::filter(!is.na(age_lo), !is.na(age_hi)) %>%
    dplyr::arrange(age_lo)
  bp$get_mort_bg <- function(age) {
    sapply(age, function(a) {
      idx <- which(mort_table$age_lo <= a & mort_table$age_hi >= a)
      if (length(idx) > 0) return(mort_table$value[idx[1]])
      if (a > max(mort_table$age_hi)) return(mort_table$value[nrow(mort_table)])
      return(mort_table$value[1])
    })
  }
  
  # Aliases
  bp$CFR_MI     <- bp$Mortality_MI
  bp$CFR_Stroke <- bp$Mortality_Stroke
  
  bp$p_MI_IG     <- bp$annual_probability_MI_IG
  bp$p_MI_UC     <- bp$annual_probability_MI_UC
  bp$p_Stroke_IG <- bp$annual_probability_Stroke_IG
  bp$p_Stroke_UC <- bp$annual_probability_Stroke_UC
  
  bp$p_rMI     <- bp$annual_probability_recurrent_MI
  bp$p_rStroke <- bp$annual_probability_recurrent_Stroke
  
  bp$p_ex_MI     <- bp$annual_excess_mortality_post_MI
  bp$p_ex_Stroke <- bp$Annual_excess_mortality_post_Stroke
  
  if (is.null(bp$p_ex_MI))     stop("annual_excess_mortality_post_MI not found in Excel")
  if (is.null(bp$p_ex_Stroke)) stop("Annual_excess_mortality_post_Stroke not found in Excel")
  
  bp$c_int_IG      <- bp$Cost_IG
  bp$c_int_UC      <- bp$Cost_UC
  bp$c_annTx_NM_IG <- bp$Cost_annualTx_No_MACE_IG
  bp$c_annTx_NM_UC <- bp$Cost_annualTx_No_MACE_UC
  bp$c_annTx_pMI   <- bp$Cost_annualTx_post_MI
  bp$c_annTx_pSt   <- bp$Cost_annualTx_post_stroke
  bp$c_index_MI    <- bp$Cost_index_MI
  bp$c_index_Stroke <- bp$Cost_index_Stroke
  bp$c_recur_MI    <- bp$Cost_recurrent_MI
  bp$c_recur_Stroke <- bp$Cost_recurrent_Stroke
  
  bp$u_NM_IG  <- bp$Utility_IG
  bp$u_NM_UC  <- bp$Utility_UC
  bp$u_pMI_IG <- bp$Utility_post_MI_IG
  bp$u_pMI_UC <- bp$Utility_post_MI_UC
  bp$u_pSt_IG <- bp$Utility_post_Stroke_IG
  bp$u_pSt_UC <- bp$Utility_post_Stroke_UC
  
  bp$du_MI     <- bp$Disutility_MI
  bp$du_Stroke <- bp$Disutility_Stroke
  
  return(bp)
}

BP <- load_base_parameters()

OPTS <- list(
  n_cycles   = if (GLOBAL_CONFIG$horizon == "lifetime") 120 - GLOBAL_CONFIG$age_start else 10,
  dr_costs   = GLOBAL_CONFIG$dr_costs,
  dr_qalys   = GLOBAL_CONFIG$dr_qalys,
  wtp        = GLOBAL_CONFIG$wtp,
  age_start  = GLOBAL_CONFIG$age_start,
  n_cohort   = 100000,
  hcc_method = GLOBAL_CONFIG$hcc_method,
  n_psa      = GLOBAL_CONFIG$n_psa,
  psa_seed   = GLOBAL_CONFIG$psa_seed
)