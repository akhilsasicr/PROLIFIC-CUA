# PROLIFIC Trial — Cost-Effectiveness Analysis

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.22076709.svg)](https://doi.org/10.5281/zenodo.22076709)

**Model:** Cohort Markov  
**Intervention:** Framingham risk-score-guided CVD prevention (IG) vs Usual Care (UC)  
**Perspective:** Healthcare system (HTAIn reference case)  
**Currency:** Indian Rupees (INR)  
**Discount rate:** 3% costs and effects (HTAIn standard)  
**Base case horizon:** 10-year  
**Scenario horizon:** Lifetime (age 40 → 120) 
**Cycle length:** 1 year  
**Half-cycle correction:** Yes, life-table method (HTAIn standard); toggleable for sensitivity  
**Engines:** Excel (primary), base R matrix (cross-validation), heemod (cross-validation), hesim (cross-validation)
---

## Model structure

### Health states

| State | Type | Description |
|---|---|---|
| No MACE | Event-free | Cohort starts here; annual risk of first MI or stroke |
| Post-MI | Chronic | After surviving a first or recurrent MI |
| Post-stroke | Chronic | After surviving a first or recurrent stroke |
| Dead | Absorbing | All-cause death; no exit |

### Transitions

**From No MACE (each cycle):**
- → Post-MI: `p_MI_arm × (1 − CFR_MI)`
- → Post-stroke: `p_Stroke_arm × (1 − CFR_Stroke)`
- → Dead: `p_MI_arm × CFR_MI + p_Stroke_arm × CFR_Stroke + p_mort_bg`
- → stay: remainder (clamped ≥ 0)

**From Post-MI (each cycle):**
- → stay Post-MI: complement (C) = `1 − P(death)`, where P(death) = `p_rMI × CFR_MI + p_excess_mort_MI + p_mort_bg`
- → Dead: `min(1, p_rMI × CFR_MI + p_excess_mort_MI + p_mort_bg)` (clamped, see below)
- *Note:* Within stay, `p_rMI × (1 − CFR_MI)` represents recurrent MI survivors; the remainder stay event-free. Both remain in Post-MI.

**From Post-stroke (each cycle):**
- same structure as Post-MI using stroke parameters

**Dead:** absorbing (probability = 1)

### IG vs UC arm differences

The two arms differ **only** in first-event probabilities (`p_MI` and `p_Stroke`), derived from Framingham 10-year risk × MACE component proportions.
Post-event transition parameters (CFR, recurrent event rates, excess mortality) and costs are shared across arms. Post-event utilities differ by arm (Utility_post_MI_IG/UC, Utility_post_Stroke_IG/UC), reflecting arm-specific baseline utility differences carried forward.

### Index event costs

Because `state_time` is not used (see technical notes), index event costs (`Cost_index_MI`, `Cost_index_Stroke`) are applied as **probability-weighted expected costs** inside the No MACE state each cycle:

```
cost_NoMACE += p_MI × Cost_index_MI
             + p_Stroke × Cost_index_Stroke
```

Costs use the **total event probability** `p_MI` (not the survivor probability `p_MI × (1 − CFR_MI)`) because hospital costs are incurred regardless of whether the patient survives the index event. Disutilities use the **survivor probability** because patients dying from the event contribute zero QALYs in subsequent cycles.

> **Technical Note: `hesim` Validation Engine**
> The `hesim` engine is used exclusively to mechanically validate the mathematical continuity of the primary Base R and `heemod` engines. Because `hesim` inherently operates on state-based rewards (`StateVals`) rather than dynamically evaluated state transitions, we mathematically map the expected index event costs (`p_MI * c_index`) and expected disutilities directly into the base maintenance utility/cost of the `NoMACE` state. One-time upfront intervention costs (`c_int`) are applied exclusively to cycle 1 by explicitly splitting the `hesim` state table using time intervals (`time_start=0` and `time_stop=1`).

---

## Input parameters

All parameters loaded from `data/inputs/Model_input_parameters.xlsx` — nothing hardcoded in the script.

| Parameter group | Source |
|---|---|
| First-event probabilities | Framingham 10-yr risk × MI/stroke proportion in MACE |
| Recurrent event probabilities | Targeted literature search |
| Case fatality rates | Kerala ACS Registry (MI); literature (stroke) |
| Excess post-event mortality | Literature |
| Background mortality (ages 40–84) | SRS Abridged Life Tables 2020–24 (India, overall population) |
| Background mortality (ages 85+) | Gompertz extrapolation fitted to SRS 60+ age bands |
| Event costs | HBP 2022 package rates; procedure mix from literature |
| Annual treatment costs | PROLIFIC trial |
| Utilities | PROLIFIC trial EQ-5D (2-yr follow-up) |
| Disutilities | Literature |

---

## Uncertainty analysis

| Analysis | Method | Range / iterations |
|---|---|---|
| OWSA (tornado) | One-way, ±20% base case | 29 parameters |
| PSA | Beta (probabilities/utilities), Gamma (costs) | 5,000 iterations |
| EVPI / EVPPI | dampack::calc_evpi() and dampack::calc_evppi() on PSA output | 10-year horizon (base case)

EVPPI computed using the GAM metamodel method (evppi via dampack). Parameter groups: (1) first-event probabilities, (2) post-event costs, (3) utilities.

PSA distribution parameters derived from ±20% of base case values using method of 
moments (Beta for probabilities/utilities, Gamma for costs). IG event probabilities 
(MI and stroke), intervention costs, and utilities are modelled as correlated with 
their UC counterparts — IG values are computed each iteration as UC_sampled × fixed 
ratio (probabilities, costs) or UC_sampled + fixed increment (utilities), reflecting 
the observed 20% Framingham risk reduction in the PROLIFIC trial. The treatment effect 
is treated as a fixed parameter. Uncertainty is propagated through baseline event 
probabilities, costs, and utilities only. Correlation is implemented via a dedicated 
frozen sampling column (col Q) in the Inputs sheet, written by the PSA macro each 
iteration to eliminate RAND() volatility issues.

WTP thresholds reported: INR 2,34,859 (1× GDP per capita, MoSPI FY2024-25).
---

## Outputs

Produced by `source("run_precompute.R")`. Figures land in `outputs/figures/`; the full
raw result set (deterministic + PSA + DSA + EVPI/EVPPI, both horizons) is saved to
`outputs/res_prolific.rds`. `outputs/` is not tracked in this repo (regenerate locally).

| File | Content |
|---|---|
| `fig2a_tornado_10yr.png` / `fig2c_tornado_10yr.png` | Tornado diagram, ICER / NMB — 10-year DSA |
| `fig2b_tornado_lifetime.png` / `fig2d_tornado_lifetime.png` | Tornado diagram, ICER / NMB — lifetime DSA |
| `fig3a_ceplane_10yr.png` / `fig3b_ceplane_lifetime.png` | CE-plane (absolute, per-strategy cost/effectiveness cloud) — 10-year / lifetime PSA |
| `fig3c_ceplane_incremental_10yr.png` / `fig3d_ceplane_incremental_lifetime.png` | Incremental CE-plane (Δcost vs ΔQALY, IG vs UC) — 10-year / lifetime PSA |
| `fig4a_ceac_10yr.png` / `fig4b_ceac_lifetime.png` | CEAC — 10-year / lifetime PSA |
| `fig5_EVPI_lifetime.png` | EVPI — lifetime PSA |
| `fig6_EVPPI_lifetime.png` | EVPPI — lifetime PSA |
| `outputs/psa_convergence/psa_convergence_{10yr,lifetime}.png` | PSA convergence diagnostic (running-mean stability, see `R/validation/psa_convergence_check.R`) |

---

## How to run

1. Open `cua_prolific.Rproj` in RStudio (this sets the working directory correctly for the `here` package).
2. Confirm `data/inputs/Model_input_parameters.xlsx` is present — this is the file `R/config.R` actually loads, kept in sync with the master Excel workbook (`CEA_FBLI_2026_Aug_24_v6.xlsm`).
3. Run the single master script:

   ```r
   source("run_precompute.R")
   ```

   This one command bootstraps the whole pipeline — it sources `setup_project.R` (creates required output directories, loads shared packages), `R/config.R` (loads parameters and global settings), `R/output_contract.R`, all engine files (`R/engines/engine_baseR.R`, `engine_heemod.R`, `engine_hesim.R`, `dsa_baseR.R`, `voi.R`), and `R/plotting/plot_baseR.R` — then runs, in order: the lifetime scenario (base case + PSA), the 10-year base case (+ PSA), DSA (tornado) for both horizons, and EVPI/EVPPI (lifetime only). It prints an ICER summary table for both horizons to the console, saves tornado/CE-plane/CEAC/EVPI/EVPPI figures to `outputs/figures/`, and saves all raw results to `outputs/res_prolific.rds`.

4. **Validation scripts** (run separately, after `run_precompute.R`):
   - `R/validation/validate_engines.R` — cross-engine comparison (Excel vs. Base R vs. heemod vs. hesim) and the cohort-conservation internal-consistency check.
   - `R/validation/crossover_scenario_analysis.R` — scenario analysis testing the effect of permitting cross-over between MI and stroke states (cited in the manuscript's Limitations and Supplementary Appendix S1).
   - `R/validation/disutility_convention_sensitivity.R` — quantifies the impact of the survivor-probability vs total-probability disutility weighting convention (see Technical notes below).
   - `R/validation/psa_convergence_check.R` — checks whether `n_psa` iterations is enough for PSA-mean numerical stability (running-mean tail-stability + Monte Carlo SE checks), independent of both engines above.

**Configurable settings**, in `R/config.R` (`GLOBAL_CONFIG` list):
- `active_engine` — which engine to run: `"baseR"`, `"heemod"`, or `"hesim"` (all three should produce equivalent results within the documented tolerance — see Supplementary Appendix S1.7–S1.8)
- `horizon` — `"10yr"` or `"lifetime"`
- `hcc_method` — half-cycle correction method (`"life-table"` is the standard/default; see `README.md` Technical notes and Supplementary Appendix S1.3 for the selective-HCC convention used)
- `n_psa` — number of PSA iterations (default 5,000; matches the manuscript and `CEAC` sheet)
- `psa_seed` — random seed for reproducible PSA/CEAC/CE-plane/EVPI/EVPPI output (default `20260731`)
- `wtp`, `dr_costs`, `dr_qalys`, `age_start`, `owsa_range` — willingness-to-pay threshold, discount rates, cohort starting age, and OWSA sensitivity range

Install required packages (run once):

```r
install.packages(c("heemod", "hesim", "readxl", "dplyr", "tidyr",
                   "ggplot2", "here", "dampack"))
```

**Note:** an earlier version of this project included an interactive Shiny dashboard (`app.R`/`run_app.R`). This has been removed — it duplicated the precomputed-results pipeline above for interactive exploration only and is not part of the reproducible analysis or the citable code archive.

---

## Technical notes

**No `state_time` used:** heemod 1.x expands any state referencing `state_time` into tunnel states. Tunnel rows have no defined outgoing transitions → row-sum error. Index costs and acute disutilities are handled as probability-weighted expectations in the No MACE state instead.

**`pmax(0,...)` clamping:** At ages >85, background mortality (`p_mort_bg`) can cause the computed stay probability in Post-MI and Post-stroke to go negative. Stay probability is clamped at zero; the adjusted death probability absorbs the arithmetic overshoot.

**`model_time == 1` in No MACE:** Used for the one-time intervention cost in year 1. This is a global cycle counter and does NOT trigger tunnel expansion (unlike `state_time`).

**Recurrent events do not create a new health state.** Recurrent MI and recurrent stroke apply event costs and CFR within the existing Post-MI and Post-stroke states respectively. Survivors remain in the same post-event state. This reflects the available parameter set, which provides one utility and one annual cost per post-event state independent of event history.

**Disutility handling:** Acute event disutilities use the **survivor probability** `p_MI × (1 − CFR_MI)` (corrected 2026-07-31; previously used total probability `p_MI`, matching an earlier Excel convention). Disutilities are applied as probability-weighted expected QALY decrements within the No MACE state each cycle — `utility_NoMACE -= p_MI×(1−CFR_MI) × |Disutility_MI| + p_Stroke×(1−CFR_Stroke) × |Disutility_Stroke|` — with the same survivor-probability convention used for recurrent-event disutilities in the Post-MI/Post-stroke states. Rationale: disutility magnitudes are typically elicited (TTO/EQ-5D) in survivor populations, so applying them to non-survivors risks double-counting the mortality QALY loss already captured by the transition to the Dead state. Quantified impact of the change is reproduced in `R/validation/disutility_convention_sensitivity.R`.
  Excel implementation: `M Trace IG`/`M Trace UC` sheets, columns BH–BK, updated to reference the "Index MI survivors" / "Index Stroke survivors" columns (and equivalent inline survivor calculations for recurrent events) instead of the raw total-event count columns. `engine_baseR.R` matches this convention.
  **Cost probability convention is unaffected** — index/recurrent event costs still correctly use total event probability (see below), since that convention has a different and unimpeachable justification (resource consumption regardless of survival outcome).

**Cost probability convention:** Index event costs and recurrent event costs use the **total event probability** (`p_MI`, `p_rMI`) rather than the survivor probability (`p_MI × (1 − CFR_MI)`). Rationale: hospital costs are incurred regardless of whether the patient survives the acute event. This is consistent with the healthcare system perspective — treatment resources are consumed regardless of outcome.

**Background mortality extrapolation:** SRS Abridged Life Tables provide qx up to the 80–84 age band. For ages 85+, a Gompertz hazard function was fitted to the 60+ SRS age bands and used to extrapolate qx values. The extrapolated values are provided directly in the input parameter Excel file.

**Multi-engine cross-validation:** The model is implemented in three independent engines — heemod (high-level DSL), base R (explicit matrix algebra), and hesim (R6-based cohort DT-STM). All three engines should produce identical base case traces and ICERs. Discrepancies indicate a coding error. This supports replicability, transparency, and scientific correctness.

**Half-cycle correction toggle:** The base case uses life-table (half-cycle) correction per HTAIn standards. A toggle (`USE_HCC`) allows running without HCC for comparison and to support reviewers who wish to verify the correction's impact.

**Correlated PSA sampling:** IG parameters that are direct functions of UC parameters (MI probability, stroke probability, intervention cost, annual treatment cost, utilities) are sampled using a correlated approach. 
UC parameters are sampled independently from their fitted distributions (Beta/Gamma). 
IG values are then derived as UC_sampled × fixed ratio (probabilities, costs) or UC_sampled + fixed increment (utilities), where the ratio/increment reflects the observed treatment effect from the PROLIFIC trial. 
This preserves the treatment effect in every PSA iteration and prevents random crossover between arms.

---

## Limitations

1. **`state_time` not used — index cost approximation.** Index event costs are applied as probability-weighted expected costs within the No MACE state each cycle rather than as a one-time cost at first entry into Post-MI or Post-stroke. This is a cohort-level approximation; the total expected cost is preserved but the timing within cycles is not modelled exactly.

2. **Cross-event transitions not captured.** A patient surviving a MI can subsequently develop a stroke, and vice versa. The current model does not allow transitions from Post-MI to Post-stroke or from Post-stroke to Post-MI. This underestimates cumulative MACE burden and associated costs in long-surviving post-event patients, particularly over the lifetime horizon.

3. **PSA distributions assumed.** Standard errors derived from ±20% of base case values using method of moments. Empirical 95% CIs were not available for most parameters. 
    The relative risk reduction (20%) is treated as a fixed parameter — uncertainty around the treatment effect itself is not propagated through the PSA.

4. **OWSA range assumed.** For OWSA, all parameters including correlated IG parameters are varied independently ±20% of base case, consistent with standard deterministic sensitivity analysis convention. The treatment effect correlation structure is preserved only in the PSA.

5. **Societal perspective not modelled.** The base case adopts the healthcare system perspective (HTAIn reference case). Societal costs — including out-of-pocket expenditure, productivity loss, and informal caregiver costs — are not captured. Given India's ~47% OOP burden for CVD care, the societal ICER may differ materially. Flagged as a limitation; societal scenario not estimable from available data.

6. **EQ-5D utility source.** Utilities derived from PROLIFIC trial participants at 2-year follow-up. The Jyani (2023) Indian EQ-5D-5L value set was not applied; trial values were used as collected. If an India-specific tariff becomes available, utilities should be recalculated.

7. **Background mortality not sex-disaggregated.** SRS 2020–24 all-population (pooled sex) qx values used. Sex-specific life tables would improve precision, particularly for a mixed-sex prevention cohort.

8. **Age-band mortality assigned to integer ages.** Band-level qx values applied uniformly to all integer ages within each SRS band. Linear interpolation between band midpoints would improve precision at band boundaries.

9. **MI and stroke assumed mutually exclusive within a cycle.** Given annual cycles this is a reasonable approximation, but in patients with high baseline risk the probability of experiencing both events within a 12-month period is non-zero.

10. **Recurrent event costs applied as expected values.** Recurrent event costs (`Cost_recurrent_MI`, `Cost_recurrent_Stroke`) are weighted by the probability of surviving the recurrent event each cycle, applied as an ongoing cost in Post-MI and Post-stroke states. This assumes a constant recurrence probability across all cycles in the post-event state, independent of time since first event.

11. **10-year horizon as base case.** The primary analysis uses a 10-year horizon consistent with the PROLIFIC trial follow-up period. Lifetime analysis is presented as a scenario. CVD prevention interventions with durable effects accumulate QALY gains over decades; the lifetime scenario demonstrates substantially larger incremental benefits and remains clearly cost-effective (ICER well below the willingness-to-pay threshold).

---

## How to cite this repository

This code archive is permanently deposited on Zenodo:

> PROLIFIC-CUA: R implementation and Excel-validation code for the PROLIFIC cost-effectiveness model. Zenodo. https://doi.org/10.5281/zenodo.22076709

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.22076709.svg)](https://doi.org/10.5281/zenodo.22076709)
