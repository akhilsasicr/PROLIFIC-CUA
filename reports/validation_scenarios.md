# Validation scenario results

Results from the diagnostic scripts in `R/validation/`. All three re-run against the current
base case (2026-12-10, workbook v8: stroke-medication weighting and post-MI enalapril price
corrections, `Cost_index_Stroke` / `Cost_recurrent_Stroke` 18,119.50, `Cost_annualTx_post_MI`
16,354.38, `Cost_annualTx_post_stroke` 10,831.53; 2026-09-01: stroke-cost correction; prior 2026-08-24: corrected recurrent-MI probability, updated cost
parameters including recurrent-event costs, SRS 2020-2024 background mortality). Each script also
saves its full results to `outputs/validation/` or `outputs/psa_convergence/` when run.

## Cross-event transition omission (`2b_crossover_scenario_analysis.R`)

The model doesn't allow a patient to move between Post-MI and Post-Stroke — someone who's had
an MI can't later have a stroke in the model, and vice versa. This is a simplification, not a
technical limitation, and the question is whether it biases the result in favor of the
intervention or against it.

The script tests this by adding cross-over transitions back in, under two assumptions about how
common they'd be (using each arm's own risk, or a shared risk based on usual care) and three
multipliers on how much riskier a post-event patient is (1x, 1.5x, 2x the risk of a first event).
That's 12 scenarios across both horizons.

In every one of the 12 scenarios, usual care picks up more cross-over events than the
intervention arm, and adding those events always increases the intervention's incremental QALY
gain, never decreases it. At 10 years the ICER moves from 80,115 down to between 78,211 and
79,554 depending on the scenario. At the lifetime horizon the ICER rises (2,915 up to 3,912)
but stays far under the willingness-to-pay threshold of 234,859.

So the omission understates the intervention's QALY benefit in every scenario; at the lifetime
horizon it also understates the extra cost, but the conclusion does not change.

## Disutility convention (`2c_disutility_convention_sensitivity.R`)

The model reduces QALYs for an MI or stroke using the probability that the patient survives the
event, not the total probability of the event happening. The alternative would be to apply the
QALY loss to everyone who has the event, including those who die from it - but that double-counts
the death itself, since dying already removes all future QALYs on its own.

The script checks what would happen if the total-probability convention were used instead. At 10
years the ICER would move by -0.72% (80,115 to 79,538); at the lifetime horizon by -0.25% (2,915
to 2,908). Neither changes which side of the cost-effectiveness threshold the result falls on -
the choice of convention doesn't affect the study's conclusion, it's a small effect either way.

## PSA convergence (`2d_psa_convergence_check.R`)

The PSA runs 5,000 iterations. This checks whether that's actually enough, using two tests per
arm: whether the running average has settled down over the last 10% of iterations, and whether
the Monte Carlo standard error is small relative to the mean (under 2%).

All four checks (both arms, both horizons) pass comfortably - the standard error is about 0.016%
of the mean in every case, well under the 2% threshold. 5,000 iterations is more than enough.
