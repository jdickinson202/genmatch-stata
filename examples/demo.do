version 16.0
clear all
set more off
set seed 2026
set obs 240
generate long original_id = _n
generate double x1 = rnormal()
generate double x2 = rnormal() + .4*x1
generate byte x3 = runiform() < .4
generate byte treat = runiform() < invlogit(.6*x1-.3*x2+.3*x3)
generate double y = 2*treat + x1 + .5*x2 + rnormal()
generate double x1sq = x1^2
generate double x1x2 = x1*x2

* Modest settings for a runnable demonstration; increase for serious searches.
genmatch x1 x2 x3, treatment(treat) balance(x1 x2 x3 x1sq x1x2) ///
    outcome(y) popsize(24) generations(10) wait(3) seed(2026) ///
    pairs(demo_pairs) generate(match_weight)
matrix W = r(weights)
matrix B = r(balance)
matrix H = r(history)
scalar estimated_att = r(effect)
matrix list W
matrix list B
matrix list H
display "Simulated DGP treatment coefficient = 2; estimated ATT = " estimated_att
frame demo_pairs: list treated_obs control_obs anchor_obs pair_weight distance in 1/10

* Reuse weights with the identical matching design and seed.
gm_match x1 x2 x3, treatment(treat) weights(W) ///
    balance(x1 x2 x3 x1sq x1x2) seed(2026) pairs(fixed_pairs)
gm_balance x1 x2 x3 x1sq x1x2, treatment(treat) pairs(fixed_pairs)

* Inspect on SMD criterion as a separate design.
genmatch x1 x2 x3, treatment(treat) balance(x1 x2 x3 x1sq x1x2) ///
    objective(smd) popsize(24) generations(10) seed(2026) pairs(smd_pairs)
