* NSGA-II prototype demonstration; this is not optimizer(nsga2).
* Run from the source workspace, where gm_nsga2.ado is available on adopath.
* Frame names must be unused; original data stay in their own frames.
version 16.0
set more off
frame create nsga_data
frame change nsga_data
set seed 20261004
set obs 96
generate byte training = _n <= 48
generate double age = 40 + 10*rnormal() + 4*training
generate double earnings_before = 10 + .2*age + 3*rnormal()
generate byte college = runiform() < .4
generate double age_squared = age^2
generate double age_earnings = age*earnings_before
generate double earnings_after = earnings_before + 2*training + 3*rnormal()
* Trade-offs between balance, retention and closeness of the matches.
* Rule: minimize worst SMD while retaining at least 80%; otherwise maximize retention.
gm_nsga2 age earnings_before college, treatment(training) ///
    balance(age earnings_before college age_squared age_earnings) ///
    noreplacement exact(college) caliper(1) popsize(16) generations(9) ///
    maxweight(10) seed(42) minretention(.8) frontier(nsga_front)
matrix NSGAW = r(weights)
scalar nsga_smd = r(max_smd)
scalar nsga_n = r(N_matched)
local nsga_choice = r(choice)

frame nsga_front: list, noobs
frame nsga_front: list if design == `nsga_choice', noobs

* Make the selected matches through the actual Stata wrapper.
* Exact college status and calipers agree with the prototype search above.
gm_match age earnings_before college, treatment(training) weights(NSGAW) ///
    balance(age earnings_before college age_squared age_earnings) ///
    noreplacement exact(college) caliper(1) seed(42) ///
    outcome(earnings_after) pairs(nsga_pairs)
scalar chosen_n = r(N_matched)
scalar chosen_att = r(effect)
matrix chosen_balance = r(balance)
scalar checked_smd = 0
forvalues j = 1/5 {
    scalar checked_smd = max(checked_smd,abs(chosen_balance[`j',6]))
}
assert abs(checked_smd - nsga_smd) < 1e-10
assert chosen_n == nsga_n
display "Matched ATT, thousands of dollars: " chosen_att
matrix list chosen_balance, format(%9.3f)
frame change default
