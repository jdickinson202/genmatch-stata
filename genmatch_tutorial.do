* genmatch tutorial: Stata 16+, Python, NumPy, SciPy.
* Run after installing the package and configuring Python (help genmatch).
* Creates separate frames; existing data stay in their own frames.
* Frame names must be unused; run once per session or remove example frames first.
* Short search budgets are for teaching, not universal research settings.
version 16.0
set more off

* Tutorial block 1
frame create gm_example
frame change gm_example
set seed 2026
set obs 200
generate long id = _n
generate double age = 20 + 40*runiform()
generate byte college = runiform() < .4
generate double earnings_before = 10 + .3*age + 4*college + 3*rnormal()
generate double p = invlogit(-2 + .025*age + .6*college)
generate byte training = runiform() < p
generate double earnings_after = earnings_before + 2*training + 3*rnormal()
label variable earnings_before "Previous earnings, thousands of dollars"
label variable earnings_after "Later earnings, thousands of dollars"

* Compare groups before matching.
tabulate training
summarize age college earnings_before

* Short search for learning the command.
genmatch age college earnings_before, treatment(training) ///
    outcome(earnings_after) popsize(16) generations(5) ///
    seed(42) pairs(training_pairs)

* Save results NOW, before another command replaces r().
matrix W = r(weights)
matrix B = r(balance)
scalar training_att = r(effect)
scalar matched_people = r(N_matched)
scalar dropped_people = r(N_dropped)

display "Estimated ATT, thousands of dollars: " training_att
display "Matched treated people: " matched_people
display "Dropped treated people: " dropped_people
matrix list B, format(%9.3f)

* Check the same matches again.
gm_balance age college earnings_before, ///
    treatment(training) pairs(training_pairs)

* View the first ten pairs without changing the active data.
frame training_pairs: list treated_obs control_obs pair_weight in 1/10


* Tutorial block 2
frame create gm_auto
frame change gm_auto
sysuse auto
genmatch weight length mpg, treatment(foreign) outcome(price) ///
    popsize(16) generations(5) seed(42) pairs(auto_pairs)
scalar auto_difference = r(effect)
matrix auto_balance = r(balance)
display "Matched price difference, dollars: " auto_difference
matrix list auto_balance, format(%9.3f)


* Tutorial block 3
frame change gm_example
generate double age_squared = age^2
genmatch age college earnings_before, treatment(training) ///
    balance(age college earnings_before age_squared) ///
    objective(smd) popsize(16) generations(5) seed(42) pairs(smd_pairs)
matrix smd_balance = r(balance)
matrix list smd_balance, format(%9.3f)


* Tutorial block 4
genmatch age college earnings_before, treatment(training) ///
    exact(college) caliper(.5) popsize(16) generations(5) ///
    seed(42) pairs(close_pairs)
scalar close_matched = r(N_matched)
scalar close_dropped = r(N_dropped)
display "Matched: " close_matched "   Dropped: " close_dropped


* Tutorial block 5
genmatch age college earnings_before, treatment(training) ///
    outcome(earnings_after) estimand(ATE) popsize(16) generations(5) ///
    seed(42) pairs(ate_pairs)
scalar example_ate = r(effect)

genmatch age college earnings_before, treatment(training) ///
    optimizer(de) objective(smd) popsize(16) generations(5) ///
    seed(42) pairs(de_pairs)


* Tutorial block 6
gm_match age college earnings_before, treatment(training) weights(W) ///
    outcome(earnings_after) seed(42) pairs(reused_pairs)
scalar reused_att = r(effect)
gm_balance age college earnings_before, treatment(training) pairs(reused_pairs)


* Tutorial block 7
genmatch age college earnings_before, treatment(training) ///
    m(2) noreplacement popsize(16) generations(5) ///
    seed(42) pairs(two_control_pairs)
scalar two_control_dropped = r(N_dropped)
display "Treated people without two available controls: " two_control_dropped


* Tutorial block 8
generate double input_weight = 1 + college
genmatch age college earnings_before, treatment(training) ///
    obsweights(input_weight) popsize(16) generations(5) ///
    seed(42) pairs(input_weight_pairs)

* One row per variable, in the order age, college, earnings_before.
* Each row contains its lower and upper permitted distance weight.
matrix bounds = (0,10 \ 1,1 \ 0,10)
genmatch age college earnings_before, treatment(training) domains(bounds) ///
    popsize(16) generations(5) seed(42) pairs(bounded_pairs)
matrix bounded_weights = r(weights)
matrix list bounded_weights

frame change default
display "Tutorial finished. Type frame dir to see its data and pair tables."
