* Genetic programming tutorial: run after installing genmatch and Python setup.
* Uses simulated data supplied with the package; frame names must be unused.
version 16.0
set more off
findfile genmatch_training.dta
local teaching_data "`r(fn)'"
frame create gm_gp_example
frame change gm_gp_example
use "`teaching_data'"
generate double age_squared = age^2
generate double age_earnings = age*earnings_before

* Choose this balance checklist BEFORE searching; it stays fixed throughout GP.
* GP learns expressions from age, college, and previous earnings only.
* Later earnings are used for the estimate after the search.
genmatch age college earnings_before, treatment(training) ///
    balance(age college earnings_before age_squared age_earnings) ///
    outcome(earnings_after) optimizer(gp) objective(smd) ///
    gpfeatures(2) gpdepth(3) gppenalty(.001) gpprefix(learn_) ///
    popsize(16) generations(5) seed(42) pairs(gp_pairs)

* Save everything needed for reuse before another command replaces r().
matrix gp_weights = r(weights)
matrix gp_balance = r(balance)
matrix gp_scaling = r(gp_scaling)
local gp_covariates "`r(covariates)'"
local gp_balancevars "`r(balancevars)'"
local gp_features "`r(gp_features)'"
local gp_expressions "`r(gp_expressions)'"
scalar gp_att = r(effect)
display "Learned variables: `gp_features'"
display "Expressions: `gp_expressions'"
display "Estimated ATT, thousands of dollars: " gp_att
matrix list gp_weights
matrix list gp_balance, format(%9.3f)
matrix list gp_scaling

* Original variables plus the selected generated variables reproduce distances.
* No search is needed; give the original balance checklist again.
gm_match `gp_covariates', treatment(training) weights(gp_weights) ///
    balance(`gp_balancevars') outcome(earnings_after) seed(42) pairs(gp_reused)
assert abs(r(effect)-gp_att) < 1e-10
gm_balance `gp_balancevars', treatment(training) pairs(gp_pairs)

* Keep learned variables with the data if you save your work.
* GP may select no new features if none beats its baseline after the penalty.
* Check balance and retention; GP has not been validated as superior to GenMatch.
frame change default
