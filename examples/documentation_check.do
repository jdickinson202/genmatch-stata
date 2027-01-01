version 16.0
* Run with the repository root as the working directory.
global GM_ROOT = subinstr(c(pwd), "\", "/", .)
confirm file "$GM_ROOT/genmatch.ado"
capture log close _all
log using "tests/documentation_results.log", text replace
adopath ++ "$GM_ROOT"
capture confirm file "C:/Python314/python.exe"
if !_rc python set exec "C:/Python314/python.exe"
capture noisily do "genmatch_tutorial.do"
local tutorial_rc = _rc
display "TUTORIAL_RETURN_CODE=" `tutorial_rc'
* Save the labeled, clean training dataset, including the probability for inspection.
if `tutorial_rc' == 0 {
    frame gm_example: label variable id "Permanent person identifier"
    frame gm_example: label variable age "Age in years before training"
    frame gm_example: label variable college "College completed before training (0/1)"
    frame gm_example: label variable training "Received training (0/1)"
    frame gm_example: label variable p "Simulated probability of receiving training"
    frame gm_example: label data "Simulated job training; treatment adds 2 thousand dollars"
    frame gm_example: preserve
    frame gm_example: keep id age college earnings_before training earnings_after p
    frame gm_example: save "genmatch_training.dta", replace
    frame gm_example: restore
}

frame create gm_match_example
frame change gm_match_example
sysuse auto

* Search once, then save the weights immediately.
genmatch weight length mpg, treatment(foreign) ///
    popsize(16) generations(5) seed(42) pairs(first_pairs)
matrix saved_weights = r(weights)
matrix list saved_weights

* Use the same design and weights, without a new search.
gm_match weight length mpg, treatment(foreign) ///
    weights(saved_weights) seed(42) outcome(price) pairs(second_pairs)
scalar matched_price_difference = r(effect)
matrix matched_balance = r(balance)
display "Matched price difference, dollars: " matched_price_difference
matrix list matched_balance, format(%9.3f)
gm_balance weight length mpg, treatment(foreign) pairs(second_pairs)

frame create gm_balance_example
frame change gm_balance_example
sysuse auto
genmatch weight length mpg, treatment(foreign) ///
    popsize(16) generations(5) seed(42) pairs(balance_pairs)

* Check matching variables and an additional car characteristic.
gm_balance weight length mpg displacement, ///
    treatment(foreign) pairs(balance_pairs)
matrix balance_table = r(balance)
matrix list balance_table, format(%9.3f)

* Show only before/after standardized mean differences.
matrix smd_table = balance_table[1...,3], balance_table[1...,6]
matrix list smd_table, format(%9.3f)

frame change default
findfile genmatch_training.dta
local training_data "`r(fn)'"
frame create gm_saved_example
frame gm_saved_example: use "`training_data'"
frame change gm_saved_example
describe
assert _N == 200
assert inlist(training,0,1)
do "genmatch_firms.do"
frame gm_firms_example: preserve
frame gm_firms_example: keep firm_id region employees_before profit_before subsidy profit_after
frame gm_firms_example: save "genmatch_firms.dta", replace
frame gm_firms_example: restore
python: import numpy, scipy; print(numpy.__version__, scipy.__version__)
translate genmatch.sthlp tests/genmatch_help.txt, translator(smcl2txt) replace
translate gm_match.sthlp tests/gm_match_help.txt, translator(smcl2txt) replace
translate gm_balance.sthlp tests/gm_balance_help.txt, translator(smcl2txt) replace
display "DOCUMENTATION_CHECK_COMPLETE"
log close
exit, clear
