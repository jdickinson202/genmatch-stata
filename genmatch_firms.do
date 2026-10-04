* Firm subsidy example: simulated teaching data, not an empirical study.
* Requires installed genmatch and configured Python, NumPy, SciPy.
* Frame names must be unused. Existing data stay in their own frames.
version 16.0
set more off
frame create gm_firms_example
frame change gm_firms_example
set seed 2027
set obs 180
generate long firm_id = _n
generate byte region = ceil(3*runiform())
generate double employees_before = 5 + 45*runiform()
generate double profit_before = 10 + .7*employees_before + 3*region + 5*rnormal()
generate byte subsidy = runiform() < invlogit(-2 + .03*employees_before + .2*region)
generate double profit_after = profit_before + 5*subsidy + 5*rnormal()
label variable firm_id "Permanent firm identifier"
label variable region "Region before subsidy (1, 2, or 3)"
label variable employees_before "Employment before subsidy"
label variable profit_before "Profit before subsidy, thousands of dollars"
label variable subsidy "Received subsidy (0/1)"
label variable profit_after "Profit after subsidy, thousands of dollars"
label data "Simulated firms; subsidy adds 5 thousand dollars to profit"

* Make dummy variables explicitly: factor notation i.region is not accepted.
generate byte region2 = region == 2
generate byte region3 = region == 3

* Region is in the distance list so exact(region) can enforce the same region.
* Balance uses dummies: averaging the codes 1, 2, and 3 would hide composition.
genmatch employees_before profit_before region, treatment(subsidy) ///
    exact(region) balance(employees_before profit_before region2 region3) ///
    outcome(profit_after) objective(smd) popsize(16) generations(5) ///
    seed(42) pairs(firm_pairs)
matrix firm_balance = r(balance)
scalar firm_att = r(effect)
scalar firm_dropped = r(N_dropped)
display "Matched profit difference, thousands of dollars: " firm_att
display "Subsidized firms dropped: " firm_dropped
matrix list firm_balance, format(%9.3f)

* Subgroup example: restrict the analysis to region 1; do not alter source rows.
genmatch employees_before profit_before if region == 1, treatment(subsidy) ///
    outcome(profit_after) popsize(16) generations(5) seed(42) pairs(region1_pairs)
scalar region1_att = r(effect)
display "Region 1 matched profit difference: " region1_att
frame change default
