version 16.0
* Run with the repository root as the working directory.
global GM_ROOT = subinstr(c(pwd), "\", "/", .)
confirm file "$GM_ROOT/genmatch.ado"
capture log close _all
log using "tests/gp_stata_results.log", text replace
capture mkdir "tests/install_plus"
sysdir set PLUS "$GM_ROOT/tests/install_plus"
net install genmatch, from("$GM_ROOT") replace
cd "$GM_ROOT/tests"
capture confirm file "C:/Python314/python.exe"
if !_rc python set exec "C:/Python314/python.exe"
findfile gm_gp.py
assert strpos("`r(fn)'", "install_plus") > 0
findfile genmatch_gp.do
local gp_tutorial "`r(fn)'"
capture noisily do "`gp_tutorial'"
local gp_rc = _rc
display "GP_TUTORIAL_RETURN_CODE=" `gp_rc'
if `gp_rc' != 0 {
    log close
    exit, clear
}
frame change gm_gp_example
* Learned features exist and balance still has the five prespecified rows.
assert rowsof(gp_balance) == 5
assert colsof(gp_scaling) == 2
assert rowsof(gp_scaling) == 3
frame gp_pairs: count
scalar n_gp_pairs = r(N)
frame gp_reused: count
assert r(N) == n_gp_pairs
frame gp_pairs: generate long checkrow = _n
frame gp_reused: generate long checkrow = _n
frame gp_pairs: frlink 1:1 checkrow, frame(gp_reused) generate(reuse_link)
frame gp_pairs: frget reused_control=control_obs reused_weight=pair_weight, from(reuse_link)
frame gp_pairs: assert control_obs == reused_control
frame gp_pairs: assert abs(pair_weight-reused_weight) < 1e-12
* Use different prefixes on additional searches; leave the first learned data alone.
genmatch age college earnings_before, treatment(training) ///
    balance(age college earnings_before age_squared age_earnings) ///
    optimizer(gp) objective(smd) exact(college) caliper(1) ///
    popsize(8) generations(2) gpdepth(2) seed(43) gpprefix(constrained_) pairs(gp_constrained)
assert r(N_matched) >= 2
* Check generated missing values and mapping for a restricted design sample.
genmatch age college earnings_before if _n <= 180, treatment(training) ///
    balance(age college earnings_before age_squared age_earnings) ///
    optimizer(gp) objective(smd) popsize(16) generations(3) ///
    seed(42) gpprefix(subsample_) pairs(gp_subsample)
local generated_sample "`r(gp_features)'"
foreach feature of local generated_sample {
    assert missing(`feature') if _n > 180
    assert !missing(`feature') if _n <= 180
}
* Scalar/vector labels are valid even when GP selects no features.
genmatch age college earnings_before, treatment(training) ///
    optimizer(gp) objective(smd) gppenalty(100) popsize(8) generations(2) ///
    seed(43) gpprefix(none_) pairs(gp_none)
assert r(gp_nodes) == 0
assert "`r(gp_features)'" == ""
assert colsof(r(weights)) == 3
capture genmatch age college earnings_before, treatment(training) ///
    optimizer(gp) gpdepth(7) gpprefix(bad_) pairs(should_not_exist)
assert _rc != 0
capture confirm variable bad_1
assert _rc != 0
* Run the ordinary existing integration suite as a regression check.
capture noisily do "$GM_ROOT/tests/stata_smoke.do"
local regression_rc = _rc
display "GP_REGRESSION_RETURN_CODE=" `regression_rc'
display "GP_STATA_CHECK_COMPLETE"
log close
exit, clear
