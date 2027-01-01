* Whole searches with optimizer(gp) and gm_nsga2; tests/search_reference.do
* checks their building blocks.
version 16.0
clear all
set more off
set seed 4711
quietly set obs 90
generate byte treat = _n <= 30
generate double a = rnormal() + .5*treat
generate double b = 20 + 5*rnormal() + treat
generate double c = runiform() < .4
generate double aa = a^2
generate double ab = a*b
generate double ow = 1 + runiform()
generate double y = a + treat + rnormal()
local state = c(rngstate)
local run 0
foreach search in "objective(smd)" "objective(pvals)" "objective(qqmean.max)" "objective(smd) gpdepth(1) gpfeatures(3)" ///
    "objective(smd) estimand(ATC) m(2)" "objective(smd) estimand(ATE) obsweights(ow)" ///
    "objective(smd) noreplacement" "objective(smd) exact(c) caliper(1)" "objective(smd) integer maxweight(9)" ///
    "objective(smd) domains(D)" "objective(smd) nomemory" "objective(smd) softlimit wait(2)" ///
    "objective(smd) mutation(1)" "gppenalty(100)" {
    local ++run
    matrix D = (1,1 \ 0,10 \ 2,3)
    local common treatment(treat) balance(a b c aa ab) nolog seed(9)
    local size popsize(20) generations(4) wait(9)
    if strpos("`search'", "wait(") local size popsize(20) generations(4)
    quietly genmatch a b c, `common' `size' optimizer(gp) outcome(y) pairs(s`run') gpprefix(s`run'_) `search'
    foreach m in par fitness balance gp_selection history {
        matrix `m' = r(`m')
    }
    local covariates `r(covariates)'
    local features `r(gp_features)'
    local nodes = r(gp_nodes)
    local kept = r(N_matched)
    scalar effect = r(effect)
    assert c(rngstate) == "`state'"
    assert colsof(par) == 3 + `: word count `features''
    assert rowsof(balance) == 5
    * the penalty is the only difference between selection and reported scores
    local penalty = cond(strpos("`search'", "gppenalty"), 100, .001)
    mata: assert(max(abs((st_matrix("fitness") :- `penalty'*`nodes') - st_matrix("gp_selection"))) < 1e-12)
    if `penalty' == 100 assert `nodes' == 0
    if strpos("`search'", "domains") {
        assert par[1,1] == 1 & par[1,3] >= 2 & par[1,3] <= 3
    }
    if strpos("`search'", "integer") mata: assert(all(st_matrix("par") :== round(st_matrix("par"))))
    * same seed, same search; caching changes nothing
    quietly genmatch a b c, `common' `size' optimizer(gp) pairs(t`run') gpprefix(t`run'_) `search' ///
        `=cond(strpos("`search'", "nomemory"), "", "nomemory")'
    mata: assert(st_matrix("r(par)") == st_matrix("par"))
    forvalues j = 1/`: word count `features'' {
        assert s`run'_`j' == t`run'_`j'
    }
    * the saved variables and weights reproduce the design, without a search
    local fixed : subinstr local search "integer" "", word
    local fixed : subinstr local fixed "domains(D)" ""
    local fixed : subinstr local fixed "caliper(1)" "caliper(1 1 1`=cond("`features'" == "", "", subinstr("`features'", "s`run'_", " 1e100 ", .))')"
    forvalues j = 1/3 {
        local fixed : subinstr local fixed "1e100 `j'" "1e100", all
    }
    quietly gm_match `covariates', `common' outcome(y) weights(par) pairs(u`run') `fixed'
    assert r(N_matched) == `kept'
    assert reldif(r(effect), effect) < 1e-10
    mata: assert(mreldif(st_matrix("r(fitness)"), st_matrix("fitness")) < 1e-10)
    mata: assert(mreldif(st_matrix("r(balance)"), st_matrix("balance")) < 1e-10)
    * never worse than the starting design
    if !strpos("`search'", "domains") {
        matrix one = (1,1,1)
        quietly gm_match a b c, `common' weights(one) pairs(v`run') `=subinstr("`search'", "caliper(1)", "caliper(1)", 1)'
        if r(N_matched) == `kept' {
            matrix base = r(fitness)
            assert gp_selection[1,1] >= base[1,1] - 1e-12
        }
    }
    quietly gm_balance a b c aa ab, treatment(treat) pairs(s`run')
    capture drop s`run'_*
    capture drop t`run'_*
    display as text "ok: gp `search' (`nodes' nodes)"
}

* Learned features cover only the sample, and changing one is noticed.
quietly genmatch a b c if _n > 5, treatment(treat) balance(a b c aa ab) objective(smd) optimizer(gp) ///
    popsize(20) generations(3) seed(3) pairs(part) nolog
assert "`r(gp_features)'" != ""
assert missing(gp_1) if _n <= 5
assert !missing(gp_1) if _n > 5
frame part: assert strpos(_gm_gp[1], "expressions")
quietly gm_balance a, treatment(treat) pairs(part)
quietly replace gp_1 = gp_1 + 1 in 50
capture gm_balance a, treatment(treat) pairs(part)
assert _rc == 459
drop gp_*

* An error after the search removes the learned features and the frame.
tempfile record
quietly genmatch a b c, treatment(treat) objective(smd) balance(a b c aa ab) optimizer(gp) popsize(20) ///
    generations(3) seed(3) pairs(rec) printlevel(3) projectpath("`record'")
assert "`r(gp_features)'" != ""
drop gp_*
capture genmatch a b c, treatment(treat) objective(smd) balance(a b c aa ab) optimizer(gp) popsize(20) ///
    generations(3) seed(3) pairs(never) nolog projectpath("`record'")
assert _rc == 602
capture confirm variable gp_1
assert _rc != 0
capture frame never: count
assert _rc != 0
capture copy "`record'" "$GM_ROOT/tests/gp_record.json", replace

* NSGA-II: fixed budget, valid trade-offs, and a design gm_match reproduces.
foreach options in "" "noreplacement caliper(.6)" "integer maxweight(9)" "estimand(ATE) exact(c)" "minretention(1) noreplacement caliper(.6)" {
    local ++run
    quietly gm_nsga2 a b c, treatment(treat) balance(a b c aa ab) popsize(12) generations(5) seed(8) ///
        frontier(f`run') `options'
    assert r(evaluations) == 72
    assert c(rngstate) == "`state'"
    matrix W = r(weights)
    scalar smd = r(max_smd)
    scalar kept = r(N_matched)
    local choice = r(choice)
    frame f`run' {
        assert reldif(max_smd[`choice'], smd) < 1e-12 & matched[`choice'] == kept
        assert w1 >= 0 & w2 >= 0 & w3 >= 0
        if strpos("`options'", "integer") assert w1 == round(w1) & w3 <= 9
        mata: V = st_data(., ("max_smd","retention","rms_gap")); V[.,2] = -V[.,2]
        mata: for (i=1; i<=rows(V); i++) assert(!any(rowmin(V :<= V[i,.]) :& rowmax(V :< V[i,.])))
        if "`options'" == "minretention(1) noreplacement caliper(.6)" {
            quietly summarize retention
            if r(max) < 1 assert retention[`choice'] == r(max)
        }
    }
    local fixed : subinstr local options "minretention(1)" ""
    local fixed : subinstr local fixed "integer maxweight(9)" ""
    quietly gm_match a b c, treatment(treat) balance(a b c aa ab) weights(W) seed(8) pairs(m`run') `fixed'
    assert r(N_matched) == kept
    matrix B = r(balance)
    mata: assert(reldif(max(abs(st_matrix("B")[.,6])), st_numscalar("smd")) < 1e-10)
    quietly gm_nsga2 a b c, treatment(treat) balance(a b c aa ab) popsize(12) generations(5) seed(8) ///
        frontier(g`run') `options'
    mata: assert(st_matrix("r(weights)") == st_matrix("W"))
    display as text "ok: nsga2 `options'"
}
foreach wrong in "minretention(2)" "popsize(3)" "starting(0 0 0)" "integer starting(1 1.5 1)" "exact(y)" {
    capture gm_nsga2 a b c, treatment(treat) frontier(never) popsize(6) generations(1) `wrong'
    assert _rc == 198
    capture frame never: count
    assert _rc != 0
}
assert c(rngstate) == "`state'"
display as result "Search tests passed."
