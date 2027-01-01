* Every search option, callbacks, cleanup, records.
version 16.0
clear all
set more off
set seed 20270101
quietly set obs 120
generate byte treat = _n <= 45
generate double a = rnormal() + .4*treat
generate double b = rpoisson(3)
generate double c = runiform() < .4
generate double ow = .5 + runiform()
generate double y = a + treat + rnormal()

mata:
real rowvector test_smd_loss(real matrix m, real matrix b)
{
    real rowvector d
    // weighted mean gap of the first balance covariate
    d = (m[.,3]'b[m[.,1],1] - m[.,3]'b[m[.,2],1]) :/ sum(m[.,3])
    return(abs(d))
}
real scalar test_mean_p(real rowvector p) return(mean(p'))
end

local state = c(rngstate)
local run 0
foreach search in "optimizer(genetic)" "optimizer(de)" "optimizer(random)" ///
    "optimizer(de) integer maxweight(20)" "optimizer(genetic) integer minweight(1) maxweight(9)" ///
    "objective(smd)" "objective(smd) loss(max)" "objective(qqmean.mean)" "objective(qqmean.max)" ///
    "objective(qqmedian.median)" "objective(qqmedian.mean)" "objective(qqmedian.max)" ///
    "objective(qqmax.mean)" "objective(qqmax.max)" "loss(max)" "noks unpaired" ///
    "estimand(ATC) m(2)" "estimand(ATE)" "noreplacement" "noties m(3)" "obsweights(ow) m(2)" ///
    "caliper(.5)" "exact(c)" "commonsupport" "nboots(20)" "nomemory" "ksmethod(asymptotic)" ///
    "noreplacement caliper(.3) optimizer(de)" "estimand(ATE) noreplacement caliper(1)" ///
    "fitfunction(test_smd_loss)" "lossfunction(test_mean_p)" {
    local ++run
    quietly genmatch a b c, treatment(treat) outcome(y) popsize(10) generations(3) ///
        wait(9) seed(7) pairs(s`run') nolog `search'
    assert "`r(engine)'" == "mata"
    matrix w1 = r(par)
    matrix f1 = r(fitness)
    matrix b1 = r(balance)
    matrix h1 = r(history)
    local n1 = r(N_pairs)
    assert rowsof(h1) == 4
    * the worst-fitness record never falls (coverage comes first without replacement)
    if !strpos("`search'", "noreplacement") {
        mata: h = st_matrix("h1")[.,2]; assert(all(h[|2 \ 4|] :>= h[|1 \ 3|]))
    }
    if strpos("`search'", "integer") mata: assert(all(st_matrix("w1") :== round(st_matrix("w1"))))
    if strpos("`search'", "caliper(.3)") assert r(N_dropped) > 0
    * same seed, same search
    quietly genmatch a b c, treatment(treat) popsize(10) generations(3) ///
        wait(9) seed(7) pairs(t`run') nolog `search'
    mata: assert(st_matrix("r(par)") == st_matrix("w1"))
    * the reported fitness and balance are those of the reported weights
    local fixed : subinstr local search "integer" "", word
    quietly gm_match a b c, treatment(treat) weights(w1) seed(7) pairs(u`run') `fixed'
    assert r(N_pairs) == `n1'
    mata: assert(mreldif(st_matrix("r(fitness)"), st_matrix("f1")) < 1e-12)
    mata: assert(mreldif(st_matrix("r(balance)"), st_matrix("b1")) < 1e-12)
    frame s`run' {
        assert treated_obs <= 45 & control_obs > 45 & pair_weight > 0 & distance < .
        if strpos("`search'", "noreplacement") & !strpos("`search'", "ATE") {
            bysort control_obs: assert _N == 1
        }
    }
    display as text "ok: `search'"
}
assert c(rngstate) == "`state'"

* gm_balance reproduces the balance table, including weights and bootstrap.
foreach extra in "" "obsweights(ow)" {
    local ++run
    quietly gm_match a b c, treatment(treat) weights(w1) m(2) pairs(v`run') nboots(50) `extra'
    matrix b1 = r(balance)
    quietly gm_balance a b c, treatment(treat) pairs(v`run') nboots(50)
    mata: assert(mreldif(st_matrix("r(balance)"), st_matrix("b1")) < 1e-12)
}

* A swap of two rows or one changed value is caught.
quietly gm_match a b c, treatment(treat) weights(w1) pairs(sig)
generate long row = _n
gsort -row
capture gm_balance a, treatment(treat) pairs(sig)
assert _rc == 459
sort row
quietly gm_balance a, treatment(treat) pairs(sig)
replace b = b+1 in 120
capture gm_balance a, treatment(treat) pairs(sig)
assert _rc == 459
replace b = b-1 in 120
quietly gm_balance a, treatment(treat) pairs(sig)

* Errors leave no frame, variable, or changed random-number state behind.
generate double bad = y
replace bad = . in 3
matrix W2 = (1,2)
matrix Wneg = (1,-1,1)
matrix Dbad = (0,1\2,1\0,1)
matrix Rbad = (1,500,-1)
generate double flat = 1e9
foreach wrong in "outcome(bad) weights(w1) generate(g)" "weights(W2)" "weights(Wneg)" ///
    "domains(Dbad)" "restrict(Rbad)" "m(500)" "objective(nope)" "loss(nope)" "optimizer(nope)" ///
    "ksmethod(nope)" "fitfunction(no_such)" "popsize(3)" "caliper(1 2)" "exact(y)" ///
    "starting(1 1)" "starting(0 0 0)" "estimand(ATX)" "mutation(2)" "dtolerance(-1)" ///
    "integer starting(1 1.5 1)" "engine(r)" "engine(python)" "fitfunction(module:function)" "optimizer(gp) gpdepth(7)" ///
    "optimizer(gp) gpfeatures(0)" "optimizer(gp) gppenalty(-1)" "optimizer(gp) weights(w1)" "workers(0)" "caliper(0)" {
    capture genmatch a b c, treatment(treat) pairs(never) popsize(6) generations(1) nolog `wrong'
    local rc = _rc
    assert `rc' != 0
    capture frame never: count
    assert _rc != 0
    capture confirm variable g
    assert _rc != 0
}
capture genmatch a flat, treatment(treat) pairs(never) nolog
assert _rc == 198
assert c(rngstate) == "`state'"

* Restricting pairs, and a record file that is never overwritten.
matrix R = (1,46,-1 \ 2,47,0)
quietly gm_match a b c, treatment(treat) weights(w1) restrict(R) pairs(rs)
frame rs: assert !(treated_obs==1 & control_obs==46)
frame rs: count if treated_obs==2 & control_obs==47
assert r(N) == 1
tempfile record
quietly genmatch a b c, treatment(treat) popsize(6) generations(2) printlevel(3) ///
    projectpath("`record'") pairs(rec)
confirm file "`record'"
global GM_RECORD "`record'"
capture genmatch a b c, treatment(treat) popsize(6) generations(1) nolog projectpath("`record'") pairs(never)
assert _rc == 602

* Small units of measurement are not constants; [if] keeps observation numbers.
generate double tiny = a*1e-9
quietly genmatch tiny b if _n > 10, treatment(treat) popsize(6) generations(1) nolog pairs(ifs) generate(used)
frame ifs: assert treated_obs > 10
assert used == 0 if _n <= 10
quietly summarize used
assert abs(r(sum) - 2*35) < 1e-9
mata: mata drop test_smd_loss() test_mean_p()
display as result "Mata engine tests passed."
