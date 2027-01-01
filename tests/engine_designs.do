* 51 further designs against answers saved from version 0.5.0's Python engine.
* Bootstrap p-values use different random numbers, so they only need to be close.
version 16.0
clear all
set seed 99
mata: gm_got = J(0, 1, .)
local designs 0
foreach n in 30 90 400 {
    foreach options in "" "estimand(ATC)" "estimand(ATE) m(2)" "m(3) unpaired" "noreplacement" ///
        "obsweights(ow) m(2)" "obsweights(ow) estimand(ATE) caliper(.8)" "exact(c)" "caliper(.4 1 2)" ///
        "commonsupport noks" "objective(smd)" "objective(qqmedian.max)" "objective(qqmax.mean)" ///
        "ksmethod(exact)" "ksmethod(asymptotic)" "tolerance(.01)" "if x1 > -1" {
        clear
        quietly set obs `n'
        generate byte treat = mod(_n,3) == 0
        generate double x1 = rnormal() + .5*treat
        generate double x2 = exp(rnormal())
        generate double c = mod(_n,2)
        generate double z = rpoisson(2)
        generate double ow = .3 + 2*runiform()
        generate double y = x1 + treat
        matrix W = (1000*runiform(), 1000*runiform(), 0)
        local condition
        local rest `options'
        if strpos("`options'", "if ") {
            local condition `options'
            local rest
        }
        quietly gm_match x1 x2 c `condition', treatment(treat) outcome(y) balance(x1 x2 c z) ///
            weights(W) pairs(p) generate(used) `rest'
        foreach m in balance fitness value par ecaliper weights {
            mata: gm_got = gm_got \ vec(st_matrix("r(`m')"))
        }
        foreach s in N N_matched N_dropped N_pairs N_support_dropped sum_pair_weight effect {
            mata: gm_got = gm_got \ st_numscalar("r(`s')")
        }
        mata: gm_got = gm_got \ quadcross(st_data(.,"used"), (1::st_nobs()))
        frame p: generate double tc = treated_obs*control_obs
        frame p: mata: gm_got = gm_got \ quadcross(st_data(.,("treated_obs","control_obs","tc","anchor_obs","distance")), st_data(.,"pair_weight"))
        frame drop p
        local ++designs
    }
}
quietly gm_match x1 x2 z, treatment(treat) weights(W) pairs(b) nboots(2000)
mata: gm_boot = st_matrix("r(balance)")[.,10]
clear
use "$GM_ROOT/tests/reference_values/engine_designs.dta"
mata: ref = st_data(., "v"); n = rows(gm_got)
mata: assert(rows(ref) == n+3)
mata: A = gm_got; B = ref[|1 \ n|]
mata: assert((A :>= .) == (B :>= .))
mata: assert(max(reldif(editmissing(A,0), editmissing(B,0))) < 1e-9)
mata: assert(max(abs(gm_boot - ref[|n+1 \ n+3|])) < .06)
mata: mata drop gm_got gm_boot ref n A B
display as result "`designs' saved designs agree."
