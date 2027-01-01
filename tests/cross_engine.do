* Fixed weights: the Mata and Python engines must report the same design.
* Bootstrap p-values use different random numbers, so they only need to be close.
version 16.0
clear all
set seed 99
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
        foreach engine in mata python {
            quietly gm_match x1 x2 c `condition', treatment(treat) outcome(y) balance(x1 x2 c z) ///
                weights(W) pairs(p_`engine') generate(u_`engine') engine(`engine') `rest'
            foreach m in balance fitness value par ecaliper weights {
                matrix `engine'_`m' = r(`m')
            }
            foreach s in N N_matched N_dropped N_pairs N_support_dropped sum_pair_weight effect {
                scalar `engine'_`s' = r(`s')
            }
        }
        foreach m in balance fitness value par ecaliper weights {
            mata: A = st_matrix("mata_`m'"); B = st_matrix("python_`m'")
            mata: assert((A :>= .) == (B :>= .)); assert(mreldif(editmissing(A,0), editmissing(B,0)) < 1e-9)
        }
        foreach s in N N_matched N_dropped N_pairs N_support_dropped sum_pair_weight effect {
            assert reldif(mata_`s', python_`s') < 1e-9
        }
        assert abs(u_mata - u_python) < 1e-9
        foreach engine in mata python {
            frame p_`engine': sort anchor_obs treated_obs control_obs
            frame p_`engine': mata: P_`engine' = st_data(., (1..5))
            frame drop p_`engine'
        }
        mata: assert(mreldif(P_mata, P_python) < 1e-9)
        local ++designs
    }
}
display as text "`designs' designs agree"
foreach engine in mata python {
    quietly gm_match x1 x2 z, treatment(treat) weights(W) pairs(b_`engine') nboots(2000) engine(`engine')
    matrix `engine' = r(balance)
}
mata: assert(max(abs(st_matrix("mata")[.,10] - st_matrix("python")[.,10])) < .06)
display as result "Engines agree."
