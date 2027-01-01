* Run in licensed Stata 16+ after installation and Python configuration.
* tests/run_stata.do supplies the Windows runtime configuration for this workspace.
version 16.0
if "$GM_ROOT" == "" global GM_ROOT = subinstr(c(pwd), "\", "/", .)
clear all
set more off
input double(x treat y)
0   1  3
2   1  5
4   1  7
.1  0  0
2.1 0  2
4.1 0  4
end
matrix W = (1)
gm_match x, treatment(treat) $GM_ENGINE outcome(y) weights(W) pairs(att_pairs) generate(useweight)
assert abs(r(effect)-3) < 1e-12
assert r(N_matched)==3
assert r(N_pairs)==3
assert useweight==1
frame att_pairs: assert treated_obs==_n
frame att_pairs: assert control_obs==_n+3
frame att_pairs: assert pair_weight==1
matrix original_balance = r(balance)
gm_balance x, treatment(treat) pairs(att_pairs)
matrix new_balance = r(balance)
mata: assert(max(abs(st_matrix("original_balance") :- st_matrix("new_balance"))) < 1e-10)

gm_match x, treatment(treat) $GM_ENGINE outcome(y) estimand(ATC) weights(W) pairs(atc_pairs)
assert abs(r(effect)-3)<1e-12
gm_match x, treatment(treat) $GM_ENGINE outcome(y) estimand(ATE) weights(W) pairs(ate_pairs)
assert abs(r(effect)-3)<1e-12
assert r(N_matched)==6
assert r(N_pairs)==6

* Existing frame must fail without deleting it.
capture gm_match x, treatment(treat) $GM_ENGINE weights(W) pairs(att_pairs)
assert _rc==110
frame att_pairs: count
assert r(N)==3

* Modifying original row order must invalidate diagnostics.
gsort -x
capture gm_balance x, treatment(treat) pairs(att_pairs)
assert _rc!=0
sort x

clear
input double(x treat)
0 1
2 1
-1 0
1 0
3 0
end
gm_match x, treatment(treat) $GM_ENGINE weights(W) pairs(tie_pairs)
assert r(N_pairs)==4
frame tie_pairs: assert abs(pair_weight-.5)<1e-12
gm_match x, treatment(treat) $GM_ENGINE weights(W) noties pairs(notie_pairs)
assert r(N_pairs)==2

* Reproducible optimizer, hard bounds, and valid history.
genmatch x, treatment(treat) $GM_ENGINE popsize(4) generations(3) wait(2) seed(42) pairs(g1) nolog
matrix WA = r(weights)
matrix HA = r(history)
genmatch x, treatment(treat) $GM_ENGINE popsize(4) generations(3) wait(2) seed(42) pairs(g2) nolog
matrix WB = r(weights)
matrix HB = r(history)
mata: assert(max(abs(st_matrix("WA") :- st_matrix("WB"))) == 0)
mata: assert(max(abs(st_matrix("HA") :- st_matrix("HB"))) == 0)
assert r(generations)<=3

* Missing outcomes cannot select a different design sample.
generate double y=1
replace y=. in 1
capture genmatch x, treatment(treat) $GM_ENGINE outcome(y) weights(W) pairs(should_not_exist)
assert _rc!=0
capture frame should_not_exist: count
assert _rc!=0

* GenMatch-specific functionality.
matrix D = (1, 4)
genmatch x, treatment(treat) $GM_ENGINE optimizer(de) objective(qqmax.max) ///
    domains(D) integer popsize(4) generations(2) wait(2) workers(2) ///
    nboots(10) pairs(de_pairs) nolog
assert r(N_matched)==2
matrix par = r(par)
matrix val = r(value)
assert par[1,1]>=1 & par[1,1]<=4
assert par[1,1]==round(par[1,1])
assert val[1,1]>=0

generate double ow=2
gm_match x, treatment(treat) $GM_ENGINE obsweights(ow) weights(W) pairs(weighted_pairs)
assert abs(r(sum_pair_weight)-4)<1e-12
matrix weighted_balance = r(balance)
gm_balance x, treatment(treat) pairs(weighted_pairs)
matrix weighted_balance_again = r(balance)
mata: assert(max(abs(st_matrix("weighted_balance") :- st_matrix("weighted_balance_again"))) < 1e-10)

matrix R = (1,3,-1)
gm_match x, treatment(treat) $GM_ENGINE weights(W) restrict(R) pairs(restricted_pairs)
frame restricted_pairs: assert !(treated_obs==1 & control_obs==3)

clear
input double(x treat)
0 1
2 1
4 1
.1 0
2.1 0
4.1 0
end
gm_match x, treatment(treat) $GM_ENGINE weights(W) commonsupport pairs(support_pairs)
assert r(N_support_dropped)==2
assert r(N)==4

* The default KS score is the tie-aware exact one (R 4.4.1 ks.test: 1 of 20 paths per side).
clear
input double(x treat)
1 1
2 1
3 1
14 0
15 0
16 0
end
gm_match x, treatment(treat) $GM_ENGINE weights(W) noreplacement pairs(ks_pairs)
matrix ksb = r(balance)
assert abs(ksb[1,10]-.1) < 1e-12
gm_balance x, treatment(treat) pairs(ks_pairs)
matrix ksb = r(balance)
assert abs(ksb[1,10]-.1) < 1e-12
* Default starting weights move inside bounds that exclude one.
matrix D2 = (2,6)
genmatch x, treatment(treat) $GM_ENGINE domains(D2) popsize(4) generations(1) pairs(domain_pairs) nolog
matrix dpar = r(par)
assert dpar[1,1]>=2 & dpar[1,1]<=6

* Custom callback loading and the remaining optimizer control parser paths.
python:
import sys
from sfi import Macro
sys.path.insert(0, Macro.getGlobal("GM_ROOT") + "/examples")
end
genmatch x, treatment(treat) $GM_ENGINE fitfunction(custom_fitness:smd_loss) ///
    optimizer(random) popsize(4) generations(1) wait(2) nomemory ///
    workers(2) noloadbalance pairs(custom_pairs) nolog
assert r(evaluations)==8
matrix custom_value = r(value)
assert custom_value[1,1]>=0
genmatch x, treatment(treat) $GM_ENGINE lossfunction(custom_fitness:mean_pvalue) ///
    popsize(4) generations(1) wait(1) softlimit ksmethod(exact) ///
    mapfunction(builtins:map) pairs(custom_loss_pairs) nolog
assert r(converged)==1

* Debug run records, with an explicit test-owned path.
capture erase "$GM_ROOT/tests/stata_debug.json"
genmatch x, treatment(treat) $GM_ENGINE popsize(4) generations(1) wait(2) ///
    printlevel(3) projectpath("$GM_ROOT/tests/stata_debug.json") ///
    pairs(debug_pairs)
confirm file "$GM_ROOT/tests/stata_debug.json"

display as result "Stata integration smoke tests passed."
