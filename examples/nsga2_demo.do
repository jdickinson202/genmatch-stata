* NSGA-II prototype demonstration; this is not optimizer(nsga2).
* Run from the source workspace, where gm_nsga2.py is available on adopath.
* Requires Python, NumPy, SciPy, and the installed genmatch commands.
* Frame names must be unused; original data stay in their own frames.
version 16.0
set more off
findfile gm_nsga2.py
local nsga_module "`r(fn)'"
frame create nsga_data
frame change nsga_data
set seed 20261004
set obs 96
generate byte training = _n <= 48
generate double age = 40 + 10*rnormal() + 4*training
generate double earnings_before = 10 + .2*age + 3*rnormal()
generate byte college = runiform() < .4
generate double age_squared = age^2
generate double age_earnings = age*earnings_before
generate double earnings_after = earnings_before + 2*training + 3*rnormal()
frame create nsga_front

python:
from pathlib import Path
import sys
from sfi import Data, Frame, Macro, Matrix
sys.path.insert(0,str(Path(Macro.getLocal("nsga_module")).parent))
import numpy as np
from gm_engine import MatchingProblem, Options
from gm_nsga2 import nsga2
names = ["age","earnings_before","college","age_squared","age_earnings"]
b = np.asarray(Data.get(var=names),float)
x = b[:,:3]
t = np.asarray(Data.get(var=["training"]),float).ravel()
options = Options(objective="smd",ks=False,replacement=False,
                  population=16,generations=9,wait=100,seed=42,
                  memory=False,max_weight=10)
problem = MatchingProblem(x,t,b,options,exact=[False,False,True],caliper=1)
search = nsga2(problem,min_retention=.8)
front = Frame.connect("nsga_front")
cols = ["design","retention","max_smd","rms_gap","matched",
        "w_age","w_earnings","w_college"]
for name in cols: front.addVarDouble(name)
front.setObsTotal(len(search.frontier))
rows = [[i+1,1-d.objectives[1],d.objectives[0],d.objectives[2],d.matched,*d.weights]
        for i,d in enumerate(search.frontier)]
front.store(var=cols,obs=None,val=rows)
chosen = next(i+1 for i,d in enumerate(search.frontier) if d is search.selected)
Macro.setLocal("nsga_choice",str(chosen))
Matrix.store("NSGAW",np.diag(search.selected.weights).tolist())
Matrix.store("NSGATARGET",[[search.selected.objectives[0],
                          1-search.selected.objectives[1],
                          search.selected.objectives[2],search.selected.matched]])
print("NSGA-II evaluated",search.evaluations,"candidates; chose design",chosen)
print("Rule: minimize worst SMD while retaining at least 80%; otherwise maximize retention.")
end

frame nsga_front: list, noobs
frame nsga_front: list if design == `nsga_choice', noobs

* Make the selected matches through the actual Stata wrapper.
* Exact college status and calipers agree with the prototype search above.
gm_match age earnings_before college, treatment(training) weights(NSGAW) ///
    balance(age earnings_before college age_squared age_earnings) ///
    noreplacement exact(college) caliper(1) seed(42) ///
    outcome(earnings_after) pairs(nsga_pairs)
scalar chosen_n = r(N_matched)
scalar chosen_att = r(effect)
matrix chosen_balance = r(balance)
scalar checked_smd = 0
forvalues j = 1/5 {
    scalar checked_smd = max(checked_smd,abs(chosen_balance[`j',6]))
}
assert abs(checked_smd - NSGATARGET[1,1]) < 1e-10
assert chosen_n == NSGATARGET[1,4]
display "Matched ATT, thousands of dollars: " chosen_att
matrix list chosen_balance, format(%9.3f)
frame change default
