"""Reproducible engine demo, runnable without Stata. Writes example outputs."""
from pathlib import Path
import sys
import csv
import json
import time
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
from gm_engine import MatchingProblem, Options, BALANCE_COLUMNS, effect

def main():
    rng=np.random.default_rng(2026)
    n=240
    x1=rng.normal(size=n)
    x2=rng.normal(size=n)+.4*x1
    x3=(rng.random(n)<.4).astype(float)
    prob=1/(1+np.exp(-(.6*x1-.3*x2+.3*x3)))
    tr=(rng.random(n)<prob).astype(int)
    y=2*tr+x1+.5*x2+rng.normal(size=n)
    x=np.column_stack((x1,x2,x3))
    b=np.column_stack((x,x1**2,x1*x2))
    p=MatchingProblem(x,tr,b,Options(population=24,generations=10,wait=3,seed=2026))
    _,baseline,basefitness=p.evaluate(np.ones(3))
    started=time.perf_counter()
    r=p.optimize()
    elapsed=time.perf_counter()-started
    assert tuple(r.fitness)>=tuple(basefitness)
    assert r.matches.n_anchors==int(tr.sum())
    assert abs(r.matches.weight.sum()-tr.sum())<1e-9
    assert (tr[r.matches.treated]==1).all()
    assert (tr[r.matches.control]==0).all()
    out=Path(__file__).resolve().parents[2]/'examples'
    names=["x1","x2","x3","x1sq","x1x2"]
    with (out/'simulated_balance.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['variable']+list(BALANCE_COLUMNS))
        for name,row in zip(names,r.balance): writer.writerow([name]+row.tolist())
    summary=dict(seed=2026,n=n,n_treated=int(tr.sum()),n_control=int(n-tr.sum()),
                 population=24,generations_limit=10,wait=3,
                 actual_generations=r.generations,evaluations=r.evaluations,
                 elapsed_seconds=round(elapsed,3),
                 starting_worst_balance_score=float(basefitness[0]),
                 optimized_worst_balance_score=float(r.fitness[0]),
                 weights=r.weights.tolist(),true_treatment_coefficient=2,
                 simulated_att=effect(y,r.matches),
                 n_matched=r.matches.n_anchors,n_pairs=len(r.matches.weight),
                 note='Simulated data only; separate Python RNG from the Stata demo. No standard errors.')
    (out/'simulated_results.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))

if __name__=='__main__': main()
