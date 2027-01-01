"""Equal-budget exploratory experiment: 15 simulated datasets, four searches.

NSGA-II remains a prototype; it is not wired into genmatch's optimizer option.
"""
from pathlib import Path
import sys,json,time,csv
import dataclasses
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from gm_engine import MatchingProblem,Options
from gm_nsga2 import measure,pareto,choose,nsga2,hypervolume,dominates


class TrackedProblem(MatchingProblem):
    def __init__(self,*args,**kwargs):
        super().__init__(*args,**kwargs)
        self.records=[]
    def evaluate(self,w):
        result=super().evaluate(w)
        self.records.append(measure(self,w,result[0],result[1]))
        return result


def scenario(kind,seed):
    rng=np.random.default_rng(seed)
    x=rng.normal(size=(96,3))
    tr=np.r_[np.ones(48),np.zeros(48)]
    shift={"replacement":.35,"constrained":.6,"poor_overlap":1.0}[kind]
    x[:48,0]+=shift
    x[:,2]+=.4*x[:,0]
    b=np.c_[x,x[:,0]**2,x[:,0]*x[:,1]]
    return x,tr,b


def main():
    rows=[]
    for kind in ("replacement","constrained","poor_overlap"):
        for data_seed in (701,702,703,704,705):
            x,tr,b=scenario(kind,data_seed)
            caliper=None if kind=="replacement" else (1.0 if kind=="constrained" else .8)
            for algorithm in ("genetic","de","random","nsga2"):
                opt=Options(optimizer=algorithm if algorithm!="nsga2" else "genetic",
                            objective="smd",ks=False,population=16,generations=9,
                            wait=100,seed=data_seed+1000,memory=False,max_weight=10,
                            replacement=kind=="replacement")
                p=TrackedProblem(x,tr,b,opt,caliper=caliper)
                begin=time.perf_counter()
                if algorithm=="nsga2":
                    result=nsga2(p,min_retention=.8)
                    native=result.selected
                else:
                    result=p.optimize()
                    native=measure(p,result.weights,result.matches,result.balance)
                seconds=time.perf_counter()-begin
                assert result.evaluations==160 and len(p.records)==160
                front=pareto(p.records)
                selected=choose(front,.8)
                for d in front:
                    assert not any(dominates(v.objectives,d.objectives) for v in p.records)
                def metrics(d):
                    return dict(max_smd=float(d.objectives[0]),retention=float(1-d.objectives[1]),
                                rms_gap=float(d.objectives[2]),matched=d.matched,
                                target_met=bool(1-d.objectives[1]>=.8-1e-12),weights=d.weights.tolist())
                row=dict(scenario=kind,data_seed=data_seed,optimizer=algorithm,
                         evaluations=result.evaluations,seconds=round(seconds,4),front_size=len(front),
                         hypervolume=hypervolume([d.objectives for d in front]),
                         selected=metrics(selected),native_selected=metrics(native),
                         frontier=[metrics(d) for d in front])
                rows.append(row)
                print(f"{kind:12s} data={data_seed} {algorithm:7s} HV={row['hypervolume']:.4f} "
                      f"SMD={selected.objectives[0]:.3f} retention={1-selected.objectives[1]:.3f} "
                      f"front={len(front):2d} evals=160",flush=True)
    summary=[]
    for kind in ("replacement","constrained","poor_overlap"):
        for algorithm in ("genetic","de","random","nsga2"):
            rs=[r for r in rows if r['scenario']==kind and r['optimizer']==algorithm]
            summary.append(dict(scenario=kind,optimizer=algorithm,runs=len(rs),
                mean_hypervolume=float(np.mean([r['hypervolume'] for r in rs])),
                mean_selected_max_smd=float(np.mean([r['selected']['max_smd'] for r in rs])),
                mean_retention=float(np.mean([r['selected']['retention'] for r in rs])),
                mean_front_size=float(np.mean([r['front_size'] for r in rs])),
                targets_met=sum(r['selected']['target_met'] for r in rs),
                mean_seconds=float(np.mean([r['seconds'] for r in rs]))))
    report=dict(n=96,treated=48,control=48,balance_columns=5,population=16,generations=9,
                evaluations_per_run=160,datasets=15,runs=60,min_retention=.8,
                hypervolume_reference=[2,1,3],summary=summary,runs_detail=rows,
                selection_rule="On each algorithm's discovered front: minimum worst absolute SMD among designs retaining at least 80%; tie-break RMS gap then retention. If none meets 80%, maximize retention first.",
                note="Exploratory simulations, five independently generated datasets per scenario and one paired algorithm seed per dataset. Same candidate evaluation counts with caching and early stopping disabled. Hypervolume uses a fixed reference box and all evaluated designs for EVERY algorithm; this is not validation of causal estimation, global optimality, or a general optimizer ranking.")
    target=Path(__file__).resolve().parents[2]/'examples'/'nsga2_experiment.json'
    target.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    with target.with_suffix('.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(summary[0]));writer.writeheader();writer.writerows(summary)
    print(json.dumps(summary,indent=2),flush=True)

if __name__=="__main__": main()
