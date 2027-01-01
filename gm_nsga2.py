"""NSGA-II weight-search prototype, not a genmatch Stata command backend.

GPL-3.0-only. Minimizes worst absolute SMD, dropped focal fraction, and
RMS covariate gap on a fixed standardized ORIGINAL-covariate scale. Outcomes
never enter the search. Reference: Deb et al. (2002), doi:10.1109/4235.996017.
"""
from dataclasses import dataclass
import numpy as np


def dominates(a,b):
    a,b=np.asarray(a),np.asarray(b)
    return bool(np.all(a<=b) and np.any(a<b))


def fronts(values):
    """Fast nondominated sorting; all objective components are minimized."""
    v=np.asarray(values,float)
    if v.ndim!=2 or np.isnan(v).any():
        raise ValueError("objectives must be a matrix without NaN")
    domination=np.all(v[:,None,:]<=v[None,:,:],axis=2) & np.any(v[:,None,:]<v[None,:,:],axis=2)
    counts=domination.sum(axis=0)
    current=list(np.flatnonzero(counts==0))
    result=[]
    while current:
        result.append(current)
        following=[]
        for i in current:
            for j in np.flatnonzero(domination[i]):
                counts[j]-=1
                if counts[j]==0: following.append(int(j))
        current=sorted(following)
    return result


def crowding(values):
    v=np.asarray(values,float)
    distances=np.zeros(len(v))
    if len(v)<=2:
        return np.full(len(v),np.inf)
    for j in range(v.shape[1]):
        order=np.argsort(v[:,j],kind="stable")
        span=v[order[-1],j]-v[order[0],j] if np.isfinite(v[:,j]).all() else 0
        if span<=0: continue
        distances[order[[0,-1]]]=np.inf
        distances[order[1:-1]]+=(v[order[2:],j]-v[order[:-2],j])/span
    return distances


def ranks_and_crowding(values):
    rank=np.empty(len(values),int)
    distance=np.zeros(len(values))
    for level,front in enumerate(fronts(values)):
        rank[front]=level
        distance[front]=crowding(np.asarray(values)[front])
    return rank,distance


def survivors(values,size):
    selected=[]
    for front in fronts(values):
        if len(selected)+len(front)<=size:
            selected.extend(front)
        else:
            distance=crowding(np.asarray(values)[front])
            ordered=sorted(range(len(front)),key=lambda i:(-distance[i],front[i]))
            selected.extend(front[i] for i in ordered[:size-len(selected)])
            break
    return selected


@dataclass
class Design:
    weights: np.ndarray
    objectives: np.ndarray  # worst |SMD|, dropped fraction, fixed-scale RMS gap
    matched: int


def measure(problem,weights,matches,balance):
    if balance is None:
        return Design(np.asarray(weights).copy(),np.full(3,np.inf),matches.n_anchors)
    rms=np.sqrt(np.average(np.mean((problem.z[matches.treated]-problem.z[matches.control])**2,axis=1),
                           weights=matches.weight))
    values=np.array([np.max(np.abs(balance[:,5])),1-matches.n_anchors/len(problem.anchors),rms])
    return Design(np.asarray(weights).copy(),values,matches.n_anchors)


def pareto(designs):
    """All discovered finite nondominated metric points, deduplicated exactly."""
    unique={}
    for d in designs:
        if np.isfinite(d.objectives).all(): unique.setdefault(tuple(d.objectives),d)
    items=list(unique.values())
    if not items: return []
    first=fronts([d.objectives for d in items])[0]
    return sorted((items[i] for i in first),key=lambda d:tuple(d.objectives))


def choose(designs,min_retention=.8):
    if not 0<=min_retention<=1:
        raise ValueError("minimum retention must be between zero and one")
    front=pareto(designs)
    if not front: raise ValueError("no finite feasible matching design found")
    eligible=[d for d in front if 1-d.objectives[1]>=min_retention-1e-12]
    if eligible:
        return min(eligible,key=lambda d:(d.objectives[0],d.objectives[2],d.objectives[1]))
    return min(front,key=lambda d:(d.objectives[1],d.objectives[0],d.objectives[2]))


@dataclass
class Search:
    selected: Design
    frontier: list
    designs: list
    evaluations: int


def nsga2(problem,starting=None,min_retention=.8):
    """Serial, fixed population/generation budget; every request is evaluated.

    Elitist parent/offspring union, rank/crowding binary tournaments, SBX
    crossover (eta=15), bounded polynomial mutation (eta=20). No early stopping
    or fitness cache, so budgets are directly comparable in the experiment.
    """
    opt=problem.options
    if opt.objective != "smd":
        raise ValueError("this NSGA-II prototype requires objective(smd)")
    rng=np.random.default_rng(opt.seed)
    low,high=problem.domains.T.copy()
    if opt.integer: low,high=np.ceil(low),np.floor(high)
    k=len(low)
    start=problem.starting_weights(low,high) if starting is None else np.asarray(starting,float)
    if (start.shape!=(k,) or not np.isfinite(start).all() or (start<low).any()
            or (start>high).any() or not (start>0).any()):
        raise ValueError("starting weights must be within the bounds and not all zero")
    if opt.integer and not np.array_equal(start,np.round(start)):
        raise ValueError("integer search requires integer starting weights")
    if not 0<=min_retention<=1:
        raise ValueError("minimum retention must be between zero and one")
    def repair(w):
        w=np.clip(w,low,high)
        if opt.integer: w=np.round(w)
        if not (w>0).any():
            j=int(rng.choice(np.flatnonzero(high>0)))
            w[j]=high[j]
        return w
    designs=[]
    def evaluate(w):
        matches,balance,_=problem.evaluate(w)
        d=measure(problem,w,matches,balance)
        designs.append(d)
        return d.objectives
    pop=np.array([repair(rng.uniform(low,high)) for _ in range(opt.population)])
    pop[0]=start
    values=np.array([evaluate(w) for w in pop])
    for generation in range(opt.generations):
        rank,distance=ranks_and_crowding(values)
        def parent():
            a,b=rng.choice(len(pop),2,replace=False)
            if rank[a]!=rank[b]: return pop[a if rank[a]<rank[b] else b]
            if distance[a]!=distance[b]: return pop[a if distance[a]>distance[b] else b]
            return pop[a if rng.random()<.5 else b]
        children=[]
        while len(children)<opt.population:
            a,b=parent(),parent()
            u=rng.random(k)
            beta=np.where(u<=.5,(2*u)**(1/16),(1/(2*(1-u)))**(1/16))
            for sign in (1,-1):
                child=repair(.5*((a+b)+sign*beta*(a-b)))
                for j in range(k):
                    width=high[j]-low[j]
                    if width==0 or rng.random()>=opt.mutation: continue
                    delta1=(child[j]-low[j])/width
                    delta2=(high[j]-child[j])/width
                    u=rng.random()
                    if u<=.5:
                        value=2*u+(1-2*u)*(1-delta1)**21
                        change=value**(1/21)-1
                    else:
                        value=2*(1-u)+2*(u-.5)*(1-delta2)**21
                        change=1-value**(1/21)
                    child[j]+=change*width
                children.append(repair(child))
                if len(children)==opt.population: break
        children=np.asarray(children)
        child_values=np.array([evaluate(w) for w in children])
        combined=np.concatenate((pop,children))
        all_values=np.concatenate((values,child_values))
        keep=survivors(all_values,opt.population)
        pop,values=combined[keep],all_values[keep]
    frontier=pareto(designs)
    return Search(choose(frontier,min_retention),frontier,designs,len(designs))


def hypervolume(values,reference=(2.,1.,3.)):
    """Exact 3-D minimization hypervolume, normalized by reference box volume.

    Nonnegative objectives only; points outside the fixed reference box do
    not contribute. Reference is deliberately common across all test runs.
    """
    v=np.asarray(values,float).reshape(-1,3)
    ref=np.asarray(reference,float)
    if ref.shape!=(3,) or not np.isfinite(ref).all() or (ref<=0).any():
        raise ValueError("reference must have three finite positive components")
    if (v<0).any() or np.isnan(v).any(): raise ValueError("objectives must be nonnegative and not NaN")
    v=v[np.all(v<ref,axis=1)]
    if not len(v): return 0.
    xs=sorted(set(v[:,0]))+[ref[0]]
    total=0.
    for left,right in zip(xs[:-1],xs[1:]):
        yz=v[v[:,0]<=left,1:]
        ys=sorted(set(yz[:,0]))+[ref[1]]
        area=0.
        for bottom,top in zip(ys[:-1],ys[1:]):
            area+=(top-bottom)*(ref[2]-np.min(yz[yz[:,0]<=bottom,1]))
        total+=(right-left)*area
    return float(total/np.prod(ref))
