"""Save the Python engine's answers for GP candidates and NSGA-II sorting.

Writes one number per line; tests/search_reference.do reads the same order.
Trees are prefix codes: 1..k covariates, 0 the constant, -1..-9 operations.
"""
from pathlib import Path
import sys
import numpy as np
from genmatch.engine import MatchingProblem, Options
from genmatch.gp import GeneticProgram, Individual, UNARY, BINARY, nodes
from genmatch.nsga2 import ranks_and_crowding, survivors, measure, pareto, choose, Design

CODES = {name: -i-1 for i, name in enumerate(UNARY + BINARY)}


def prefix(tree):
    if tree[0] == "x":
        return [tree[1]+1]
    if tree[0] == "one":
        return [0]
    return [CODES[tree[0]]] + [c for child in tree[1:] for c in prefix(child)]


def gp_case(rng, case):
    n, k = int(rng.integers(24, 60)), int(rng.integers(2, 4))
    x = rng.normal(size=(n, k)) * [1, 50, 1e-3][:k]
    tr = np.r_[np.ones(n//3), np.zeros(n-n//3)]
    est, obj = case % 3, (case//3) % 3
    replace, has_ow, has_cal = case % 4 != 3, case % 5 == 4, case % 6 == 5
    if not replace:
        est = 0
        has_ow = False
    m = 2 if case % 7 == 6 and replace else 1
    ow = np.round(rng.uniform(.5, 2, n), 3) if has_ow else np.ones(n)
    cal = np.full(k, .8)
    opt = Options(optimizer="gp", objective=("smd", "pvals", "qqmax.max")[obj], m=m,
                  estimand=("ATT", "ATC", "ATE")[est], replacement=bool(replace), gp_penalty=.01)
    b = np.column_stack((x, x[:, 0]*x[:, 1]))
    gp = GeneticProgram(MatchingProblem(x, tr, b, opt, caliper=cal if has_cal else None,
                                        observation_weights=ow))
    trees = tuple(gp.random_tree(rng, 3) for _ in range(2))
    w = np.round(rng.uniform(0, 100, k+2), 4)
    if case % 8 == 7:
        w[k] = 0
    person = Individual(w, trees)
    design, score = gp.problem_for(person), gp.score(person)
    yield from (1, n, k, est, obj, m, int(replace), int(has_ow), int(has_cal))
    yield from np.column_stack((x, tr, ow)).ravel()
    yield from w
    for tree in trees:
        codes = prefix(tree)
        yield from (len(codes), *codes)
    yield from (gp.scaling.ravel())
    if design is None:
        yield from (-1, 1, -1)
        return
    yield from (design[3].shape[1], *design[3].ravel())
    yield from (len(score), *score)


def nsga_case(rng, case):
    n = int(rng.integers(3, 25))
    v = np.round(rng.random((n, 3)), 1 if case % 2 else 6)
    if case % 3 == 0:
        v[rng.integers(n)] = np.inf
    if case % 5 == 0:
        v[:, 2] = .5
    size = int(rng.integers(1, n+1))
    rank, crowd = ranks_and_crowding(v)
    designs = [Design(np.array([i+1.]), row, 0) for i, row in enumerate(v)]
    keep = float(rng.choice([.3, .8, 1.]))
    yield from (2, n, size, keep, *v.ravel(), *rank, *crowd)
    yield from (i+1 for i in survivors(v, size))
    front = [d.weights[0] for d in pareto(designs)]
    yield from (len(front), *front, choose(designs, keep).weights[0])


def measure_case(rng, case):
    n, k = 40, 3
    x = rng.normal(size=(n, k))
    tr = np.r_[np.ones(15), np.zeros(25)]
    p = MatchingProblem(x, tr, None, Options(objective="smd", ks=False, replacement=False),
                        caliper=.5+.1*case)
    w = np.round(rng.uniform(0, 10, k), 3)
    matches, balance, _ = p.evaluate(w)
    d = measure(p, w, matches, balance)
    yield from (3, n, k, .5+.1*case, *np.column_stack((x, tr)).ravel(), *w, *d.objectives, d.matched)


def main(target):
    rng = np.random.default_rng(20270101)
    with open(target, "w", newline="\n") as out:
        for maker, count in ((gp_case, 120), (nsga_case, 60), (measure_case, 10)):
            for case in range(count):
                for v in maker(rng, case):
                    out.write(("." if np.isinf(v) else repr(float(v))) + "\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
