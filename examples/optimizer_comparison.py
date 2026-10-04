"""Small reproducible comparison; not a general performance ranking."""
from pathlib import Path
import sys
import json
import time
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gm_engine import MatchingProblem, Options


def main():
    rng = np.random.default_rng(20261004)
    x = rng.normal(size=(100, 3))
    tr = (rng.random(100) < 1/(1+np.exp(-(.8*x[:, 0]-.4*x[:, 1])))).astype(int)
    b = np.c_[x, x[:, 0]**2, x[:, 0]*x[:, 1]]
    runs = []
    for seed in (42, 2026, 12345):
        for optimizer in ("genetic", "de", "random"):
            p = MatchingProblem(x, tr, b, Options(optimizer=optimizer, population=16,
                                generations=10, wait=100, seed=seed))
            _, _, baseline = p.evaluate([1, 1, 1])
            begin = time.perf_counter()
            result = p.optimize()
            runs.append(dict(optimizer=optimizer, seed=seed,
                             seconds=round(time.perf_counter()-begin, 4),
                             evaluations=result.evaluations, generations=result.generations,
                             starting_worst_score=float(baseline[0]),
                             final_worst_score=float(result.fitness[0]),
                             max_abs_smd=float(np.max(np.abs(result.balance[:, 5]))),
                             matched=result.matches.n_anchors,
                             weights=result.weights.tolist()))
            assert tuple(result.fitness) >= tuple(baseline)
    report = dict(dataset_seed=20261004, n=100, k=3, balance_columns=5,
                  n_treated=int(tr.sum()), population=16, generations=10,
                  max_candidate_requests_per_run=176, runs=runs,
                  note="Equal population/generation caps, different distinct evaluation counts because of caching. Three seeds on one simulated dataset; no general winner or R search equivalence implied.")
    path = Path(__file__).with_name("optimizer_comparison.json")
    path.write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
    for row in runs:
        print("{optimizer:8s} seed={seed:5d} pmin={final_worst_score:.5f} maxSMD={max_abs_smd:.5f} evals={evaluations:3d} seconds={seconds:.3f}".format(**row))


if __name__ == "__main__": main()
