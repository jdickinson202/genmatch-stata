"""Small reproducible comparison; not a general performance ranking."""
from pathlib import Path
import sys
import json
import time
import os
import shutil
import subprocess
import tempfile
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from gm_engine import MatchingProblem, Options, Matches, balance_table


def rgenoud_reference(x, tr, balance, seed, population, generations):
    """Run R Matching::GenMatch and return its exported solution.

    GenMatch does not expose rgenoud's objective-call count, so population and
    generation controls are recorded rather than claiming equal evaluations.
    """
    rscript = shutil.which("Rscript")
    if rscript is None:
        r_home = os.environ.get("R_HOME")
        candidates = ([Path(r_home) / "bin" / "Rscript.exe"] if r_home else [])
        candidates += sorted(Path("C:/Program Files/R").glob("R-*/bin/Rscript.exe"), reverse=True)
        rscript = next((str(path) for path in candidates if path.is_file()), None)
    if rscript is None:
        raise RuntimeError("Rscript was not found; install R with Matching and rgenoud")
    harness = Path(__file__).with_name("rgenoud_comparison.R")
    # Keep transient CSVs beside this script: locked-down Windows setups can
    # prohibit a subprocess from accessing the per-user system temp folder.
    with tempfile.TemporaryDirectory(prefix=".genmatch-rgenoud-", dir=Path(__file__).parent) as directory:
        directory = Path(directory)
        input_path, prefix = directory / "input.csv", directory / "result"
        values = np.c_[tr, x, balance]
        header = ",".join(["tr"] + [f"x_{j}" for j in range(x.shape[1])]
                          + [f"b_{j}" for j in range(balance.shape[1])])
        np.savetxt(input_path, values, delimiter=",", header=header, comments="")
        start = time.perf_counter()
        subprocess.run([rscript, str(harness), str(input_path), str(prefix),
                        str(seed), str(population), str(generations)],
                       check=True, capture_output=True, text=True)
        seconds = time.perf_counter() - start
        weights = np.loadtxt(str(prefix) + "_weights.csv", delimiter=",", skiprows=1)
        pairs = np.loadtxt(str(prefix) + "_pairs.csv", delimiter=",", skiprows=1)
        value = np.atleast_1d(np.loadtxt(str(prefix) + "_value.csv", delimiter=",", skiprows=1))
    pairs = np.atleast_2d(pairs)
    treated, control = pairs[:, 0].astype(int) - 1, pairs[:, 1].astype(int) - 1
    matches = Matches(treated, control, treated.copy(), pairs[:, 2],
                      np.full(len(pairs), np.nan), np.array([], dtype=int))
    options = Options(ks=True, population=population, generations=generations,
                      wait=100, seed=seed)
    diagnostics = balance_table(balance, tr, matches, options)
    return dict(optimizer="rgenoud", seed=seed, seconds=round(seconds, 4),
                evaluations=None, generations=generations,
                budget="R GenMatch pop.size/max.generations; evaluation count unavailable",
                rgenoud_value=value.tolist(), max_abs_smd=float(np.max(np.abs(diagnostics[:, 5]))),
                matched=matches.n_anchors, weights=np.atleast_1d(weights).tolist())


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
        r_row = rgenoud_reference(x, tr, b, seed, 16, 10)
        r_row["starting_worst_score"] = float(baseline[0])
        r_row["final_worst_score"] = float(r_row["rgenoud_value"][0])
        runs.append(r_row)
    report = dict(dataset_seed=20261004, n=100, k=3, balance_columns=5,
                  n_treated=int(tr.sum()), population=16, generations=10,
                  max_candidate_requests_per_native_run=176, runs=runs,
                  note="The three native methods have equal population/generation caps; distinct evaluation counts differ because of caching. R GenMatch uses the same pop.size and max.generations values but its rgenoud call count is not exposed, so this is not an equal-evaluation comparison. Three seeds on one simulated dataset; no general winner is implied.")
    path = Path(__file__).resolve().parents[2]/"examples"/"optimizer_comparison.json"
    path.write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
    for row in runs:
        display = dict(row)
        display["evaluations"] = "R" if row["evaluations"] is None else str(row["evaluations"])
        print("{optimizer:8s} seed={seed:5d} pmin={final_worst_score:.5f} maxSMD={max_abs_smd:.5f} evals={evaluations:>3s} seconds={seconds:.3f}".format(**display))


if __name__ == "__main__": main()
