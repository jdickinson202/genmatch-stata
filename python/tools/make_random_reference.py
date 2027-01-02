"""Regenerate r_fixtures/random_designs.json.gz. Needs Rscript, Matching, jsonlite.

Usage: python tests/make_random_reference.py [path/to/Rscript]
"""
from pathlib import Path
import gzip
import json
import subprocess
import sys
import tempfile
import numpy as np

HERE = Path(__file__).resolve().parents[2]/"tests"
CASES = 240


def designs():
    rng = np.random.default_rng(20261231)
    for number in range(CASES):
        n, k = int(rng.integers(16, 200)), int(rng.integers(1, 5))
        tr = (rng.random(n) < rng.uniform(.25, .6)).astype(int)
        tr[:4] = [0, 0, 1, 1]
        columns = []
        for _ in range(k):
            kind = rng.integers(4)
            column = (rng.normal(size=n) * 10.0**rng.integers(-1, 5) if kind == 0
                      else rng.integers(0, 8, n).astype(float) if kind == 1
                      else (rng.random(n) < .4).astype(float) if kind == 2
                      else np.exp(rng.normal(size=n)) + tr*.5)
            columns.append(column if column.std() else rng.normal(size=n))
        w = np.round(rng.uniform(1, 1000, k), 3)
        if k > 1 and rng.random() < .2:
            w[rng.integers(k)] = 0
        case = dict(id=number, x=np.round(np.column_stack(columns), 4).tolist(), tr=tr.tolist(),
                    w=w.tolist(), estimand=["ATT", "ATC", "ATE"][rng.integers(3)],
                    m=int(rng.integers(1, 4)), replace=True,
                    weights=None, caliper=None, exact=None, restrict=None)
        mode = number % 6
        if mode in (1, 5):
            case["weights"] = np.round(rng.uniform(.3, 3, n), 3).tolist()
        if mode in (2, 5):
            case["caliper"] = np.round(rng.uniform(.1, 1.2, k), 3).tolist()
        if mode == 3:
            case["exact"] = (rng.random(k) < .6).tolist()
        if mode == 4:
            t, c = np.flatnonzero(tr == 1), np.flatnonzero(tr == 0)
            case["restrict"] = [[int(rng.choice(t))+1, int(rng.choice(c))+1,
                                 [-1., 0., 2.][rng.integers(3)]] for _ in range(6)]
        if number % 12 == 8:
            case.update(replace=False, m=1, x=np.round(rng.normal(size=(n, k)), 4).tolist())
        yield case


def main():
    rscript = sys.argv[1] if len(sys.argv) > 1 else "Rscript"
    with tempfile.TemporaryDirectory() as folder:
        source, target = Path(folder)/"cases.json", Path(folder)/"r.json"
        source.write_text(json.dumps(list(designs())))
        subprocess.run([rscript, str(HERE/"random_reference_R.R"), str(source), str(target)], check=True)
        cases = {c["id"]: c for c in json.loads(source.read_text())}
        kept = [dict(cases[r["id"]], expected=r) for r in json.loads(target.read_text())]
    with open(HERE/"r_fixtures/random_designs.json.gz", "wb") as raw:
        with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as out:
            out.write(json.dumps(kept, separators=(",", ":")).encode())
    print("kept", len(kept), "of", CASES, "designs")


if __name__ == "__main__":
    main()
