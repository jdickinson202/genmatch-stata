"""Flatten r_fixtures/random_designs.json.gz to one number per line for Mata.

Writes ../reference_values/random_designs.txt; r_parity.do reads the same order.
"""
import gzip
import json
from pathlib import Path
import sys


def stream(case):
    e, x = case["expected"], case["x"]
    n, k = len(x), len(x[0])
    ow, cal, exact, restrict = (case[key] for key in ("weights", "caliper", "exact", "restrict"))
    scores, qq = e.get("scores", []), e.get("qq", [])
    matches = [v for row in e["matches"] for v in row]
    yield from (case["id"], n, k, ["ATT", "ATC", "ATE"].index(case["estimand"]), case["m"],
                int(case["replace"]), int(ow is not None), int(cal is not None),
                len(restrict or []), len(matches) // 3, len(scores), len(qq))
    for row in x:
        yield from row
    yield from case["tr"]
    yield from map(int, exact or [0]*k)
    yield from case["w"]
    yield from ow or []
    yield from cal or []
    for row in restrict or []:
        yield from row
    yield from matches
    yield from ("." if v is None else v for v in scores)
    yield from qq


def main(fixture, target):
    with open(target, "w") as out:
        for case in json.loads(gzip.decompress(fixture.read_bytes())):
            for value in stream(case):
                out.write(f"{value}\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]), sys.argv[2])
