"""Random designs against bundled output from R's own matching and balance code."""
import gzip
import json
from pathlib import Path
import sys
import unittest
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gm_engine import MatchingProblem, Options, balance_table, fitness

FIXTURE = Path(__file__).resolve().parents[1]/"r_fixtures/random_designs.json.gz"
QQ = ("qqmean.mean", "qqmean.max", "qqmedian.median", "qqmedian.max", "qqmax.mean", "qqmax.max")


class RandomRParity(unittest.TestCase):
    def test_matches_and_scores(self):
        scored = small = 0
        for case in json.loads(gzip.decompress(FIXTURE.read_bytes())):
            with self.subTest(design=case["id"]):
                x, expected = np.array(case["x"]), case["expected"]
                p = MatchingProblem(x, case["tr"], exact=case["exact"], caliper=case["caliper"],
                                    observation_weights=case["weights"], restrict=case["restrict"],
                                    options=Options(estimand=case["estimand"], m=case["m"],
                                                    replacement=case["replace"]))
                m = p.match(case["w"])
                actual = np.c_[m.treated+1, m.control+1, m.weight]
                reference = np.array(expected["matches"], dtype=float).reshape(-1, 3)
                self.assertEqual(actual.shape, reference.shape)
                def ordered(a):
                    return a[np.lexsort((np.round(a[:, 2], 9), a[:, 1], a[:, 0]))]
                np.testing.assert_allclose(ordered(actual), ordered(reference), rtol=0, atol=1e-9)
                if "scores" not in expected or m.n_anchors < 2:
                    continue
                scored += 1
                small += len(m.weight) < 100
                balance = balance_table(x, p.tr, m, p.options, p.observation_weights)
                k = x.shape[1]
                t, ks = np.array(expected["scores"][:k]), np.array(expected["scores"][k:])
                np.testing.assert_allclose(balance[:, 7], t, rtol=0, atol=1e-9)
                many = np.array([len(np.unique(column)) > 2 for column in x.T])
                np.testing.assert_allclose(balance[many, 9], ks[many], rtol=0,
                                           atol=1e-9 if len(m.weight) < 100 else 5e-5)
                for objective, value in zip(QQ, expected["qq"]):
                    score = -fitness(balance, x, Options(objective=objective), m)[0]
                    self.assertAlmostEqual(score, value, places=9, msg=objective)
        # Guard against a fixture that silently stops exercising either KS branch.
        self.assertGreater(small, 80)
        self.assertGreater(scored-small, 40)


if __name__ == "__main__":
    unittest.main()
