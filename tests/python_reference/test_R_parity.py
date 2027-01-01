"""Compare deterministic matches and fitness with executed R 4.10-15 fixtures."""
import dataclasses
from pathlib import Path
import sys
import unittest
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gm_engine import MatchingProblem, Options

FIXTURES = Path(__file__).resolve().parents[1]/"r_fixtures"


def scores(case):
    return np.atleast_1d(np.loadtxt(FIXTURES/(case+"_fitness.csv"), delimiter=",", skiprows=1))


class RParity(unittest.TestCase):
    def test_matches_and_t_fitness(self):
        for case in ("att", "atc", "ate", "weighted", "restrict", "caliper", "noreplacement"):
            opts = Options(ks=False, estimand={"atc":"ATC", "ate":"ATE"}.get(case,"ATT"),
                           replacement=case != "noreplacement")
            p = MatchingProblem([0,10,1,2,9], [1,1,0,0,0], options=opts,
                                observation_weights=[2,3,.5,1.5,2] if case == "weighted" else None,
                                restrict=[[1,5,0]] if case == "restrict" else None,
                                caliper=.5 if case == "caliper" else None)
            m, _, f = p.evaluate([1])
            actual = np.c_[m.treated+1,m.control+1,m.weight]
            expected = np.loadtxt(FIXTURES/(case+"_pairs.csv"),delimiter=",",skiprows=1)
            np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-12, err_msg=case)
            np.testing.assert_allclose(f, scores(case), rtol=1e-12, atol=1e-12, err_msg=case)

    def test_genmatch_fixed_domain_and_qq_objectives(self):
        x = np.array([[0,0],[10,10],[0,6],[6,0],[10,4],[4,10]])
        tr = [1,1,0,0,0,0]
        p = MatchingProblem(x,tr,options=Options(ks=False))
        np.testing.assert_allclose(p.evaluate([1,1])[2],scores("genmatch_fixed"),rtol=1e-12,atol=1e-12)
        for objective in ("qqmean.mean", "qqmean.max", "qqmedian.median", "qqmedian.max", "qqmax.mean", "qqmax.max"):
            p = MatchingProblem(x,tr,options=Options(objective=objective))
            np.testing.assert_allclose(-p.evaluate([1,1])[2], scores(objective),rtol=1e-12,atol=1e-12,err_msg=objective)

    def test_multivariate_exact_matching_and_fitness(self):
        x = np.array([[0,0],[0,10],[0,1],[0,9],[1,0],[1,10]])
        p = MatchingProblem(x, [1,1,0,0,0,0], options=Options(ks=False),
                            exact=[True,False])
        m, _, f = p.evaluate([1,1])
        actual = np.c_[m.treated+1,m.control+1,m.weight]
        expected = np.loadtxt(FIXTURES / "exact_pairs.csv", delimiter=",", skiprows=1)
        np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-12)
        np.testing.assert_allclose(f, scores("exact"), rtol=1e-12, atol=1e-12)


if __name__ == "__main__": unittest.main()
