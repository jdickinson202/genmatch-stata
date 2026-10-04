"""GenMatch-specific features: independent analytic and adapter checks."""
import dataclasses
import pickle
from pathlib import Path
import sys
import uuid
import unittest
import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gm_engine import MatchingProblem, Options, fitness
from gm_diagnostics import qqstats, common_support_mask
import test_stata_adapter


def custom_fit(rr, b):
    return np.mean(np.abs(b[rr[:, 0].astype(int)-1]-b[rr[:, 1].astype(int)-1]))


def custom_loss(scores):
    return np.mean(scores)


class GenMatchFeatures(unittest.TestCase):
    def setUp(self):
        self.x = np.array([[0, 0], [10, 10], [0, 6], [6, 0], [10, 4], [4, 10]], dtype=float)
        self.tr = np.array([1, 1, 0, 0, 0, 0])

    def problem(self, **kwargs):
        return MatchingProblem(self.x, self.tr, options=Options(population=8, generations=4, wait=3, **kwargs))

    def test_weighted_neighbor_mass_and_pair_weights(self):
        # The closest control has mass .5: M=1 requires the next control too.
        p = MatchingProblem([0, 10, 1, 2, 9], [1, 1, 0, 0, 0],
                            observation_weights=[2, 3, .5, 1.5, 2])
        m = p.match([1])
        np.testing.assert_array_equal(m.control[m.anchor == 0], [2, 3])
        np.testing.assert_allclose(m.weight[m.anchor == 0], [.5, 1.5])
        self.assertAlmostEqual(m.weight[m.anchor == 1].sum(), 3)
        self.assertAlmostEqual(m.weight.sum(), 5)

    def test_weighted_standardization(self):
        x, ow = np.array([0, 2, 3, 8.]), np.array([2, 1, 3, 2.])
        p = MatchingProblem(x, [1, 1, 0, 0], observation_weights=ow)
        # Manual weighted mean = 27/8; population second moment = 159/8.
        mu = 27/8
        sd = np.sqrt((159/8-mu**2)*4/3)
        np.testing.assert_allclose(p.z[:, 0], (x-mu)/sd)

    def test_weighted_caliper_upstream_formula(self):
        x, ow = np.array([0, 2, 3, 8.]), np.array([2, 1, 3, 2.])
        p = MatchingProblem(x, [1, 1, 0, 0], observation_weights=ow, caliper=.5)
        expected = .5*np.sqrt(np.sum((x-27/8)**2)/8)
        self.assertAlmostEqual(p.raw_caliper[0], expected)

    def test_restrict_forbidden_and_symmetric(self):
        p = MatchingProblem([0, 10, 1, 2, 9], [1, 1, 0, 0, 0], restrict=[[3, 1, -1]])
        m = p.match([1])
        self.assertEqual(m.control[m.anchor == 0].tolist(), [3])
        atc = MatchingProblem([0, 10, 1, 2, 9], [1, 1, 0, 0, 0],
                              options=Options(estimand="ATC"), restrict=[[1, 3, -1]])
        self.assertEqual(atc.match([1]).treated[0], 1)

    def test_restrict_distance_and_caliper_precedence(self):
        p = MatchingProblem([0, 10, 1, 2, 9], [1, 1, 0, 0, 0], restrict=[[1, 5, 0]])
        self.assertEqual(p.match([1]).control[0], 4)
        p = MatchingProblem([0, 10, 1, 2, 9], [1, 1, 0, 0, 0], restrict=[[1, 5, 0]], caliper=.5)
        self.assertEqual(p.match([1]).control[0], 2)

    def test_ecdf_and_raw_qq_analytic(self):
        q = qqstats([0, 2], [1, 3])
        # Pooled support [0,1,2,3] gives absolute CDF gaps [.5,0,.5,0].
        self.assertEqual(q, dict(mean=.25, median=.25, max=.5))
        self.assertEqual(qqstats([0, 2], [1, 3], False), dict(mean=1, median=1, max=1))
        self.assertEqual(qqstats([0, 1, 2], [0, 2], False)["max"], 0)

    def test_all_qq_objectives(self):
        for objective in ("qqmean.mean", "qqmean.max", "qqmedian.median", "qqmedian.mean",
                          "qqmedian.max", "qqmax.mean", "qqmax.max"):
            p = self.problem(objective=objective)
            m, bal, f = p.evaluate([10, 1])
            first, agg = objective.split(".")
            metric = {"qqmean": "mean", "qqmedian": "median", "qqmax": "max"}[first]
            # Independent ECDF evaluation using scipy's empirical distributions.
            values = []
            for j in range(2):
                t, c = p.b[m.treated, j], p.b[m.control, j]
                support = np.unique(np.r_[t, c])
                gaps = np.abs(stats.ecdf(t).cdf.evaluate(support)-stats.ecdf(c).cdf.evaluate(support))
                values.append(getattr(np, metric)(gaps))
            expected = -np.sort(values)[::-1] if agg == "max" else -np.array([np.median(values) if first == "qqmedian" else np.mean(values)])
            np.testing.assert_allclose(f, expected)

    def test_bootstrap_constant_identical_distributions(self):
        x = np.r_[np.arange(4.), np.arange(4.)]
        p = MatchingProblem(x, [1]*4+[0]*4, options=Options(nboots=20))
        self.assertEqual(p.evaluate([1])[1][0, 9], 1)

    def test_bootstrap_reproducible_and_binary_omitted(self):
        p = MatchingProblem(self.x, self.tr, balance=np.column_stack((self.x, self.tr)),
                            options=Options(nboots=30))
        a, b = p.evaluate([10, 1]), p.evaluate([10, 1])
        np.testing.assert_array_equal(a[2], b[2])
        self.assertTrue(np.isnan(a[1][2, 9]))
        self.assertTrue(np.all((a[1][:2, 9] >= 0) & (a[1][:2, 9] <= 1)))

    def test_exact_ks_option(self):
        p = self.problem(ks_method="exact")
        m, b, _ = p.evaluate([1, 10])
        expected = stats.ks_2samp(p.b[m.treated, 0], p.b[m.control, 0], method="exact")
        self.assertAlmostEqual(b[0, 9], expected.pvalue)

    def test_common_support_analytic_and_tolerance(self):
        x, tr = [0, 2, 4, 1, 3, 5], [1, 1, 1, 0, 0, 0]
        np.testing.assert_array_equal(common_support_mask(x, tr), [False, True, True, True, True, False])
        self.assertTrue(common_support_mask([0, 2, 1e-6, 2], [1, 1, 0, 0])[0])

    def test_custom_fitness_minimized_and_loss_maximized(self):
        p = MatchingProblem(self.x, self.tr, options=Options(objective="custom"), fit_function=custom_fit)
        m, _, f = p.evaluate([10, 1])
        rr = np.c_[m.treated+1, m.control+1, m.weight]
        self.assertAlmostEqual(f[0], -custom_fit(rr, p.b))
        p = MatchingProblem(self.x, self.tr, options=Options(loss="custom"), loss_function=custom_loss)
        _, bal, f = p.evaluate([10, 1])
        self.assertAlmostEqual(f[0], np.mean(bal[:, [7, 9]]))

    def test_custom_fitness_not_called_again_for_winner(self):
        count = [0]
        def callback(rr, b):
            count[0] += 1
            return custom_fit(rr, b)
        p = MatchingProblem(self.x, self.tr, options=Options(objective="custom", population=4, generations=2), fit_function=callback)
        result = p.optimize()
        self.assertEqual(count[0], result.evaluations)

    def test_custom_invalid_outputs_rejected(self):
        for value in (np.nan, [], [[1, 2]], np.inf):
            p = MatchingProblem(self.x, self.tr, options=Options(objective="custom"), fit_function=lambda rr, b: value)
            with self.assertRaisesRegex(ValueError, "fitness"):
                p.evaluate([1, 1])

    def test_smd_zero_within_group_variance_remains_unfavorable(self):
        p = MatchingProblem([0, 0, 0, 1, 1, 1], [1, 1, 1, 0, 0, 0],
                            options=Options(objective="smd", population=4, generations=1))
        result = p.optimize()
        self.assertEqual(result.fitness[0], -np.inf)
        self.assertEqual(result.matches.n_anchors, 3)

    def test_domains_integer_and_fixed_dimension_all_optimizers(self):
        for optimizer in ("genetic", "de", "random"):
            p = MatchingProblem(self.x, self.tr,
                                options=Options(optimizer=optimizer, integer=True, population=8, generations=3),
                                domains=[[2, 2], [.5, 4.5]])
            a, b = p.optimize([2, 1]), p.optimize([2, 1])
            np.testing.assert_array_equal(a.weights, b.weights)
            self.assertEqual(a.weights[0], 2)
            self.assertEqual(a.weights[1], round(a.weights[1]))
            self.assertTrue(1 <= a.weights[1] <= 4)
            self.assertGreaterEqual(tuple(a.fitness), tuple(p.evaluate([2, 1])[2]))

    def test_parallel_matches_serial_all_backends(self):
        for optimizer in ("genetic", "de", "random"):
            for balanced in (True, False):
                opts = Options(optimizer=optimizer, population=8, generations=3, nboots=10)
                a = MatchingProblem(self.x, self.tr, options=opts).optimize()
                b = MatchingProblem(self.x, self.tr, options=dataclasses.replace(opts, workers=2, load_balance=balanced)).optimize()
                np.testing.assert_array_equal(a.weights, b.weights)
                np.testing.assert_array_equal(a.history, b.history)

    def test_external_map_and_picklable_evaluator(self):
        p = self.problem(optimizer="de")
        evaluator = pickle.loads(pickle.dumps(p._score_candidate))
        self.assertEqual(evaluator([1, 1]), p._score_candidate([1, 1]))
        np.testing.assert_array_equal(p.optimize(map_function=map).weights, p.optimize().weights)

    def test_memory_switch_evaluation_counts(self):
        for memory, expected in ((True, 1), (False, 12)):
            p = MatchingProblem(self.x, self.tr, options=Options(population=4, generations=3, wait=2, memory=memory), domains=[[1, 1], [1, 1]])
            self.assertEqual(p.optimize().evaluations, expected)

    def test_soft_limit_continues_past_nominal_limit(self):
        # Prescribed improving scores verify stopping semantics independently of search luck.
        p = self.problem()
        p.options = dataclasses.replace(p.options, generations=1, wait=2, hard_generation_limit=False, memory=False)
        count = [0]
        def improving(w):
            generation = count[0] // p.options.population
            count[0] += 1
            return (0, min(generation, 3))
        p._score_candidate = improving
        result = p.optimize()
        self.assertEqual(result.generations, 5)
        self.assertTrue(result.converged)

    def test_invalid_new_options(self):
        for opt in (Options(optimizer="bad"), Options(nboots=-1), Options(workers=0),
                    Options(ks_method="bad"), Options(de_scale=0), Options(de_crossover=2)):
            with self.assertRaises(ValueError): opt.validate()
        for domains in ([[0, -1], [0, 1]], [[0, 1]], [[0, 0], [0, 0]], [[.1, .2], [1, 2]]):
            with self.assertRaises(ValueError): MatchingProblem(self.x, self.tr, options=Options(integer=True), domains=domains)
        for restrict in ([[0, 1, -1]], [[1.5, 2, 0]], [[1, 1, 0]], [[1, 8, 0]], [[1, 2]]):
            with self.assertRaises(ValueError): MatchingProblem(self.x, self.tr, restrict=restrict)


class NewAdapterFeatures(unittest.TestCase):
    setUp = test_stata_adapter.AdapterTests.setUp
    tearDown = test_stata_adapter.AdapterTests.tearDown
    def test_weight_matrix_includes_ridge_and_par_stays_raw(self):
        import gm_stata
        self.data.values["x2"] = [v*v for v in self.data.values["x"]]
        self.macros.update(varlist="x x2", gm_pmat="par")
        self.matrices["W"] = [[0, 0], [0, 1]]
        gm_stata.run()
        ridge = np.sqrt(np.finfo(float).eps)
        np.testing.assert_array_equal(self.matrices["ow"], [[ridge, 0], [0, 1+ridge]])
        np.testing.assert_array_equal(self.matrices["par"], [[0, 1]])

    def test_weight_metadata_balance_roundtrip(self):
        import gm_stata
        self.data.values["ow"] = [2, 1, 3, 2, 2, 2, 1]
        self.macros["obsweights"] = "ow"
        gm_stata.run()
        original = np.array(self.matrices["ob"])
        self.assertEqual(self.frames["p"].values["_gm_obsweight"][0], "ow")
        self.macros["gm_action"] = "balance"
        gm_stata.run()
        np.testing.assert_array_equal(original, self.matrices["ob"])
        self.data.values["ow"][0] = 4
        with self.assertRaisesRegex(ValueError, "changed"):
            gm_stata.run()

    def test_support_original_observation_numbers(self):
        import gm_stata
        self.macros.update(commonsupport="commonsupport", generate="")
        gm_stata.run()
        self.assertEqual(self.macros["gm_support_dropped"], "2")
        self.assertEqual(self.macros["gm_n"], "4")
        self.assertEqual(self.frames["p"].values["treated_obs"], [2., 3.])
        self.assertEqual(self.frames["p"].values["control_obs"], [5., 5.])

    def test_restrictions_remap_noncontiguous_sample(self):
        import gm_stata
        self.data.values["use"] = [1, 0, 1, 1, 0, 1, 0]
        self.matrices["R"] = [[1, 6, 0], [2, 5, -1]]
        self.macros["restrict"] = "R"
        gm_stata.run()
        self.assertEqual(self.frames["p"].values["control_obs"][0], 6)

    def test_de_qq_domains_and_return_sign(self):
        import gm_stata
        self.macros.update(weights="", optimizer="de", objective="qqmax.max",
                           integer="integer", domains="D", gm_pmat="par", gm_vmat="value")
        self.matrices["D"] = [[1, 4]]
        gm_stata.run()
        np.testing.assert_array_equal(self.matrices["value"], -np.array(self.matrices["of"]))
        self.assertTrue(1 <= self.matrices["par"][0][0] <= 4)

    def test_projectpath_record_and_no_overwrite(self):
        import gm_stata
        import json
        path = Path(__file__).resolve().parent/("projectpath_" + uuid.uuid4().hex + ".json")
        try:
            self.macros["projectpath"] = str(path)
            gm_stata.run()
            self.assertEqual(json.loads(path.read_text())["par"], [1])
            self.macros.update(pairs="p2", generate="")
            with self.assertRaises(FileExistsError): gm_stata.run()
            self.assertNotIn("p2", self.frames)
        finally:
            path.unlink(missing_ok=True)


if __name__ == "__main__":
    unittest.main()
