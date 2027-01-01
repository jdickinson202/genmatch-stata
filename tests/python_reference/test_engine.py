import dataclasses
from pathlib import Path
import sys
import unittest
import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gm_engine import (Options, MatchingProblem, Matches, balance_table,
                       effect, paired_pvalue, ks_measure, dataset_signature, fitness)


class EngineTests(unittest.TestCase):
    def setUp(self):
        self.x = np.array([0., 2., 4., .1, 2.1, 4.1])[:, None]
        self.tr = np.array([1, 1, 1, 0, 0, 0])
        self.y = np.array([3., 5., 7., 0., 2., 4.])

    def problem(self, **kwargs):
        return MatchingProblem(self.x, self.tr, options=Options(**kwargs))

    def test_att(self):
        m = self.problem().match([1])
        np.testing.assert_array_equal(m.treated, [0, 1, 2])
        np.testing.assert_array_equal(m.control, [3, 4, 5])
        self.assertAlmostEqual(effect(self.y, m), 3)

    def test_atc_sign(self):
        m = self.problem(estimand="ATC").match([1])
        np.testing.assert_array_equal(m.anchor, [3, 4, 5])
        self.assertAlmostEqual(effect(self.y, m), 3)

    def test_ate_both_directions(self):
        m = self.problem(estimand="ATE").match([1])
        self.assertEqual(m.n_anchors, 6)
        self.assertAlmostEqual(m.weight.sum(), 6)
        self.assertAlmostEqual(effect(self.y, m), 3)

    def test_effect_manual_for_nonconstant_ate(self):
        x = np.array([0., 10., 1., 2., 9.])[:, None]
        tr = np.array([1, 1, 0, 0, 0])
        y = np.array([5., 20., 1., 7., 12.])
        p = MatchingProblem(x, tr, options=Options(estimand="ATE"))
        # Focal effects: 4,8,4,-2,8, each with unit weight.
        self.assertAlmostEqual(effect(y, p.match([1])), 22/5)

    def test_ties_fractional_weights(self):
        p = MatchingProblem([0., 2., -1., 1., 3.], [1, 1, 0, 0, 0])
        m = p.match([1])
        np.testing.assert_array_equal(m.control, [2, 3, 3, 4])
        np.testing.assert_allclose(m.weight, .5)
        self.assertAlmostEqual(m.weight.sum(), 2)

    def test_noties_reproducible(self):
        p = MatchingProblem([0., 2., -1., 1., 3.], [1, 1, 0, 0, 0], options=Options(ties=False))
        a, b = p.match([1]), p.match([1])
        np.testing.assert_array_equal(a.control, b.control)
        self.assertEqual(len(a.control), 2)

    def test_multiple_neighbors(self):
        m = self.problem(m=2, ties=False).match([1])
        self.assertEqual(len(m.weight), 6)
        for i in range(3):
            self.assertAlmostEqual(m.weight[m.anchor == i].sum(), 1)

    def test_multiple_neighbors_boundary_ties(self):
        p = MatchingProblem([0., 5., -1., 0., 1., 5.], [1, 1, 0, 0, 0, 0], options=Options(m=2))
        m = p.match([1])
        self.assertEqual(np.sum(m.anchor == 0), 3)
        np.testing.assert_allclose(m.weight[m.anchor == 0], 1/3)

    def test_caliper_population_sd(self):
        p = MatchingProblem(self.x, self.tr, caliper=.5)
        self.assertAlmostEqual(p.raw_caliper[0], .5*np.std(self.x, ddof=0))
        self.assertEqual(p.match([1]).n_anchors, 3)
        p = MatchingProblem(self.x, self.tr, caliper=.001)
        self.assertEqual(p.match([1]).n_anchors, 0)

    def test_exact(self):
        x = np.array([[0,0], [2,1], [4,0], [.1,0], [2.1,1], [4.1,1]])
        p = MatchingProblem(x, self.tr, exact=[False, True])
        m = p.match([1,1])
        np.testing.assert_array_equal(x[m.treated, 1], x[m.control, 1])

    def test_exact_tolerance_and_override(self):
        x = np.array([0., 2., 1e-6, 2.000001])
        p = MatchingProblem(x, [1,1,0,0], exact=[True], caliper=0)
        self.assertEqual(p.match([1]).n_anchors, 2)

    def test_strict_m_drops(self):
        p = MatchingProblem(self.x, self.tr, options=Options(m=2), caliper=.5)
        self.assertEqual(p.match([1]).n_anchors, 0)

    def test_no_replacement_unique(self):
        p = self.problem(replacement=False)
        m = p.match([1])
        self.assertEqual(len(set(m.control)), len(m.control))

    def test_no_replacement_drops_when_pool_exhausted(self):
        p = MatchingProblem(self.x, self.tr, options=Options(m=2, replacement=False))
        m = p.match([1])
        self.assertEqual(m.n_anchors, 1)
        self.assertEqual(len(m.dropped), 2)

    def test_no_replacement_ate(self):
        m = self.problem(estimand="ATE", replacement=False).match([1])
        self.assertEqual(m.n_anchors, 6)
        self.assertEqual(len(np.unique(m.control[self.tr[m.anchor] == 1])), 3)
        self.assertEqual(len(np.unique(m.treated[self.tr[m.anchor] == 0])), 3)

    def test_distances_use_sample_sd(self):
        m = self.problem().match([7])
        expected = 7*(.1/self.x.std(ddof=1))**2
        np.testing.assert_allclose(m.distance, expected)

    def test_scale_invariance(self):
        p = MatchingProblem(self.x*100+17, self.tr)
        np.testing.assert_array_equal(p.match([1]).control, self.problem().match([1]).control)

    def test_nonconstant_multivariate_weights_change_matches(self):
        x = np.array([[0,0], [10,10], [0,6], [6,0], [10,4], [4,10]])
        p = MatchingProblem(x, self.tr)
        a = p.match([100,1])
        b = p.match([1,100])
        self.assertFalse(np.array_equal(a.control, b.control))

    def test_paired_formula_matches_R_source(self):
        t, c, w = np.array([3.,5.,8.]), np.array([1.,2.,4.]), np.ones(3)
        d = t-c
        stat = d.mean()/np.sqrt(np.sum((d-d.mean())**2)/9)
        self.assertAlmostEqual(paired_pvalue(t,c,w), 2*stats.t.sf(stat,2))

    def test_fractional_paired_formula(self):
        t, c, w = np.array([3.,3.,8.,8.]), np.array([1.,2.,4.,5.]), np.full(4,.5)
        d = t-c
        mu = np.sum(d*w)/2
        se2 = np.sum((d-mu)**2*w)/4
        self.assertAlmostEqual(paired_pvalue(t,c,w), 2*stats.t.sf(mu/np.sqrt(se2),1))

    def test_unpaired_welch_formula(self):
        t,c,w = np.array([1.,3.,9.]), np.array([0.,2.,3.]), np.ones(3)
        expected = stats.ttest_ind(t,c,equal_var=False).pvalue
        self.assertAlmostEqual(paired_pvalue(t,c,w,False), expected)

    def test_degenerate_scores(self):
        w = np.ones(3)
        self.assertEqual(paired_pvalue(w,w,w),1)
        self.assertEqual(paired_pvalue(w*2,w,w),0)
        self.assertEqual(paired_pvalue(np.ones(1),np.ones(1),np.ones(1)),0)

    def test_exact_ks_equals_enumeration_with_ties(self):
        from itertools import combinations
        rng = np.random.default_rng(8)
        for m, n in ((4,4),(3,6),(5,4),(1,5)):
            for _ in range(6):
                pooled = rng.integers(0,4,m+n).astype(float)
                def d(index):
                    mask = np.isin(np.arange(m+n), index)
                    return max(abs(np.mean(pooled[mask]<=v)-np.mean(pooled[~mask]<=v)) for v in pooled)
                every = [d(i) for i in combinations(range(m+n),m)]
                observed, p = ks_measure(pooled[:m],pooled[m:],"exact")
                self.assertAlmostEqual(observed,d(range(m)))
                self.assertAlmostEqual(p,np.mean(np.array(every)>=observed-1e-9))
        # Large samples: finite, and close to the asymptotic probability.
        a, b = rng.normal(size=(2,1500))
        self.assertAlmostEqual(ks_measure(a,b,"exact")[1],ks_measure(a,b,"asymptotic")[1],delta=.03)
        self.assertEqual(ks_measure(a[:100],b[:100])[1],ks_measure(a[:100],b[:100],"asymptotic")[1])
        self.assertEqual(ks_measure(a[:99],b[:100])[1],ks_measure(a[:99],b[:100],"exact")[1])

    def test_small_units_are_not_constant(self):
        rng = np.random.default_rng(2)
        x, tr = rng.normal(size=(30,2)), np.arange(30)%2
        a = MatchingProblem(x,tr).match([1,2])
        b = MatchingProblem(x*[1e-9,1],tr).match([1,2])
        np.testing.assert_array_equal(a.control,b.control)
        with self.assertRaises(ValueError):
            MatchingProblem(np.c_[x[:,0],np.full(30,.1)],tr)

    def test_block_size_does_not_change_matches(self):
        import gm_engine
        rng = np.random.default_rng(3)
        x, tr = rng.normal(size=(50,2)), (np.arange(50)%3==0).astype(int)
        for replacement in (True, False):
            p = MatchingProblem(x,tr,options=Options(estimand="ATE",replacement=replacement))
            whole, saved = p.match([1,3]), gm_engine.BLOCK_CELLS
            try:
                gm_engine.BLOCK_CELLS = 40
                small = p.match([1,3])
            finally:
                gm_engine.BLOCK_CELLS = saved
            for name in ("treated","control","anchor","weight","distance","dropped"):
                np.testing.assert_array_equal(getattr(whole,name),getattr(small,name))

    def test_ks_distribution(self):
        d,p = ks_measure([1,2,3],[4,5,6])
        self.assertEqual(d,1)
        self.assertAlmostEqual(p,2/20)
        p = ks_measure([1,2,3],[4,5,6],"asymptotic")[1]
        self.assertAlmostEqual(p,stats.kstwobign.sf(np.sqrt(1.5)))
        d,p = ks_measure([1,2,2],[1,2,2])
        self.assertEqual(d,0)
        self.assertEqual(p,1)

    def test_binary_score_duplicated(self):
        b = np.column_stack((self.x, [0,1,0,0,1,1]))
        p = MatchingProblem(self.x,self.tr,balance=b)
        m,bal,f = p.evaluate([1])
        self.assertEqual(len(f),4)
        self.assertTrue(np.isnan(bal[1,9]))
        self.assertEqual(np.sum(f==bal[1,7]),2)

    def test_constant_balance_allowed(self):
        p = MatchingProblem(self.x,self.tr,balance=np.ones((6,1)))
        _,b,f = p.evaluate([1])
        self.assertEqual(b[0,5],0)
        self.assertEqual(b[0,6],1)
        np.testing.assert_array_equal(f,[1,1])

    def test_smd_fixed_denominator(self):
        p = self.problem(objective="smd")
        _, b, f = p.evaluate([1])
        den = np.sqrt((self.x[:3].var(ddof=1)+self.x[3:].var(ddof=1))/2)
        self.assertAlmostEqual(b[0,5],-.1/den)
        self.assertAlmostEqual(f[0],-.1/den)

    def test_noks_and_max(self):
        p = self.problem(ks=False,loss="max")
        self.assertEqual(len(p.evaluate([1])[2]),1)

    def test_bad_inputs(self):
        for x,tr in (([1,1,1,1],[0,0,1,1]), ([1,np.nan,2,3],[0,0,1,1]),
                     ([0,1,2,3],[0,0,1,2]), ([0,1,2],[0,1,1])):
            with self.assertRaises(ValueError): MatchingProblem(x,tr)
        for w in ([0],[-1],[np.nan],[1,2]):
            with self.assertRaises(ValueError): self.problem().match(w)
        with self.assertRaises(ValueError): self.problem(m=4)
        with self.assertRaises(ValueError): MatchingProblem(self.x,self.tr,caliper=[1,2])

    def test_optimizer_reproducible_and_retains_start(self):
        rng=np.random.default_rng(1337)
        x=rng.normal(size=(36,3))
        tr=np.r_[np.ones(16),np.zeros(20)]
        p=MatchingProblem(x,tr,options=Options(population=12,generations=5,wait=3,seed=42))
        r1,r2=p.optimize(),p.optimize()
        np.testing.assert_array_equal(r1.weights,r2.weights)
        np.testing.assert_array_equal(r1.history,r2.history)
        self.assertGreaterEqual(tuple(r1.fitness),tuple(p.evaluate(np.ones(3))[2]))
        self.assertTrue((r1.weights>=0).all() and (r1.weights<=1000).all())

    def test_optimizer_plateau_stops(self):
        p=self.problem(population=4,generations=10,wait=2)
        r=p.optimize()
        self.assertTrue(r.converged)
        self.assertEqual(r.generations,2)

    def test_optimizer_hard_limit(self):
        p=self.problem(population=4,generations=1,wait=10)
        r=p.optimize()
        self.assertFalse(r.converged)
        self.assertEqual(r.generations,1)

    def test_optimizer_infeasible(self):
        p=MatchingProblem(self.x,self.tr,options=Options(population=4,generations=1),caliper=0)
        with self.assertRaisesRegex(ValueError,"no candidate"):
            p.optimize()

    def test_invalid_search_options(self):
        for opt in (Options(population=2),Options(seed=-1),Options(mutation=2),
                    Options(max_weight=np.nan),Options(min_weight=1,max_weight=1),
                    Options(objective="qqmean"),Options(wait=0)):
            with self.assertRaises(ValueError): opt.validate()
        with self.assertRaises(ValueError): self.problem(population=4).optimize([1001])

    def test_missing_outcome_rejected(self):
        with self.assertRaises(ValueError):
            effect([1,np.nan,3,4,5,6],self.problem().match([1]))

    def test_signature(self):
        a=np.array([[1.,np.nan],[2.,3.]])
        self.assertEqual(dataset_signature(a),dataset_signature(a.copy()))
        self.assertNotEqual(dataset_signature(a),dataset_signature(a[::-1]))
        self.assertNotEqual(dataset_signature(a),dataset_signature(a.T))

    def test_matches_agree_with_independent_distance_matrix(self):
        from scipy.spatial.distance import cdist
        rng = np.random.default_rng(250)
        x = rng.normal(size=(51, 4))
        tr = np.r_[np.ones(23),np.zeros(28)]
        w = np.array([.1,2.,7.,.5])
        p = MatchingProblem(x,tr,options=Options(m=3,ties=False))
        m = p.match(w)
        scaled = (x-x.mean(0))/x.std(0,ddof=1)*np.sqrt(w)
        d = cdist(scaled[:23],scaled[23:],metric="sqeuclidean")
        for i in range(23):
            np.testing.assert_array_equal(np.sort(m.control[m.anchor==i]),
                                          np.sort(np.argsort(d[i])[:3]+23))

    def test_noreplacement_search_cannot_trade_coverage_for_balance(self):
        rng = np.random.default_rng(125)
        x = rng.normal(size=(30,2))
        tr = np.r_[np.ones(14),np.zeros(16)]
        p = MatchingProblem(x,tr,options=Options(replacement=False,population=8,
                           generations=4,wait=3),caliper=1.5)
        start = p.match([1,1]).n_anchors
        result = p.optimize()
        self.assertGreaterEqual(result.matches.n_anchors,start)


if __name__ == "__main__":
    unittest.main()
