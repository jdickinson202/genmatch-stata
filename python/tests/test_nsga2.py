import unittest
import numpy as np
from genmatch.engine import MatchingProblem,Options
from genmatch.nsga2 import (dominates,fronts,crowding,survivors,Design,pareto,choose,
                      nsga2,hypervolume,measure)


class NSGATests(unittest.TestCase):
    def test_dominance_and_sorting_against_brute_force(self):
        v=np.array([[.04,.3],[.08,.05],[.12,.15],[.08,.05],[.2,.4]])
        self.assertFalse(dominates(v[0],v[1]))
        self.assertTrue(dominates(v[1],v[2]))
        self.assertFalse(dominates(v[1],v[3]))
        self.assertEqual(fronts(v),[[0,1,3],[2],[4]])
        rng=np.random.default_rng(7)
        for _ in range(20):
            v=rng.random((12,3))
            expected=[i for i in range(len(v)) if not any(dominates(v[j],v[i]) for j in range(len(v)))]
            self.assertEqual(fronts(v)[0],expected)

    def test_crowding_preserves_extremes_and_handles_constants(self):
        v=np.array([[0,1,0],[.2,.8,0],[.5,.5,0],[.8,.2,0],[1,0,0]])
        d=crowding(v)
        self.assertTrue(np.isinf(d[0]) and np.isinf(d[-1]))
        self.assertTrue(np.isfinite(d[1:-1]).all())
        self.assertEqual(set(survivors(v,2)),{0,4})
        np.testing.assert_array_equal(crowding(np.ones((4,3))),np.zeros(4))
        self.assertFalse(np.isnan(crowding(np.full((4,3),np.inf))).any())

    def test_hypervolume_matches_independent_grid_union(self):
        v=np.array([[.2,.8,.5],[.6,.3,.4]])
        ref=np.ones(3)
        expected=.8*.2*.5+.4*.7*.6-.4*.2*.5
        self.assertAlmostEqual(hypervolume(v,ref),expected)
        self.assertAlmostEqual(hypervolume([[0,0,0]],ref),1)
        self.assertEqual(hypervolume([[2,2,2]],ref),0)
        self.assertEqual(hypervolume([],ref),0)
        self.assertAlmostEqual(hypervolume(np.r_[v,v[:1]],ref),expected)

    def test_selection_rule_and_duplicate_points(self):
        ds=[Design(np.array([i+1.]),np.array(x),10) for i,x in enumerate(
            [[.04,.3,.5],[.08,.05,.6],[.12,.15,.7],[.08,.05,.6]])]
        self.assertEqual(len(pareto(ds)),2)
        self.assertEqual(choose(ds,.8).objectives[0],.08)
        self.assertEqual(choose(ds,.6).objectives[0],.04)
        self.assertEqual(choose(ds,1.).objectives[0],.08)
        with self.assertRaises(ValueError): choose(ds,1.1)

    def test_search_budget_reproducibility_bounds_and_retention(self):
        rng=np.random.default_rng(31)
        x=rng.normal(size=(40,2))
        x[:20,0]+=.5
        tr=np.r_[np.ones(20),np.zeros(20)]
        b=np.c_[x,x[:,0]**2]
        opt=Options(objective="smd",population=8,generations=3,seed=6,
                    replacement=False,ks=False,max_weight=10)
        p=MatchingProblem(x,tr,b,opt,caliper=1)
        a=nsga2(p);c=nsga2(p)
        self.assertEqual(a.evaluations,32)
        np.testing.assert_array_equal(a.selected.weights,c.selected.weights)
        self.assertEqual(len(a.frontier),len(c.frontier))
        for d in a.frontier:
            self.assertTrue((d.weights>=0).all() and (d.weights<=10).all())
            self.assertFalse(any(dominates(other.objectives,d.objectives) for other in a.designs))
        selected=p.match(a.selected.weights)
        self.assertEqual(selected.n_anchors,a.selected.matched)
        self.assertEqual(len(np.unique(selected.control)),len(selected.control))
        for t,c in zip(selected.treated,selected.control):
            self.assertTrue((np.abs(x[t]-x[c])<=p.raw_caliper+1e-12).all())

    def test_distance_metric_does_not_reward_weight_rescaling(self):
        x=np.array([[0,0],[2,1],[4,3],[.1,.1],[2.1,.9],[4.1,3.1]],float)
        p=MatchingProblem(x,np.array([1,1,1,0,0,0]),options=Options(objective="smd"))
        m,b,_=p.evaluate([1,1]);n,c,_=p.evaluate([100,100])
        np.testing.assert_array_equal(m.control,n.control)
        np.testing.assert_allclose(measure(p,[1,1],m,b).objectives,
                                   measure(p,[100,100],n,c).objectives)

    def test_unsupported_objective_is_not_silently_ignored(self):
        x=np.arange(16.).reshape(8,2)
        p=MatchingProblem(x,[1]*4+[0]*4)
        with self.assertRaisesRegex(ValueError,"requires objective"):
            nsga2(p)

    def test_integer_domains_and_invalid_start(self):
        x=np.arange(16.).reshape(8,2)
        p=MatchingProblem(x,[1]*4+[0]*4,options=Options(objective="smd",integer=True,
                          population=4,generations=1),domains=[[1,1],[1,4]])
        r=nsga2(p,starting=[1,2])
        for d in r.designs:
            self.assertEqual(d.weights[0],1)
            np.testing.assert_array_equal(d.weights,np.round(d.weights))
        with self.assertRaises(ValueError): nsga2(p,starting=[1,1.2])
        with self.assertRaises(ValueError): nsga2(p,min_retention=-1)

if __name__=="__main__": unittest.main()
