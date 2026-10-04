import dataclasses
import sys
from pathlib import Path
import unittest
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gm_engine import Options, MatchingProblem, balance_table, fitness
from gm_gp import (GeneticProgram, Individual, transform, nodes, depth, paths,
                   subtree, replace_subtree, expression, LIMIT)


class GPTests(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(121)
        self.x = rng.normal(size=(36, 2))
        self.tr = np.r_[np.ones(18), np.zeros(18)]
        self.b = np.column_stack((self.x, self.x[:,0]**2, self.x[:,0]*self.x[:,1]))
        self.opt = Options(optimizer="gp", objective="smd", population=8,
                           generations=3, wait=3, seed=14, gp_features=2)
        self.base = MatchingProblem(self.x, self.tr, self.b, self.opt)

    def test_protected_operations_and_interpretation(self):
        z = np.array([[0.,0.],[2.,-3.],[1e100,1e100]])
        for tree in [("ratio",("x",0),("x",1)),("square",("x",0)),
                     ("logabs",("x",1)),("sqrtabs",("x",1)),
                     ("mul",("x",0),("x",1))]:
            values = transform(tree,z)
            self.assertTrue(np.isfinite(values).all())
            self.assertLessEqual(np.max(np.abs(values)),LIMIT)
        self.assertEqual(transform(("ratio",("x",0),("x",1)),z)[0],0)
        self.assertEqual(expression(("mul",("x",0),("square",("x",1))),["age","income"]),
                         "mul(z_age,square(z_income))")

    def test_real_subtree_crossover(self):
        a = ("square",("x",0))
        b = ("mul",("x",0),("x",1))
        c = replace_subtree(a,(1,),subtree(b,()))
        self.assertEqual(c,("square",b))
        self.assertEqual(depth(c),2)
        self.assertEqual(nodes(c),4)
        self.assertIn((1,2),paths(c))

    def test_fixed_balance_and_original_constraints(self):
        opt = dataclasses.replace(self.opt, m=2)
        base = MatchingProblem(self.x,self.tr,self.b,opt,exact=[False,True],
                               caliper=[.4,.8],restrict=[[1,19,-1]])
        gp = GeneticProgram(base)
        individual = Individual(np.array([1.,2.,3.,0.]),
                                (("square",("x",0)),None))
        p,w,trees,values = gp.problem_for(individual)
        np.testing.assert_array_equal(p.b,self.b)
        np.testing.assert_array_equal(p.raw_caliper[:2],base.raw_caliper)
        self.assertTrue(np.isinf(p.raw_caliper[2]))
        self.assertFalse(p.exact[2])
        self.assertEqual(p.restrictions[0,18],-1)
        np.testing.assert_allclose(values[:,0],base.z[:,0]**2)
        np.testing.assert_array_equal(w,[1,2,3])

    def test_constant_active_program_rejected_but_disabled_ignored(self):
        gp = GeneticProgram(self.base)
        v = Individual(np.array([1.,1.,1.,0.]),(("sub",("x",0),("x",0)),None))
        self.assertIsNone(gp.problem_for(v))
        v.weights[2]=0
        p,w,trees,values=gp.problem_for(v)
        self.assertIs(p,self.base)
        self.assertEqual(values.shape,(36,0))
        self.assertEqual(trees,())

    def test_penalty_and_baseline_never_degraded(self):
        result = self.base.optimize()
        baseline = self.base._score_candidate(np.ones(2))
        final = result.problem._score_candidate(result.weights)
        self.assertGreaterEqual(final,baseline)
        np.testing.assert_allclose(result.selection_score,
                                   result.fitness-self.opt.gp_penalty*result.complexity)
        np.testing.assert_array_equal(result.problem.b,self.b)
        self.assertEqual(result.weights.shape,(2+len(result.trees),))
        self.assertTrue(all(depth(t)<=self.opt.gp_depth for t in result.trees))
        np.testing.assert_allclose(result.balance,balance_table(self.b,self.tr,result.matches,self.opt))

    def test_reproducible_parallel_external_map_and_no_cache(self):
        a=self.base.optimize()
        for opt,mapper in [(dataclasses.replace(self.opt,workers=2),None),
                           (dataclasses.replace(self.opt,workers=2,load_balance=False),None),
                           (self.opt,map),
                           (dataclasses.replace(self.opt,memory=False),None)]:
            b=MatchingProblem(self.x,self.tr,self.b,opt).optimize(map_function=mapper)
            np.testing.assert_array_equal(a.weights,b.weights)
            np.testing.assert_array_equal(a.matches.control,b.matches.control)
            self.assertEqual(a.trees,b.trees)

    def test_weight_domains_integer_and_starting(self):
        opt=dataclasses.replace(self.opt,integer=True,max_weight=5)
        base=MatchingProblem(self.x,self.tr,self.b,opt,domains=[[1,1],[2,3]])
        result=base.optimize([1,2])
        self.assertEqual(result.weights[0],1)
        self.assertTrue(2<=result.weights[1]<=3)
        np.testing.assert_array_equal(result.weights,np.round(result.weights))
        with self.assertRaises(ValueError): base.optimize([0,2])
        with self.assertRaises(ValueError): base.optimize([1,2.2])

    def test_depth_and_count_validation(self):
        for kwargs in [dict(gp_features=0),dict(gp_features=11),dict(gp_depth=0),
                       dict(gp_depth=7),dict(gp_penalty=-1),dict(gp_penalty=float("nan"))]:
            with self.assertRaises(ValueError): Options(**kwargs).validate()
        gp=GeneticProgram(self.base)
        rng=np.random.default_rng(4)
        for _ in range(100): self.assertLessEqual(depth(gp.random_tree(rng,3)),3)

    def test_coverage_has_priority_over_penalty(self):
        opt=dataclasses.replace(self.opt,replacement=False,gp_penalty=100)
        p=MatchingProblem(self.x,self.tr,self.b,opt)
        v=Individual(np.array([1.,1.,1.,0.]),(("square",("x",0)),None))
        gp=GeneticProgram(p)
        score=gp.score(v)
        self.assertEqual(score[0],18)
        self.assertLess(score[1],-100)

    def test_other_objectives_and_estimands_with_observation_weights(self):
        ow=np.linspace(1,2,len(self.tr))
        for objective,estimand in [("pvals","ATC"),("qqmax.max","ATE")]:
            opt=dataclasses.replace(self.opt,objective=objective,estimand=estimand,
                                    population=4,generations=1)
            p=MatchingProblem(self.x,self.tr,self.b,opt,observation_weights=ow)
            result=p.optimize()
            self.assertGreaterEqual(result.problem._score_candidate(result.weights),
                                    p._score_candidate(np.ones(2)))
            np.testing.assert_array_equal(result.problem.observation_weights,ow)
            np.testing.assert_allclose(result.balance,
                                       balance_table(self.b,self.tr,result.matches,opt,ow))

    def test_large_penalty_can_select_no_features(self):
        opt=dataclasses.replace(self.opt,gp_penalty=100)
        r=MatchingProblem(self.x,self.tr,self.b,opt).optimize()
        self.assertEqual(r.trees,())
        self.assertEqual(r.feature_values.shape,(36,0))
        self.assertEqual(r.complexity,0)

    def test_custom_fitness_error_is_not_hidden(self):
        def fail(matches,balance): raise RuntimeError("callback failure")
        opt=dataclasses.replace(self.opt,objective="custom")
        p=MatchingProblem(self.x,self.tr,self.b,opt,fit_function=fail)
        with self.assertRaisesRegex(RuntimeError,"callback failure"): p.optimize()

if __name__ == "__main__": unittest.main()
