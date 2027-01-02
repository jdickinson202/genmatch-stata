"""gm_match, gm_balance, outcomes and genetic programming through the public names."""
from pathlib import Path
import unittest
import numpy as np
from genmatch import GenMatch, gm_balance, gm_match

FAST = dict(pop_size=12, max_generations=3, hard_generation_limit=True)


class Interface(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(8)
        self.tr = np.r_[np.ones(25), np.zeros(45)]
        self.x = rng.normal(size=(70, 2)) + .5*self.tr[:, None]
        self.b = np.column_stack((self.x, self.x[:, 0]**2, self.x[:, 0]*self.x[:, 1]))
        self.y = self.x[:, 0] + 2*self.tr
        self.ow = rng.uniform(.5, 2, 70)

    def same(self, a, b):
        for name in ("matches", "balance", "fitness", "Weight_matrix"):
            np.testing.assert_allclose(getattr(a, name), getattr(b, name), rtol=1e-12, atol=1e-12)
        self.assertEqual((a.effect, a.n_matched, a.n_dropped), (b.effect, b.n_matched, b.n_dropped))

    def test_weights_reproduce_the_search(self):
        for extra in (dict(), dict(estimand="ATE", M=2), dict(replace=False, caliper=.5),
                      dict(weights=self.ow), dict(CommonSupport=True), dict(fit_func="smd"),
                      dict(nboots=20), dict(optimizer="de", de_scale=.5), dict(ties=False)):
            with self.subTest(extra):
                found = GenMatch(self.tr, self.x, self.b, Y=self.y, **FAST, **extra)
                self.same(found, gm_match(self.tr, self.x, found.par, self.b, Y=self.y, **extra))
                self.same(found, gm_match(self.tr, self.x, np.diag(found.par), self.b, Y=self.y, **extra))
                np.testing.assert_allclose(
                    gm_balance(found, self.tr, self.b, weights=extra.get("weights"),
                               nboots=extra.get("nboots", 0)), found.balance, rtol=1e-12, atol=1e-12)
                t, c = found.matches[:, :2].astype(int).T - 1
                self.assertAlmostEqual(found.effect, np.average(self.y[t]-self.y[c], weights=found.matches[:, 2]))

    def test_outcome_never_changes_the_design(self):
        a = GenMatch(self.tr, self.x, self.b, **FAST)
        b = GenMatch(self.tr, self.x, self.b, Y=-100*self.y, **FAST)
        self.assertIsNone(a.effect)
        np.testing.assert_array_equal(a.par, b.par)
        np.testing.assert_array_equal(a.matches, b.matches)

    def test_learned_features_reproduce_the_design(self):
        for extra in (dict(), dict(CommonSupport=True)):
            found = GenMatch(self.tr, self.x, self.b, Y=self.y, fit_func="smd", optimizer="gp",
                             pop_size=20, max_generations=4, hard_generation_limit=True, **extra)
            self.assertTrue(found.expressions)
            self.assertEqual(found.features.shape, (70, len(found.expressions)))
            self.assertEqual(len(found.par), 2 + len(found.expressions))
            self.assertIn("z_x", found.expressions[0])
            if not extra:
                self.same(found, gm_match(self.tr, np.column_stack((self.x, found.features)), found.par,
                                          self.b, Y=self.y, fit_func="smd"))
            else:
                self.assertEqual(np.isnan(found.features[:, 0]).sum(), 70 - len(found._rows))

    def test_mistakes_are_reported(self):
        found = gm_match(self.tr, self.x, [1, 1])
        for weight in ([1], [[1, 2], [2, 1]], [-1, 1], [0, 0], [np.nan, 1]):
            with self.assertRaises(ValueError):
                gm_match(self.tr, self.x, weight)
        for call in (lambda: gm_match(self.tr, self.x, [1, 1], Y=self.y[:5]),
                     lambda: gm_match(self.tr, self.x, [1, 1], optimizer="gp"),
                     lambda: gm_match(self.tr, self.x, [1, 1], Y=np.full(70, np.nan)),
                     lambda: gm_match(self.tr, self.x, [1, 1], caliper=0),
                     lambda: gm_balance(found, self.tr[::-1], self.b),
                     lambda: gm_balance(found, self.tr[:40], self.b[:40])):
            with self.assertRaises(ValueError):
                call()
        with self.assertRaises(TypeError):
            gm_match(self.tr, self.x, [1, 1], unif_seed=1)


class Separation(unittest.TestCase):
    """The Stata and Python versions must not depend on each other."""
    root = Path(__file__).resolve().parents[2]

    def test_stata_package_has_no_python(self):
        files = [line[2:].strip() for line in (self.root/"genmatch.pkg").read_text().splitlines()
                 if line[:2] in ("f ", "F ")]
        self.assertIn("gm_engine.mata", files)
        for name in files:
            self.assertNotEqual(Path(name).suffix, ".py")
            self.assertTrue((self.root/name).exists(), name)
            if Path(name).suffix in (".ado", ".mata", ".do"):
                for line in (self.root/name).read_text(encoding="utf-8").splitlines():
                    self.assertFalse(line.strip().startswith("python"), name + ": " + line)

    def test_python_package_has_no_stata_or_r(self):
        for path in (self.root/"python/src/genmatch").glob("*.py"):
            for word in ("sfi", "rpy2", "subprocess", "pystata"):
                self.assertNotIn("import " + word, path.read_text(encoding="utf-8"), path.name)


if __name__ == "__main__":
    unittest.main()
