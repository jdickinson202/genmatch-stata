"""Public Python API checks, including an R-generated fixed-domain reference."""
from pathlib import Path
import sys
import unittest
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from genmatch_python import GenMatch


class PythonApi(unittest.TestCase):
    def test_fixed_domain_matches_r_genmatch_fitness(self):
        x = np.array([[0, 0], [10, 10], [0, 6], [6, 0], [10, 4], [4, 10]])
        result = GenMatch([1, 1, 0, 0, 0, 0], x, ks=False,
                          Domains=np.array([[1, 1], [1, 1]]),
                          starting_values=[1, 1], pop_size=4,
                          max_generations=1, wait_generations=1,
                          hard_generation_limit=True)
        expected = np.loadtxt(Path(__file__).parent / "r_fixtures" /
                              "genmatch_fixed_fitness.csv", delimiter=",", skiprows=1)
        np.testing.assert_allclose(result.value, expected, rtol=1e-12, atol=1e-12)
        np.testing.assert_allclose(result.Weight_matrix, np.eye(2))
        self.assertTrue(np.all(result.matches[:, :2] >= 1))

    def test_custom_callable_and_unsupported_rgenoud_control(self):
        x = np.array([[0], [2], [0], [3]])
        result = GenMatch([1, 1, 0, 0], x, fit_func=lambda rr, b: [rr[:, 2].sum()],
                          Domains=np.array([[1, 1]]), starting_values=[1],
                          pop_size=4, max_generations=1, hard_generation_limit=True)
        self.assertEqual(result.value.shape, (1,))
        with self.assertRaises(TypeError):
            GenMatch([1, 1, 0, 0], x, unif_seed=1)


if __name__ == "__main__":
    unittest.main()
