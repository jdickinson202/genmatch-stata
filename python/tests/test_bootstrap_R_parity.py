"""Bootstrap KS p-values against R's GenBalance for the random designs."""
from pathlib import Path
import gzip
import json
import unittest
import numpy as np
from genmatch.diagnostics import bootstrap_ks_columns, qqstats

FIXTURES = Path(__file__).resolve().parents[2]/"tests/r_fixtures"


def shared_stream(state):
    """The generator in tests/bootstrap_reference_R.R."""
    def draw(size):
        nonlocal state
        out = np.empty(size, dtype=int)
        for i in range(size):
            state = 16807*state % 2147483647
            out[i] = int(state/2147483647*size)
        return out
    return draw


class BootstrapParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        reference = np.loadtxt(FIXTURES/"bootstrap_ks.csv", delimiter=",", skiprows=1)
        with gzip.open(FIXTURES/"random_designs.json.gz") as f:
            designs = {d["id"]: d for d in json.load(f)}
        cls.cases = []
        for number in np.unique(reference[:, 0]).astype(int):
            d = designs[number]
            x, rr = np.array(d["x"], dtype=float), np.array(d["expected"]["matches"])
            cls.cases.append((number, x, x[rr[:, 0].astype(int)-1], x[rr[:, 1].astype(int)-1],
                              reference[reference[:, 0] == number]))

    def test_same_draws_give_the_same_p_values(self):
        for number, x, t, c, r in self.cases:
            with self.subTest(number):
                columns = r[:, 1].astype(int) - 1
                np.testing.assert_allclose([qqstats(t[:, j], c[:, j])["max"] for j in columns], r[:, 3], atol=1e-12)
                p = bootstrap_ks_columns(t, c, x, 100, 0, shared_stream(int(number)+1))
                np.testing.assert_allclose(p[columns], r[:, 4], atol=1e-12)

    def test_own_draws_agree_within_simulation_error(self):
        z = []
        for number, x, t, c, r in self.cases:
            p = bootstrap_ks_columns(t, c, x, 200, int(number))[r[:, 1].astype(int)-1]
            pooled = (200*p + 1000*r[:, 5])/1200
            se = np.sqrt(pooled*(1-pooled)*(1/200 + 1/1000))
            z.extend(((p-r[:, 5])/np.where(se > 0, se, 1))[pooled*(1-pooled) > .01])
        z = np.array(z)
        print(f"\nbootstrap KS, own draws: {len(z)} p-values, mean z {z.mean():.2f}, sd {z.std():.2f}, max |z| {abs(z).max():.2f}")
        self.assertGreater(len(z), 200)
        self.assertLess(abs(z.mean()), .25)
        self.assertLess(abs(z.std()-1), .2)
        self.assertLess(abs(z).max(), 4.5)


if __name__ == "__main__":
    unittest.main()
