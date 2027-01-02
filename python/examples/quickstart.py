"""Quick start: search, check balance, reuse the weights. Needs only genmatch."""
import numpy as np
from genmatch import BALANCE_COLUMNS, GenMatch, gm_balance, gm_match

# Simulated job training; the true effect is 2.
rng = np.random.default_rng(2026)
n = 200
age = rng.normal(40, 10, n)
earnings = 10 + .3*age + rng.normal(0, 4, n)
training = (rng.random(n) < 1/(1 + np.exp(1 - .05*(age-40) - .1*(earnings-22)))).astype(int)
later = earnings + 2*training + rng.normal(0, 2, n)

X = np.column_stack((age, earnings))
B = np.column_stack((X, age**2, age*earnings))      # balance these, chosen beforehand

found = GenMatch(training, X, B, Y=later, pop_size=50, max_generations=20, seed=42)
print("weights:", found.par.round(2), " matched:", found.n_matched, " effect:", round(found.effect, 2))

before, after = BALANCE_COLUMNS.index("smd_before"), BALANCE_COLUMNS.index("smd_after")
for name, row in zip(("age", "earnings", "age^2", "age*earnings"), found.balance):
    print(f"{name:>13}: standardized difference {row[before]:6.3f} before, {row[after]:6.3f} after")

# The same design again without a search, then balance of any other variable.
again = gm_match(training, X, found.par, B, Y=later, seed=42)
assert again.effect == found.effect
print("balance of earnings^2:", gm_balance(found, training, earnings**2)[0, after].round(3))
