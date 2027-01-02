# genmatch for Python

Genetic matching with automated balance optimization, after Sekhon's
`Matching::GenMatch` in R. It runs on its own: **neither Stata nor R is needed**,
only Python 3.10+ with NumPy and SciPy, which pip installs for you.

This is the optional Python version of
[genmatch-stata](https://github.com/jdickinson202/genmatch-stata). The Stata
version does not use it, and each can be installed without the other.

## Install

```sh
python -m pip install "genmatch @ git+https://github.com/jdickinson202/genmatch-stata#subdirectory=python"
```

This needs Git. From a downloaded copy of the repository, use `python -m pip install ./python`.

## Use

```python
from genmatch import GenMatch, gm_match, gm_balance

found = GenMatch(Tr, X, BalanceMatrix, Y=outcome, pop_size=100, seed=42)
found.par          # distance weights
found.matches      # treated row, control row (counted from 1, as in R), pair weight
found.balance      # one row per variable; columns in genmatch.BALANCE_COLUMNS
found.effect       # matched difference in Y; no standard error

again = gm_match(Tr, X, found.par, BalanceMatrix, Y=outcome, seed=42)   # no search
gm_balance(found, Tr, other_variables)                                  # any variables
```

`Tr` is 0/1 and `X` has one column per matching variable. Missing values are an
error. Options are listed in `help(GenMatch)`; most have R's names with `.`
replaced by `_`. `examples/quickstart.py` is a complete example, and
`examples/custom_fitness.py` shows custom scoring functions.

With `optimizer="gp"`, `found.expressions` holds the learned formulas and
`found.features` their values. Match on `np.column_stack((X, found.features))`
to use them again.

## How the versions compare

| | R `Matching` | Stata | Python |
|---|---|---|---|
| Search | `GenMatch` | `genmatch` | `GenMatch` |
| Match with given weights | `Match` | `gm_match` | `gm_match` |
| Balance table | `MatchBalance` | `gm_balance` | `gm_balance` |

For given weights all three make the same matches. **Searches differ**: each
version draws its own random numbers, so the same seed can select different
weights. Like R, and unlike the Stata command, `GenMatch` keeps searching past
`max_generations` while it still improves; `hard_generation_limit=True` stops it
there. See
[GENMATCH_PARITY.md](https://github.com/jdickinson202/genmatch-stata/blob/main/GENMATCH_PARITY.md)
for the differences from R.

## Tests

From the repository root, after installing:

```sh
python -m unittest discover -s python/tests
```

GPL-3.0-only. Unofficial; not affiliated with the authors of Matching.
