# Compatibility and scope

The scope is **GenMatch's weight-search functionality**, implemented in R as
`Matching::GenMatch()`. All named input categories have a counterpart described
in [GENMATCH_PARITY.md](GENMATCH_PARITY.md), including custom functions.
Their interfaces use Stata options and Mata functions. Parallel evaluation across
machines is not supported.
The port deliberately replaces rgenoud; it does not clone its operators, RNG,
forwarded arguments, R cluster objects, or genoud.pro file format.

| Workflow | Port |
|---|---|
| GenMatch weight optimization | `genmatch`; full feature map in GENMATCH_PARITY.md |
| Match using saved diagonal distance weights | `gm_match` or `genmatch, weights(W)` |
| Before/after balance diagnostics for saved pairs | `gm_balance` |
| Unadjusted treated-minus-control effect | `outcome()`; no SE |

The following broader **Matching package** capabilities are outside the user's
GenMatch-only scope and have not been implemented:

- BiasAdjust, Z/V outcome adjustments, Var.calc, and Abadie-Imbens/other
  treatment-effect standard errors.
- Match's general full distance matrix, Weight=2 Mahalanobis mode, or match.out
  reuse for alternative inference calculations.
- Matchby and its summary methods; datasets and package-wide print/summary APIs.
- MatchBalance's R formula parser and omnibus multivariate tests. Create numeric
  dummy variables, interactions, and powers explicitly for `balance()`.

GenMatch itself searches diagonal weights; excluding general full matrices
from gm_match does not omit a GenMatch weight-search feature.

Read GENMATCH_PARITY.md before treating this as numerically equivalent to R.
Important differences include hard-cap default versus R's soft default,
fixed seeded tie priorities, coverage-first no-replacement search,
strictly positive observation weights, finite score guards, minimum design
sizes, and KS/bootstrap RNG conventions. R warning/reset behavior is generally
replaced by explicit errors. Unsupported Stata options are rejected by syntax,
not silently accepted.

Real Stata/MP 19 and selected deterministic R Matching 4.10-15 reference tests
passed. This does not prove every option combination, every Stata release,
or stochastic rgenoud optimizer equivalence. See VALIDATION.md.

## Experimental GP extension (0.3.0)

`optimizer(gp)` is an extension, not an R GenMatch feature. It evolves bounded
expression trees on standardized pre-treatment matching covariates and their
distance weights. It leaves the supplied balance matrix unchanged, retains
original raw eligibility constraints, and does not use outcomes for selection.
Complexity is penalized in the selection score. Generated variables, formulas,
input scaling, and expanded weight ordering are exposed for same-data reuse.
There is no saved-model prediction API for new data, automatic holdout
validation, or claim of superior causal estimation. See `help genmatch`.
