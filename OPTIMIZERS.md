# Alternatives to rgenoud for GenMatch

GenMatch chooses covariate distance weights by repeatedly matching and measuring
balance. As weights move, nearest-neighbor sets remain unchanged over regions
and jump at boundaries. This is an inference from the matching implementation,
and motivates derivative-free global search. The upstream call explicitly sets
`BFGS=FALSE` and `gradient.check=FALSE`; copying rgenoud's derivative machinery
is not needed for GenMatch. [Source](https://github.com/JasjeetSekhon/Matching/blob/master/R/GenMatching.R)

| Alternative | Fit for this task | Integration issue |
|---|---|---|
| Differential evolution: R `DEoptim`, Python SciPy DE, or native implementation | First external alternative to evaluate: bounded, derivative-free population search | Stock APIs expect a scalar loss; full GenMatch lexical ranking needs a comparator or changes in objective |
| Custom genetic search / R `GA` | Natural fit and allows direct control over lexical comparisons, mutation and constraints | A generic scalar fitness API needs adaptation; genetic operators and RNG differ from rgenoud |
| CMA-ES | Worth benchmarking for continuous weights when covariance adaptation helps explore correlated directions | Additional dependency; plateaus can weaken adaptation; preserve lexical ordering with ranking/ask-tell rather than a weighted sum |
| Simulated annealing / SciPy `dual_annealing` | Useful alternate exploration method for a scalar worst-balance or aggregate eQQ loss | Scalar API; disable local gradient polishing for discontinuous matching loss |
| NLopt global derivative-free methods, such as CRS2 | Another bounded population-search option, especially if a compiled backend becomes useful | Additional dependency and scalar objective; DIRECT-style geometric assumptions are less attractive on jumpy losses |
| Random / space-filling search | Essential simple baseline, easy to parallelize and reproduce | No adaptation; may spend many evaluations in unproductive regions |

These methods exist and their capabilities are documented in the primary
sources: [DEoptim](https://cran.r-project.org/web/packages/DEoptim/DEoptim.pdf),
[SciPy DE](https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.differential_evolution.html),
[GA](https://stat.ethz.ch/CRAN/web/packages/GA/GA.pdf),
[CMA-ES](https://cma-es.github.io/),
[dual annealing](https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.dual_annealing.html),
and [NLopt algorithms](https://nlopt.readthedocs.io/en/latest/NLopt_Algorithms/).
The suitability judgments in the table are implementation recommendations,
not established performance rankings on matching datasets.

## Implemented choices

The port now includes `optimizer(genetic)`, `optimizer(de)`, and
`optimizer(random)` with no new Python dependency. DE implements
**DE/rand/1/bin**, deferred generation updates, bounds repair, optional integer
rounding, and tuple comparisons for **exact lexicographic fitness ranking**.
It does not call SciPy's scalar `differential_evolution` solver.
`descale(.8)` is the differential mutation scale; `decrossover(.7)` is the
binomial crossover probability. `mutation(.2)` controls only the genetic search.

```stata
genmatch x1 x2 x3, treatment(treat) optimizer(de) ///
    popsize(100) generations(100) wait(8) seed(2026) pairs(de_pairs)
```

Retain `genetic` as the default. Evaluate DE as a competing optimizer using
multiple seeds and explicit budgets, and inspect balance, coverage, and elapsed
time. All three backends retain the starting candidate and use the same
matching/fitness functions. All support `domains()`, `integer`, observation
weights, constraints, caching, and workers.

## Executed small comparison

`python examples/optimizer_comparison.py` now runs three seeds on one simulated
100-row, three-covariate design with five balance columns. It includes the
reference `Matching::GenMatch`/`rgenoud` route beside the native genetic, DE,
and random searches. Every route receives population 16 and a cap of 10
generations, with early stopping disabled by a larger wait count. The R harness
exports its actual match pairs; all methods are scored using the same post-match
maximum absolute SMD. `GenMatch` does not expose rgenoud's candidate-evaluation
count, so the report does **not** call this an equal-evaluation comparison.
Results are in `examples/optimizer_comparison.json`.

| Optimizer | Worst p-score range | Maximum absolute SMD range | Distinct evaluations | Time per run here |
|---|---|---|---|---|
| Genetic | 0.20117–0.20117 | 0.20197–0.20197 | 110–133 | 0.54–0.92 s |
| DE | 0.15178–0.17771 | 0.18215–0.21432 | 172–175 | 0.86–0.92 s |
| Random | 0.10014–0.20117 | 0.20197–0.21925 | 166 | 0.81–0.90 s |
| R GenMatch / rgenoud | 0.07826–0.20117 | 0.14139–0.20197 | Not exposed by GenMatch | 0.67–0.69 s |

On this design, rgenoud matched the native genetic score in two seeds and found
the best p-score and lowest maximum absolute SMD in the third. DE achieved a
smaller maximum SMD than genetic in two runs despite its weaker p-score, which
shows why optimization score and reported balance must both be inspected. This
single design does not justify a general claim that one optimizer is superior.
The rgenoud comparison uses identical public generation controls, but cannot
establish an equal evaluation budget without instrumenting rgenoud.

For full lexical GenMatch fitness, do not silently replace the vector with a
mean or weighted sum to fit a scalar solver: that can favor a candidate with
worse worst-variable balance. A deliberate scalar objective (`loss(max)` or
an aggregate eQQ objective) makes stock scalar optimizers appropriate.

## Implemented experimental expression-tree GP (0.3.0)

`optimizer(gp)` evolves trees and weights rather than just a fixed-length
weight vector. Nodes include protected arithmetic, squares, absolute values,
and log/square-root transforms of absolute values. Subtree crossover and
mutation operate within a bounded depth. The original-variable starting design
is retained, and each active expression node incurs a configurable penalty in
every internal fitness component. Coverage comes first without replacement.
Balance is checked on the same prespecified matrix for every candidate.

This backend is outcome-blind and does not implement MALTS. It has no automatic
holdout validation and has not been benchmarked as superior to genetic, DE,
or rgenoud search. It returns the selected transformed design; generated Stata
variables and their expanded weights support same-data reuse. `genmatch_gp.do`
is a complete example. No DEAP or other new runtime dependency is required.

## NSGA-II prototype experiment

The standalone `gm_nsga2.py` prototype searches weights against three fixed
objectives: worst absolute SMD, dropped focal fraction, and RMS distance on
original standardized covariates. `NSGA2_EXPERIMENT.md` reports 60 equal-budget
runs on 15 simulated datasets plus a Stata/MP 19 demonstration. It found
trade-offs but no consistent advantage over existing searches in this small
experiment. It is not exposed as a Stata `optimizer()` choice and does not
search GP trees. Existing optimizers can also supply Pareto archives of the
candidates they evaluated; the report compares those archives fairly.
