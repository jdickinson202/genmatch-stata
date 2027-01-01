# GenMatch feature map — 0.5.0

The requested scope is Sekhon's **GenMatch weight search**, implemented in
R as `Matching::GenMatch()`. The source reference is the pinned CRAN 4.10-15
release in `upstream/Matching`. The unrelated Match inference, Matchby,
datasets, and package-wide summary methods are outside this scope.

All named GenMatch input categories have a counterpart below. The Mata engine
covers everything except Python callbacks, `mapfunction()`, and `workers()`.
This is a functional port with a replacement optimizer, not a bit-for-bit
translation of R/rgenoud. The differences below remain part of its contract.

| R GenMatch argument | Stata interface | Behavior |
|---|---|---|
| `Tr`, `X` | `treatment()`, matching varlist | Numeric design data; complete cases selected by Stata |
| `BalanceMatrix` | `balance()` | Separate balance columns and transformations |
| `estimand`, `M` | `estimand()`, `m()` | ATT, ATC, ATE; M nearest-neighbor units or cumulative observation mass |
| `weights` | `obsweights(varname)` | Positive observation weights; distinct from distance `weights(matrix)` |
| `pop.size` | `popsize()` | Total population size, including the starting candidate |
| `max.generations` | `generations()` | Nominal generation limit; generation zero is initial population |
| `wait.generations` | `wait()` | Consecutive generations without lexicographic improvement |
| `hard.generation.limit` | Default hard cap; `softlimit` disables it | Soft mode stops only through `wait()` |
| `starting.values` | `starting()` | One retained candidate; must satisfy bounds and integer mode |
| `fit.func="pvals"` | `objective(pvals)` | Maximizes sorted t/KS balance scores |
| eQQ `fit.func` variants | `objective(qqmean.mean/qqmean.max/qqmedian.median/qqmedian.max/qqmax.mean/qqmax.max)` | Minimizes empirical CDF differences as implemented by GenBalanceQQ |
| manual spelling `qqmedian.mean` | Same spelling accepted | Alias for `qqmedian.median`, matching the manual's median aggregation description |
| custom `fit.func` | `fitfunction(module:function)` | Minimizes callable output in its returned order |
| `MemoryMatrix` | Default on; `nomemory` | Caches candidate fitness only; off repeats evaluations |
| `exact`, `caliper` | `exact()`, `caliper()` | Raw-scale exact tolerance; scalar/per-column standardized calipers |
| `replace`, `ties` | Default on; `noreplacement`, `noties` | Fractional ties; greedy no-replacement; supports ATE in both directions |
| `CommonSupport` | `commonsupport` | First-column group-range overlap; original Stata row IDs retained |
| `nboots`, `ks` | `nboots()`, `noks` | Pooled-null KS bootstrap when nboots > 9; binary columns duplicate t-score |
| `verbose` | `verbose` | Per-evaluation fitness reporting in the parent process |
| `distance.tolerance`, `tolerance` | `dtolerance()`, `tolerance()` | Squared-distance/raw-exact and numerical tolerances |
| `min.weight`, `max.weight` | `minweight()`, `maxweight()` | Default scalar weight bounds |
| `Domains` | `domains(matrix)` | K-by-2 lower/upper bounds; fixed dimensions permitted |
| `print.level` | `printlevel(0/1/2/3)`, `nolog` | Quiet, generation, population summary, evaluation/debug logging |
| `project.path` | `projectpath(filename)` | Exclusive-create JSON run record; includes populations at level 3 |
| `paired` | Default on; `unpaired` | Source's weighted paired/Welch formulas |
| `loss=1/2` | `loss(lexical/max)` | Full sorted vector or worst score, for p-values/SMD |
| custom `loss` | `lossfunction(module:function)` | Aggregates unsorted t-then-KS scores; maximized, for p-values only |
| `data.type.integer` | `integer` | Integer candidates within per-variable bounds |
| `restrict` | `restrict(matrix)` | Three columns: original observation i, j, distance; negative forbids, nonnegative replaces distance |
| `cluster` | `workers(#)`; `mapfunction(module:function)` | Local threads, or an ordered map callable backed by a process/distributed pool |
| cluster `balance` | Default dynamic local scheduling; `noloadbalance` | Static strided chunks for local workers; external mapper controls its scheduling |
| `...` passed to `genoud` | `optimizer()`, `mutation()`, `descale()`, `decrossover()` | Replacement search controls; arbitrary rgenoud arguments are not accepted |

## Return values

`r(par)` holds the raw diagonal weight vector, corresponding to R's `par`.
`r(value)` holds the objective in its natural direction: p-values are larger
when better; eQQ/custom distances are smaller when better. `r(fitness)` is
the internal maximization vector (negative eQQ/custom distances).
`r(weights)` is the diagonal matrix accepted by `gm_match`, including the
numerical ridge where necessary, corresponding to R's `Weight.matrix`. Pair frames provide
the equivalent of R's `matches`, with original 1-based Stata row numbers and
an additional focal-unit identifier. `r(ecaliper)` records raw-scale calipers.

## Intentional differences and limits

- Genetic, DE and random search use Stata's RNG (NumPy's with `engine(python)`)
  and their own operators. None
  reproduces rgenoud's same-seed trajectory, forwarded `...` arguments, or
  operator-specific settings. A stopped search is not proof of global optimality.
- The default generation limit remains hard for backward compatibility;
  R's GenMatch default is soft. Select `softlimit` to obtain that stopping rule.
- Default KS (`ksmethod(auto)`) follows R 4.4.1's `ks.test`: exact, conditional
  on ties, when the product of the row counts is below 10,000, otherwise
  asymptotic. Before 0.4.0 the default was asymptotic. Other R versions may
  treat ties differently. Bootstrap draws share a fixed seed and pooled-row
  stream across evaluations and columns, so caching and scheduling cannot
  change candidate rankings. R consumes its global RNG stream instead.
- Random tie breaking uses fixed seeded priorities and retains strictly nearer
  neighbors. R can randomly drop any neighbor within the cutoff/tolerance set.
  Without replacement, focal coverage precedes balance as a port safeguard.
  Comparison units are consumed as whole rows, including with observation weights.
- Observation weights must be strictly positive. Weighted M selects neighbors
  until cumulative comparison weight reaches M; pair weights sum to each focal
  observation's input weight. No zero/negative weights are accepted. Weighted
  calipers preserve the upstream's unusual unweighted squared-deviation
  numerator divided by total observation weight.
- Matching covariates must vary, at least two design rows per group are required,
  and an optimized/fixed evaluated result needs at least two matched focal rows.
  Infeasible candidates are not rewarded. R's warning/reset and NaN-to-2 rules
  are replaced by explicit validation or unfavorable scores.
- Common-support exclusions are returned separately as `r(N_support_dropped)`;
  `r(N)` describes the retained design. Restrictions use original frame row IDs,
  and entries concerning excluded rows have no effect.
- Custom functions receive a three-column match matrix with **1-based local
  design-sample** row IDs and a balance matrix. Custom fitness returns a finite
  scalar/vector to minimize; custom loss returns a finite scalar/vector to
  maximize. They should be pure. Python module paths must be available in
  Stata's configured Python; Mata functions must be defined in the session. No R code is evaluated.
- R cluster objects and SSH host vectors are not accepted directly. An external
  ordered map callable supplies those backends through Python. Local worker
  equality was tested; external distributed execution was not.
- `projectpath()` produces JSON, not `genoud.pro`, and refuses an existing file.
  No network or remote-worker connection is made unless explicitly supplied
  by the user's external mapper.

## Executed validation

The installed R Matching **4.10-15** produces deterministic match/fitness
fixtures for ATT/ATC/ATE, observation weights, distance restrictions, scalar
calipers, multivariate exact matching, no replacement, fixed-domain GenMatch
p-value fitness, and six eQQ objectives.
Python comparisons passed to 1e-12. Real **Stata/MP 19** integration tests passed
with Python 3.14.7, NumPy 2.5.3, and SciPy 1.18.1. See `VALIDATION.md` for scope.

## Extension beyond R GenMatch: genetic programming

Release 0.3.0 adds `optimizer(gp)` with `gpfeatures()`, `gpdepth()`,
`gppenalty()`, and `gpprefix()`. This evolves symbolic feature trees and weights;
it is not an upstream GenMatch argument or an rgenoud compatibility feature.
All original variables stay in the design; original raw exact/caliper
constraints and the fixed balance matrix are preserved. Generated features
have unconstrained calipers during GP. See the help for their reuse rules.
