# genmatch-stata 0.6.1

An independent Stata port of Sekhon's **GenMatch weight search**, implemented
in R as `Matching::GenMatch()`. Fixed-weight matching and balance wrappers are
included for using and inspecting the resulting weights. This is an unofficial
implementation in Mata, Stata's own matrix language, with replacement optimizers;
neither R nor Python is used. A separate, optional
[Python version](python/README.md) runs without Stata. The requested scope does not include the broader Matching package's
bias adjustment, treatment-effect standard errors, or Matchby API.

**Requirements:** Stata 16+, and nothing else. All checks were run in **Stata/MP 19**.

Version 0.6.1 checks bootstrap KS against R and changes no results.
Version 0.6.0 **removed Python**. Genetic programming now runs in Mata, so every
feature works in Stata alone. Gone are `engine(python)`, `mapfunction()`,
and `module:function` callbacks; write custom scoring functions in
Mata instead (`examples/custom_fitness.do`). `workers()` and `noloadbalance` are
accepted but ignored. Ordinary searches give the same results as 0.5.0;
`optimizer(gp)` with a given seed can select a different design. Pair frames made
by the Python engine must be made again before `gm_balance` will read them.

Version 0.5.0 added the Mata engine. **Searches use Stata's random numbers, so the
same seed can select different weights than in version 0.4.0 or earlier.**

Version 0.4.0 makes KS balance scores follow R's `ks.test` rule: exact and
conditional on ties below 100 matched pairs, asymptotic otherwise. **This changes
default search results in smaller samples**; `ksmethod(asymptotic)` restores the
old scores. Matching is also vectorized, with identical matches.

Version 0.3.0 adds **experimental genetic programming**, selected with
`optimizer(gp)`. It evolves expression trees and distance weights together,
while keeping the balance checklist and original eligibility constraints fixed.
Outcomes do not guide this search. Selected features are written into the data
and can be reused with their saved weights. Run the included `genmatch_gp.do`
for the worked example, or read `help genmatch` under Genetic programming.

Version 0.2.0 adds observation weights, common support, pair restrictions,
eQQ objectives, KS bootstrap scores, custom fitness/loss functions,
per-variable bounds, integer search, cache control, soft generation limits,
and selectable genetic, differential-evolution, and
random-search optimizers. See [GENMATCH_PARITY.md](GENMATCH_PARITY.md) for the
complete argument map and intentional differences, and
[OPTIMIZERS.md](OPTIMIZERS.md) for alternatives to rgenoud.

## Install

Install the public repository version directly in Stata:

```stata
net install genmatch, from("https://raw.githubusercontent.com/jdickinson202/genmatch-stata/main")
```

For an update, add `replace` to that command and restart Stata before running
the updated engine. The repository is an unofficial development release.
The NSGA-II experiment is a standalone prototype, described in
[NSGA2_EXPERIMENT.md](NSGA2_EXPERIMENT.md); it is not an `optimizer()` choice.

To install from a downloaded copy instead:

Keep the extracted folder intact. In Stata, substitute its actual absolute path:

```stata
net install genmatch, from("C:/path/to/genmatch-stata")
```

For development, use `adopath ++ "C:/path/to/genmatch-stata"` instead of installing.
Restart Stata after updating from an older package version so the new engine is loaded.

### Optional: the Python version

`python/` holds the same method as a standalone Python package, for use without
Stata or R. The two versions do not use each other; install either or both:

```sh
python -m pip install "genmatch @ git+https://github.com/jdickinson202/genmatch-stata#subdirectory=python"
```

See [python/README.md](python/README.md). `net install` never installs it.

## Start with the worked tutorial

After installation, run this in Stata:

```stata
help genmatch
findfile genmatch_tutorial.do
do "`r(fn)'"
```

The tutorial creates a simulated job-training dataset and separate frames for
its results. Your existing data stay in their own frames. Run it once per
session; its frame names must be unused. Each step is explained in the Stata
help: read balance, save results, require exact matches, set calipers, change
the target population, compare optimizers, reuse weights, request two controls,
and supply observation weights or variable-specific bounds. It also uses
Stata's built-in automobile dataset to show the mechanics.

A second tutorial, `genmatch_firms.do`, uses 180 simulated firms to demonstrate
region dummies, exact matching within region, and a subgroup analysis. Locate
it with `findfile genmatch_firms.do` and run `do "`r(fn)'"`. Its labeled data are
in `genmatch_firms.dta`. The simulated subsidy adds 5 thousand dollars to profit.
Both datasets are entirely artificial.

A labeled copy of the job-training simulated data is included as `genmatch_training.dta`.
Use `findfile genmatch_training.dta` to locate it after installation. The help
shows how to load it in a separate frame. It has 200 people, pre-treatment
age/college/earnings, a 0/1 training indicator, and later earnings in thousands
of dollars. The simulated treatment adds 2 thousand dollars; it is teaching
data, not an empirical study.

The short tutorial searches are meant to run quickly. Inspect balance and
retained sample sizes before interpreting an estimate. The package returns
point estimates without treatment-effect standard errors.

## Basic use

```stata
genmatch x1 x2 x3, treatment(treat) outcome(y) ///
    popsize(100) generations(100) wait(4) seed(2026) ///
    pairs(my_pairs) generate(matching_weight)

* Save r-class results before running another r-class command.
matrix W = r(weights)
matrix B = r(balance)
matrix H = r(history)
scalar att = r(effect)
frame my_pairs: list treated_obs control_obs pair_weight in 1/10

gm_match x1 x2 x3, treatment(treat) weights(W) pairs(fixed_pairs)
gm_balance x1 x2 x3, treatment(treat) pairs(my_pairs)
```

`outcome()` is optional and never determines the design sample or optimizer.
Missing outcomes in the retained design are an error. The effect is an
unadjusted treated-minus-control point estimate; no matching SE is returned.

## GenMatch options

```stata
generate double x1sq = x1^2
generate double x1x2 = x1*x2
genmatch x1 x2 x3, treatment(treat) balance(x1 x2 x3 x1sq x1x2) ///
    exact(x3) caliper(.5) m(2) pairs(constrained_pairs)

matrix D = (0,1000 \ 1,100 \ 0,10)
genmatch x1 x2 x3, treatment(treat) optimizer(de) domains(D) ///
    integer starting(1 1 1) nboots(100) pairs(de_pairs)

* obsweights() supplies observation weights; weights() supplies distance weights.
genmatch x1 x2 x3, treatment(treat) obsweights(freqweight) ///
    objective(qqmean.max) commonsupport pairs(qq_pairs)

* Symmetric restriction: forbid original observations 4 and 20 from matching.
matrix R = (4,20,-1)
genmatch x1 x2 x3, treatment(treat) restrict(R) pairs(restricted_pairs)
```

- `estimand(ATT/ATC/ATE)`, `m()`, `exact()`, `caliper()`, `noreplacement`, and
  `noties` control matching. ATT is default; ATE matches in both directions.
  Variables must be numeric; create dummies and transformations explicitly.
- `objective()` accepts `pvals`, `smd`, `qqmean.mean`, `qqmean.max`,
  `qqmedian.median` (alias `qqmedian.mean`), `qqmedian.max`, `qqmax.mean`, and
  `qqmax.max`. eQQ objectives minimize empirical CDF gaps, following R's source.
- `fitfunction(name)` minimizes a custom scalar/vector; `lossfunction(name)`
  maximizes an aggregation of p-scores. Both name a Mata function:
  `fitfunction` receives the matches (treated row, control row, weight) and the
  balance matrix, `lossfunction` the row vector of p-scores.
  See `examples/custom_fitness.do`.
- `optimizer(genetic/de/random)` selects the search. Genetic is default.
  `descale(.8)` and `decrossover(.7)` control DE; `mutation(.2)` controls genetic
  mutation. All backends preserve lexicographic comparison without scalarization.
- `popsize()`, `generations()`, `wait()`, `seed()`, `starting()`, `minweight()`,
  `maxweight()`, `domains()`, and `integer` control search size and feasible weights.
  Default generations are a hard cap; `softlimit` continues until `wait()`
  unimproved generations. A stopped search does not establish global optimality.
- `nomemory` disables candidate caching. Stata/MP uses its processors automatically;
  `workers()` and `noloadbalance` are ignored.
- `noks`, `unpaired`, `ksmethod(auto/exact/asymptotic)`, and `nboots()` control
  balance scores. Default KS follows R's exact/asymptotic rule; nboots > 9 uses pooled-null
  bootstrap scores. Bootstrap inside a search can be expensive.
- `tolerance()` sets numerical tolerance; `dtolerance()` sets the squared-distance
  tie tolerance and raw-scale exact tolerance.
- `printlevel(0/1/2/3)`, `nolog`, and `verbose` control reporting.
  `projectpath(newfile.json)` writes a run record, including populations at
  level 3, and refuses to overwrite an existing file.

Exact matching overrides the corresponding caliper. Unweighted calipers use
full-design population SDs; weighted calipers follow the upstream formula
documented in GENMATCH_PARITY.md. Common support uses the first matching
covariate. Dropping observations can change the target population.

## Results and pair frames

| Result | Meaning |
|---|---|
| `r(weights)` | K-by-K diagonal distance-weight matrix |
| `r(par)` | Raw length-K distance-weight vector, corresponding to GenMatch's par |
| `r(value)` | Objective in its natural direction: maximize p-values, minimize eQQ/custom |
| `r(fitness)` | Internal maximization vector, negative for eQQ/custom distances |
| `r(balance)` | Before/after means, SMDs, variance ratio, balance t-p, KS D and p |
| `r(history)` | Generation, worst fitness, matched focal count, candidate evaluations |
| `r(ecaliper)` | Raw enforced calipers; Stata missing denotes unbounded |
| `r(N)`, `r(N_treated)`, `r(N_control)` | Retained design counts |
| `r(N_excluded)` | if/in and missing-design exclusions, before common support |
| `r(N_support_dropped)` | Additional common-support exclusions |
| `r(N_matched)`, `r(N_dropped)`, `r(N_pairs)` | Matched focal rows, unmatched focal rows, pair rows |
| `r(sum_pair_weight)` | Total matched focal observation mass |
| `r(effect)` | Unadjusted point estimate, only with outcome() |
| `r(generations)`, `r(evaluations)`, `r(converged)` | Search accounting and wait-rule stopping indicator |
| `r(pairs)`, `r(optimizer)`, `r(engine)` | Pair-frame name, search backend, and engine (always `mata`) |

Fitness p-values are balance scores, not hypothesis tests. SMDs use a fixed
pre-match pooled denominator. Post-match means and variance ratios use pair
weights; eQQ and KS compare expanded pair rows without fractional weighting,
as in GenBalance's input convention. Binary/constant columns duplicate their
t-score in p-value fitness.

Pair frames use **1-based observation numbers from the original Stata frame**.
`anchor_obs` identifies the focal row. Pair weights sum to the focal observation
weight (one by default). `distance` is squared standardized distance, including
any explicit restriction override. ATE can legitimately repeat a treated/control
pair in opposite focal directions. Preserve original row order and data when
using saved pair frames: `gm_balance` checks a design-data fingerprint.
Generate a permanent ID and save the original data alongside exported pairs.

`generate()` gives total usage weight across both sides of pairs, with zero
for unused observations. It is a descriptive weight, not a survey weight or
an automatic route to valid matching inference.

## Validation and provenance

The engine is checked in Stata/MP 19 against saved results from R Matching 4.10-15. See [VALIDATION.md](VALIDATION.md) for the precise
coverage and [COMPATIBILITY.md](COMPATIBILITY.md) for scope. Stochastic search
path equivalence to rgenoud is not asserted; this is a development release.

Runtime is roughly O(population × generations × N_focal × N_opposite × K),
with additional bootstrap cost. The Mata engine keeps squared covariate gaps in
memory when they fit in about 100 MB per direction; otherwise
distances are calculated in fixed-size blocks of focal rows. A cache grows with distinct candidate evaluations;
`nomemory` trades repeated evaluation for reduced memory.

The Python version is also an independent check on the Mata engine: both are
compared with the same R results. GitHub Actions runs the Python tests; the Stata
tests run locally, because Stata needs a license.

The complete CRAN source release is retained under `upstream/`, with SHA-256
and original MD5 checksums. It is reference material, not a runtime dependency
or part of Stata net installation. `UPSTREAM.json` preserves provenance of the
older inspected development files and the newly pinned release snapshot.

GPL-3.0-only; see LICENSE. The port's license notices use GPL version 3 only,
consistent with the bundled upstream reference source. The upstream snapshot
is distributed under its original notices and has not been edited.

Repository maintainer: [@jdickinson202](https://github.com/jdickinson202).
Report problems through [GitHub issues](https://github.com/jdickinson202/genmatch-stata/issues).

Upstream Matching is by Jasjeet S. Sekhon and contributors; original credits and copyrights remain in the source snapshot.
No endorsement or affiliation is implied.

References: [Sekhon (2011)](https://doi.org/10.18637/jss.v042.i07),
[Diamond and Sekhon (2013)](https://www.jsekhon.com/papers/GenMatch.pdf), and
[upstream software](https://www.jsekhon.com/matching/).
