# Validation record

## Release 0.6.1 — 2027-01-02

**Bootstrap KS against R.** `tests/bootstrap_reference_R.R` runs Matching's own
`GenBalance(nboots=)` on the random designs, 389 p-values in all.

- R's function body is unmodified, but its `sample()` is replaced by a small
  generator that Stata and Python repeat. With those shared draws (100 per
  design) both engines give exactly R's p-values.
- With each program's own random numbers (200 draws, against 1,000 in R) the
  differences are what chance predicts. Standardized, they have mean -0.08 and
  standard deviation 1.02 in Mata, and -0.05 and 1.03 in Python, over about 257
  p-values not close to 0 or 1.

No fault was found; the bootstrap code was only split so that it can be tested.
Run `tests/run_parity.do` and `python/tests/test_bootstrap_R_parity.py`.

**Stata 16-18.** Still not run: only Stata 19 is available here. Every Mata
function and Stata command used was instead looked up in the release notes that
Stata 19 ships (`help whatsnew16to17`, `17to18`, `18to19`). None was introduced
after Stata 16, and every file sets `version 16.0`.

**Examples.** `optimizer_comparison.json` was regenerated with the current KS
scores. `simulated_results.json` has 114 pairs, where the KS rule did not change,
so only its running time differs.

## Python package 0.6.0 — 2027-01-01

The original Python engine became a standalone package in `python/`, with
`gm_match`, `gm_balance`, outcome effects and genetic-programming formulas added
to its public interface. Its numerical code did not change.

- Installed with pip into an empty environment (Python 3.14, NumPy 2.6.0,
  SciPy 1.18.1): 94 tests pass, including the 240 random designs against R.
- Stata, Python and R `Match` with the same weights on the simulated training
  data: same effect to 14 decimals and same number of pairs for ATT, ATC with two
  matches, ATE, and exact matching with a caliper.
- A test checks that the Stata package lists and calls no Python, and that the
  Python package imports nothing from Stata or R.

## Release 0.6.0 — 2027-01-01

Python was removed from the package. Before that, the Python engine's answers
were saved in `tests/reference_values/`, so the Stata checks need only Stata.
Checked in Stata/MP 19 only. Run from the repository root:

- `tests/run_parity.do`: the 240 random designs against R and the 51 further
  designs, as in 0.5.0; plus 120 genetic-programming candidates (feature values
  and penalized scores), 60 NSGA-II sortings and 10 NSGA-II designs against the
  Python engine's saved answers, to 1e-9 or better (1e-4 where asymptotic KS enters).
- `tests/run_engine.do`: 31 ordinary searches, 14 genetic-programming searches
  and 5 NSGA-II searches, run from a folder holding only the command files. Same
  seed gives the same result; `gm_match` reproduces every selected design; errors
  leave nothing behind; the user's random-number state is unchanged.
- `tests/run_stata.do`, `run_stata_install.do`, `run_gp_stata.do`,
  `run_nsga2_stata.do` and `run_documentation_install.do`, as before.

Simulated training data (200 rows), 40 seeds, two processors:

| Search | Mata | Python |
|---|---|---|
| GP, population 24, 8 generations: mean penalized worst SMD | .0216 (sd .0061) | .0212 (sd .0059) |
| GP: seconds for all 40 | 13 | 31 |
| NSGA-II, 160 evaluations: mean worst SMD | .0119 (sd .0021) | .0121 (sd .0022) |
| NSGA-II: seconds for all 40 | 4 | 28 |

GitHub Actions still runs the original Python engine (88 tests) against R's
results. It does not run Stata, so the Mata checks are local only.

Not checked: Stata 16-18, and bootstrap KS values against R.

The records below describe earlier releases; the Python files and the
`engine(python)` option they mention are no longer part of the package.

## Release 0.5.0 — 2027-01-01

The Mata engine was checked in Stata/MP 19 only. Run these from the repository root:

- `tests/run_mata_parity.do`: all 240 bundled random designs against R's own
  output, once with cached distances and once in small blocks. Matches, paired-t,
  exact KS and eQQ scores agree to 1e-9; asymptotic KS to 3.4e-5, the truncation
  in R's own series.
- `tests/run_cross_engine.do`: 51 further designs through both engines. Pairs,
  weights, distances, effects and every returned matrix agree to a relative 1e-9.
  Bootstrap KS values use different random numbers and agree within .06.
- `tests/run_mata_only.do`: 31 search configurations, custom Mata functions,
  error cleanup, fingerprints and run records, from a folder with no Python files.
- `tests/run_stata.do` runs the original smoke suite through each engine.

LaLonde data (445 rows, 8 covariates, population 100, 10 generations), 40 seeds:
the worst balance p-value averaged .256 with Mata and .269 with Python, a
difference within sampling error (standard deviation .05). On one processor a
search averaged 2.9 and 5.0 seconds. For single fixed-weight matches on larger
samples Mata was slower: 1.7 against 1.1 seconds with 10,000 rows.

Not checked: Stata 16-18, and bootstrap KS values against R.

## Release 0.4.0 — 2026-12-31

An audit compared the port with R 4.4.1 / Matching 4.10-15 on randomized designs
(ATT/ATC/ATE, M of 1-3, weights, calipers, exact, restrictions, no replacement).
It found that matches agreed but default KS scores did not below 100 pairs:
individual p-values differed by up to 0.37, and the worst-balance score differed
by more than 0.001 in 22% of those designs. SciPy's exact option ignores ties
and did not fix this. Release 0.4.0 implements the tie-conditional distribution.

- `tests/test_random_R_parity.py` checks matches, paired-t, KS and eQQ scores
  against bundled R output for random designs. Regenerate it with
  `tests/make_random_reference.py`. Asymptotic KS values agree to about 3e-5,
  the truncation in R's own series; all other values agree to 1e-9.
- The exact KS distribution is also checked against full enumeration.
- The vectorized matcher returned the same pairs, weights, distances and drops
  as the 0.3.0 loop in 2,400 of 2,400 comparisons. One LaLonde search (445 rows,
  population 100, 10 generations) fell from about 58 to 6.4 seconds.
- Stata harnesses no longer contain a fixed folder; run them from the repository
  root. Bootstrap KS scores are still not compared with R.

# Earlier record — 2026-10-04, release 0.2.0

## Executed successfully

- **110 Python tests** passed after adding the native Python `GenMatch` API and
  a regenerated R 4.10-15 multivariate exact-matching fixture. The public
  Python API and the Stata command call the same numerical matching core.
- **R benchmark comparator**: `examples/optimizer_comparison.py` ran the
  native genetic, DE, and random searches beside `Matching::GenMatch` using
  rgenoud on three seeds of one simulated design. The R search exported actual
  match pairs, and all methods received common post-match diagnostics. Its
  candidate-evaluation count is unavailable through GenMatch, so this is not
  presented as an equal-evaluation benchmark.

- **80 Python unit and adapter tests**: `python -m unittest discover -s tests -v`.
  Runtime: Python 3.14.7, NumPy 2.5.3, SciPy 1.18.1. The tests include matching,
  ATT/ATC/ATE, weighted neighbor mass and pair weights, restrictions/calipers,
  eCDF/eQQ objectives, KS bootstrap reproducibility, integer/fixed domains,
  all three optimizers, cache accounting, soft stopping, custom fitness/loss,
  serial/parallel equality, original-row mapping, metadata protection, JSON
  records, and Stata's script execution without `__file__`.
- **Real Stata/MP 19 smoke tests**, using Python 3.14.7. Both the workspace
  adopath run and a separate net-installed run completed with return code 0.
  The installation used a test-owned PLUS directory, leaving the user's normal
  installation alone. The installed command and Python helper paths were
  explicitly checked before the smoke suite ran.
- Stata integration covers fixed ATT/ATC/ATE estimates, pair frames, generated
  usage weights, balance round trips, protection against reordered data,
  fractional/random ties, reproducibility, missing-outcome rejection, DE/eQQ/
  integer/bounds/workers, observation weights, restrictions, common support,
  custom callback imports, custom p-value aggregation, an external ordered map,
  random search, static workers, soft stopping, exact KS, and debug JSON records.
  `tests/stata_install_results.log` contains the expanded installed-run log.
- **Executed R references**, using R 4.4.1 and installed Matching 4.10-15:
  `tests/reference_R.R` passed, and `tests/genmatch_reference_R.R` generated
  the bundled fixtures in `tests/r_fixtures/`. Python comparisons to 1e-12 passed
  for ATT/ATC/ATE pair indices/weights, observation weights, restrictions,
  calipers, no replacement, t-score fitness, fixed-domain GenMatch p-value
  fitness, and six eQQ objectives. R emitted locale/build-version warnings and
  the expected warning about fixed Domains; its assertions passed.
- **Source provenance**: `python tests/verify_upstream.py` verified the original
  CRAN MD5 entries and the SHA-256 inventory of all 64 source files/archive.
  Upstream reference files remain unmodified.
- Byte compilation of the engine, adapter, helpers, examples and tests.
- The simulated N=240 example was rerun. With 24 candidates, a 10-generation
  cap, wait=3 and seed=2026, it stopped at generation 5 after 105 candidate
  evaluations. Worst balance p-score improved from 0.0082602 to 0.1403456;
  all 114 treated focal rows were retained. The unadjusted simulated ATT was
  2.0714066 for a simulation treatment coefficient of 2.
- A three-seed comparison of genetic, DE and random search on one N=100 design
  completed, with results in `examples/optimizer_comparison.json`. All retained
  at least the starting candidate's fitness. The genetic backend had the best
  worst p-score in this small comparison. This is not a general performance
  ranking; budgets had equal generation/population caps, not equal distinct
  evaluation counts.

`tests/run_stata.do` and `tests/run_stata_install.do` contain this workspace's
Windows runtime paths. The Python and R suites work independently of Stata.

## What these checks do not establish

- Stochastic optimizer equivalence, same-seed equivalence to rgenoud, or equal-
  budget superiority over rgenoud. The R optimizer fixture uses fixed domains.
- Bit-for-bit R KS probabilities for every finite sample/tie pattern, or
  identical bootstrap RNG streams. See GENMATCH_PARITY.md for conventions.
- Remote cluster execution; the external map interface and picklable evaluator
  were tested, but no remote hosts were contacted.
- Compatibility with every earlier supported Stata/Python release; real Stata
  verification here used Stata/MP 19.
- Broader Matching-package inference, bias adjustment, full distance matrices,
  or Matchby, which are outside the GenMatch-only scope.
- Identification, valid causal inference, or a global optimum for arbitrary
  user datasets. This remains an unofficial development release.

## Expanded Stata documentation examples

The beginner documentation update was executed in Stata/MP 19 using the same
Python runtime as above. `examples/documentation_check.do` ran all eight main
help examples, both companion-help examples, and the two firm-subsidy matching
runs. The tutorial returned 0 and the log reached `DOCUMENTATION_CHECK_COMPLETE`.
The standalone one-line NumPy/SciPy setup check also succeeded.

Stata's `smcl2txt` translator rendered all three help files. Paragraph-ending
markup was corrected after inspecting the rendered text. The translated guides
are under `tests/*_help.txt`; they are review artifacts, not runtime dependencies.
Batch `help` calls alone do not verify rendering (Stata ignores them in batch).

`tests/run_documentation_install.do` installed into an isolated PLUS directory,
located both tutorial do-files and both datasets there, executed the installed
tutorials, verified the dataset sizes (200 people and 180 firms), and reached
`DOCUMENTATION_INSTALL_CHECK_COMPLETE`. The package uses capital `F` entries
for documentation and teaching assets so `net install` includes them instead
of treating them as optional `net get` downloads.

The saved datasets are artificial. The searches demonstrate the commands and
do not validate causal identification or a universal optimization budget.

## Experimental GP release 0.3.0

The current Python suite has **99 passing tests**. GP checks cover protected
operations, actual subtree crossover, depth bounds, constant-feature rejection,
fixed balance variables, preserved original exact/caliper/restriction rules,
complexity penalties, retention of the starting baseline, integer/domain
constraints, p-score/SMD/eQQ objectives, ATC/ATE and observation weights,
serial/threaded/static/external-map reproducibility, rollback, outcome blindness,
saved metadata, changed-feature protection, and JSON model records.

The installed GP teaching example ran in **Stata/MP 19** and selected two
expressions with seven nodes. Reusing generated variables and expanded weights
reproduced the effect and pair rows/weights without a new search. The installed
integration harness also covers constrained GP, a restricted design sample,
missing values outside that sample, and a zero-feature result. The existing
Stata integration suite passes with the GP-enabled engine. See
`tests/gp_stata_results.log` and `tests/run_gp_stata.do`.

This is functional verification of an experimental extension. It does not
establish better balance than a fully optimized alternative at an equal
budget, better causal estimation, generalization to new data, or a global
optimum. GP retains the original starting design, not the winner of a separate
full genetic weight search. GP history scores include the complexity penalty;
returned balance and fitness do not.

## Standalone NSGA-II experiment (not part of release 0.3.0)

The source workspace's full suite now has **107 passing tests** after adding
the NSGA-II prototype checks. `examples/nsga2_experiment.py` completed 60 runs
on 15 simulated datasets, asserting 160 actual evaluations for every search.
All algorithms' discovered fronts were checked for nondomination. Results,
selection rules, limitations, and a figure are in `NSGA2_EXPERIMENT.md` and
`examples/nsga2_experiment.json`.

`examples/nsga2_demo.do` ran in Stata/MP 19 and reproduced the prototype's
selected worst SMD and retained focal count through `gm_match` (return code 0
in `tests/nsga2_stata_results.log`). NSGA-II remains a standalone weight-search
prototype; `genmatch, optimizer(nsga2)` is not supported. Release ZIPs were not
changed by this experiment. See the report before interpreting comparisons.

## Public repository packaging

Local runtime logs, temporary test installations, generated plain-text help
renderings, and release ZIPs are excluded from Git. The validation statements
above describe local runs; referenced `.log` files can be regenerated using the
bundled harnesses but are not published. GitHub Actions
(`.github/workflows/tests.yml`) installs the Python package and runs its checks on Linux with Python
3.10, 3.12 and 3.14 for every push and pull request. To reproduce them, run
`python -m unittest discover -s python/tests -v` and
`python python/tools/verify_upstream.py`. Stata checks
require a local licensed installation; the reported runs used Stata/MP 19.
