# Examples

Start with `help genmatch` in Stata. All three help files have complete,
copyable examples that do not need an internet connection.

- `../genmatch_tutorial.do`: eight worked examples, using simulated job training
  and Stata's built-in auto data. Available through `findfile` after net install.
- `../genmatch_training.dta`: labeled simulated job-training data (200 people).
  The tutorial generates the same initial observations from seed 2026.
- `../genmatch_firms.do` and `../genmatch_firms.dta`: 180 simulated firms,
  region dummies, exact matching, and a subgroup comparison; available after install.
- `../genmatch_gp.do`: experimental expression-tree genetic programming, saving
  formulas and weights, and reproducing matches without another search.
- `demo.do`: a second simulation with 240 observations, correlated covariates,
  nonlinear balance terms, and a treatment coefficient of 2. This older example
  uses `clear all`; save your work before running it.
- `documentation_check.do`: developer harness for the help examples. Its paths
  are specific to this workspace and are not needed to run the tutorial.
- `custom_fitness.do`: custom scoring functions for `fitfunction()` and
  `lossfunction()`, written in Mata.

The tutorials have small optimization budgets for speed. These are not claims
about adequate search budgets, valid causal identification, or optimizer superiority.

## NSGA-II experiment (source workspace only)

`../tests/python_reference/nsga2_experiment.py` compares four searches on 15 simulated datasets, at
160 actual matching evaluations per run. `nsga2_experiment.json` and `.csv`
contain the full and summarized results. `nsga2_demo.do` uses the standalone
`gm_nsga2` command to build a Pareto table and then creates the selected matches through
Stata's `gm_match`. The report is `../NSGA2_EXPERIMENT.md`.

This prototype searches ordinary distance weights, not GP expressions, and is
not yet a value accepted by `genmatch, optimizer()`. Existing release ZIPs have
not been rebuilt to include it. `plot_nsga2_experiment.py`, in the same folder, recreates the saved
figure from JSON and requires Matplotlib only for plotting.
