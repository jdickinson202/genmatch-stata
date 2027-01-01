# NSGA-II matching experiment

NSGA-II found useful trade-offs, but these runs do not justify replacing the
existing optimizers. It remains a standalone weight-search prototype, the
`gm_nsga2` command in this repository; it is not installed with the package and is
not an accepted value of `optimizer()`. Since 0.6.0 it runs in Mata. The results
below were produced by the original Python version, now in `tests/python_reference/`.

The implementation uses nondominated sorting, crowding distance, binary
rank/crowding tournaments, an elitist parent/offspring union, simulated binary
crossover, and bounded polynomial mutation. It searches covariate distance
weights, not GP expression trees. Method reference:
[Deb et al. (2002)](https://doi.org/10.1109/4235.996017).

## What was tested

- 15 generated datasets: five per scenario, with 96 people (48 treated and
  48 controls), three matching variables, and five fixed balance variables.
- Four searches: genetic, differential evolution, random, and NSGA-II.
- 60 runs, each with exactly **160 actual candidate evaluations**: population
  16, nine generations after the initial population. Caching and early stopping
  were disabled for the comparison. Evaluation count assertions passed.
- Objectives: minimize worst absolute SMD, dropped focal fraction, and RMS
  covariate gap. The RMS gap is on the same original standardized covariate
  scale for every candidate. Measuring candidates' own weighted distances
  would improperly reward merely shrinking all their weights.
- Scenarios: replacement without calipers; no replacement with one-SD calipers;
  and a larger treatment/control covariate shift with .8-SD calipers.
- An archive of all discovered nondominated points was collected for **every**
  algorithm, not only NSGA-II. Equal metric points were deduplicated.
- The same outcome-independent final-selection rule was applied to all archives:
  minimize worst SMD among designs retaining at least 80% of treated people,
  break ties using RMS gap then retention. If none meets 80%, maximize retention
  first. Native single-objective choices are separately retained in the JSON.

## Results

The following are means over five datasets per scenario, using that common
selection rule. Lower SMD is better; retention must be read alongside it.

| Scenario | Search | Worst absolute SMD | Retained | Mean archive size |
|---|---|---:|---:|---:|
| replacement | genetic | 0.059 | 100.0% | 10.4 |
| replacement | de | 0.061 | 100.0% | 13.0 |
| replacement | random | 0.068 | 100.0% | 10.4 |
| replacement | nsga2 | 0.073 | 100.0% | 10.8 |
| constrained | genetic | 0.201 | 79.6% | 10.2 |
| constrained | de | 0.209 | 80.4% | 11.2 |
| constrained | random | 0.181 | 79.2% | 12.0 |
| constrained | nsga2 | 0.218 | 79.6% | 9.8 |
| poor_overlap | genetic | 0.199 | 62.9% | 9.6 |
| poor_overlap | de | 0.220 | 63.3% | 9.6 |
| poor_overlap | random | 0.202 | 62.5% | 10.6 |
| poor_overlap | nsga2 | 0.195 | 62.1% | 7.6 |

NSGA-II produced 4 to 16 distinct nondominated points per run. It had worse mean
selected SMD than genetic search in the replacement and constrained cases.
Its slightly smaller SMD in the poor-overlap case came with lower retention.
No search met the 80% target in any of the five poor-overlap datasets; the
selection rule used its retention fallback. In the constrained case, each
algorithm met the target on three of five datasets.

The JSON also reports normalized three-objective hypervolume: larger values
mean the discovered archive covers more of the improvement region within the
fixed reference box (SMD=2, dropped fraction=1, RMS gap=3). Genetic search had
the highest mean hypervolume with replacement; DE had the highest in the other
two scenarios. This reference-dependent measure does not establish causal
validity or a universally better optimizer.

One NSGA-II run makes the practical trade-off clear (constrained case, seed 701):

| Design | Worst absolute SMD | Treated retained | RMS gap |
|---|---:|---:|---:|
| Lowest SMD discovered | 0.058 | 70.8% | 0.451 |
| Selected under 80% rule | 0.176 | 81.2% | 0.429 |

![Trade-offs and comparison](examples/nsga2_tradeoffs.png)

## Verification and reproduction

The full suite has **107 passing Python tests**, including dominance checked
against an independent brute-force calculation, crowding/extreme preservation,
hypervolume against a box-union calculation, bounds/integer support,
reproducibility, scale-independent distance scoring, fixed evaluation counts,
and retained no-replacement/caliper rules. Each experimental frontier was
checked against all evaluated designs for nondomination.

`examples/nsga2_demo.do` ran in **Stata/MP 19**. It generated a trade-off table,
selected a design under the 80% rule, and made its matches using `gm_match`.
Assertions confirmed that Stata reproduced its selected worst SMD and matched
count. Log: `tests/nsga2_stata_results.log` (return code 0). It remains a source-
workspace demonstration; it is not an installed optimizer backend.

From the workspace:

```powershell
C:/Python314/python.exe tests/python_reference/nsga2_experiment.py
C:/Python314/python.exe -m unittest discover -s tests/python_reference -q
```

In Stata:

```stata
* with the repository root as the working directory
adopath ++ "`c(pwd)'"
do "examples/nsga2_demo.do"
```

Full results: `examples/nsga2_experiment.json`; summary:
`examples/nsga2_experiment.csv`; figure: `examples/nsga2_tradeoffs.png` and PDF.

## Interpretation

An archive of trade-off designs looks useful here. The existing searches can
also supply such an archive; NSGA-II is not required merely to display one.
I would keep the current default and investigate a Pareto-results interface
before promoting this NSGA-II implementation as a replacement optimizer.

This small experiment uses one paired algorithm seed per independently
simulated dataset, a short budget, fixed weight bounds, one selection rule,
and disabled caching. Other budgets, mutation settings, objective definitions,
row orders, and datasets can change the result. GP complexity was not searched;
this prototype optimizes ordinary weights only. No outcomes were supplied to
the searches, and no treatment-effect accuracy or inferential coverage was
benchmarked. Discovered nondominated points are not proven globally Pareto-
optimal designs.
