"""Python API for the GenMatch-compatible matching core.

The public names deliberately follow ``Matching::GenMatch`` where Python
spelling permits it.  Search operators remain this project's implementations,
not a reproduction of rgenoud's stochastic search path.
"""
from dataclasses import dataclass
import numpy as np

from gm_diagnostics import common_support_mask
from gm_engine import MatchingProblem, Options, QQ_OBJECTIVES


@dataclass
class GenMatchResult:
    """Result of :func:`GenMatch` with R-style attribute names."""
    par: np.ndarray
    Weight_matrix: np.ndarray
    matches: np.ndarray
    value: np.ndarray
    fitness: np.ndarray
    balance: np.ndarray
    history: np.ndarray
    generations: int
    evaluations: int
    converged: bool


def GenMatch(Tr, X, BalanceMatrix=None, *, estimand="ATT", M=1, weights=None,
             pop_size=100, max_generations=100, wait_generations=4,
             hard_generation_limit=False, starting_values=None,
             fit_func="pvals", MemoryMatrix=True, exact=None, caliper=None,
             replace=True, ties=True, CommonSupport=False,
             nboots=0, ks=True, ks_method="auto", distance_tolerance=1e-5,
             tolerance=None, min_weight=0, max_weight=1000, Domains=None,
             paired=True, loss=1, data_type_integer=False, restrict=None,
             seed=12345, optimizer="genetic", mutation=.20, workers=1,
             **unsupported):
    """Optimize diagonal matching weights.

    ``Tr``, ``X``, ``BalanceMatrix``, ``estimand``, ``M``, ``weights``,
    ``exact``, ``caliper``, ``replace``, ``ties``, ``Domains``, and the
    supported balance objectives use the same meanings as R GenMatch.  This
    function intentionally rejects rgenoud-only controls rather than silently
    accepting options whose behavior cannot be reproduced.

    ``fit_func`` accepts ``pvals`` and the six eQQ names, or a Python callable
    ``callable(matches, balance_matrix)`` returning a scalar/vector to
    minimize.  Set ``optimizer`` to ``genetic``, ``de``, ``random``, or ``gp``.
    """
    if unsupported:
        raise TypeError("unsupported GenMatch argument(s): " + ", ".join(sorted(unsupported)))
    objective = "custom" if callable(fit_func) else fit_func
    if objective not in ("pvals", "custom") + QQ_OBJECTIVES + ("smd",):
        raise ValueError("fit_func must be pvals, an eQQ objective, smd, or a callable")
    if loss == 1:
        loss_name = "lexical"
    elif loss == 2:
        loss_name = "max"
    elif callable(loss):
        loss_name = "custom"
    else:
        raise ValueError("loss must be 1, 2, or a callable")
    numerical_tolerance = (np.sqrt(np.finfo(float).eps) if tolerance is None else tolerance)
    options = Options(estimand=str(estimand).upper(), m=M, replacement=replace,
                      ties=ties, distance_tolerance=distance_tolerance,
                      numerical_tolerance=numerical_tolerance, ks=ks, paired=paired,
                      objective=objective, loss=loss_name, population=pop_size,
                      generations=max_generations, wait=wait_generations,
                      min_weight=min_weight, max_weight=max_weight, mutation=mutation,
                      seed=seed, nboots=nboots, ks_method=ks_method, optimizer=optimizer,
                      integer=data_type_integer, memory=MemoryMatrix,
                      hard_generation_limit=hard_generation_limit, workers=workers)
    X, Tr = np.asarray(X, dtype=float), np.asarray(Tr, dtype=float)
    X = X[:, None] if X.ndim == 1 else X
    rows = np.arange(len(X))
    if CommonSupport:
        # restrict and the returned matches keep the caller's row numbers.
        keep = common_support_mask(X, Tr, distance_tolerance)
        rows = np.flatnonzero(keep)
        X, Tr = X[keep], Tr[keep]
        BalanceMatrix = None if BalanceMatrix is None else np.asarray(BalanceMatrix)[keep]
        weights = None if weights is None else np.asarray(weights)[keep]
        if restrict is not None:
            local = {row + 1: i + 1 for i, row in enumerate(rows)}
            restrict = np.array([[local[i], local[j], d] for i, j, d in np.asarray(restrict)
                                 if i in local and j in local]).reshape(-1, 3)
    if Domains is not None and starting_values is not None:
        # R moves only out-of-bounds starting values, to the rounded midpoint.
        bounds, start = np.asarray(Domains, dtype=float), np.array(starting_values, dtype=float)
        if bounds.shape == (len(start), 2):
            outside = (start < bounds[:, 0]) | (start > bounds[:, 1])
            middle = np.clip(np.round(bounds.mean(axis=1)), bounds[:, 0], bounds[:, 1])
            starting_values = np.where(outside, middle, start)
    problem = MatchingProblem(X, Tr, BalanceMatrix, options, exact, caliper,
                              observation_weights=weights, restrict=restrict,
                              domains=Domains,
                              fit_function=fit_func if callable(fit_func) else None,
                              loss_function=loss if callable(loss) else None)
    result = problem.optimize(starting_values)
    if result.balance is None:
        raise ValueError("no valid matching solution was found")
    matches = np.column_stack((rows[result.matches.treated] + 1,
                               rows[result.matches.control] + 1,
                               result.matches.weight))
    raw_value = (-result.fitness if objective in ("custom",) + QQ_OBJECTIVES
                 else result.fitness)
    # As in R, Weight_matrix includes the ridge used for matching; par does not.
    ridge = numerical_tolerance if result.weights.min() < numerical_tolerance else 0.0
    return GenMatchResult(result.weights, np.diag(result.weights + ridge), matches,
                          raw_value, result.fitness, result.balance,
                          result.history, result.generations,
                          result.evaluations, result.converged)
