"""Public interface: GenMatch, gm_match and gm_balance.

Argument names follow ``Matching::GenMatch`` where Python spelling permits it.
Search operators are this project's own, not a reproduction of rgenoud's
stochastic search path. GPL-3.0-only.
"""
from dataclasses import dataclass, field
import numpy as np

from .diagnostics import common_support_mask
from .engine import (MatchingProblem, Matches, Options, QQ_OBJECTIVES,
                     balance_table, effect)


@dataclass
class GenMatchResult:
    """Result of :func:`GenMatch` or :func:`gm_match`.

    ``matches`` has one row per pair: treated row, control row (both counted
    from 1, as in R) and pair weight. ``balance`` has one row per balance
    variable and the columns named in ``genmatch.BALANCE_COLUMNS``.
    """
    par: np.ndarray             # distance weights
    Weight_matrix: np.ndarray   # the same on a diagonal, with R's ridge
    matches: np.ndarray
    value: np.ndarray           # objective in its natural direction
    fitness: np.ndarray         # the same, always larger when better
    balance: np.ndarray
    history: np.ndarray
    generations: int
    evaluations: int
    converged: bool
    effect: float | None        # treated minus control, if Y was given
    n_matched: int              # matched focal units
    n_dropped: int              # focal units without an eligible match
    # optimizer="gp" only: formulas, and their values for every row of X
    expressions: list = field(default_factory=list)
    features: np.ndarray | None = None
    _pairs: Matches = field(default=None, repr=False)
    _rows: np.ndarray = field(default=None, repr=False)


def _prepare(Tr, X, BalanceMatrix=None, *, Y=None, estimand="ATT", M=1, weights=None,
             pop_size=100, max_generations=100, wait_generations=4,
             hard_generation_limit=False, starting_values=None,
             fit_func="pvals", MemoryMatrix=True, exact=None, caliper=None,
             replace=True, ties=True, CommonSupport=False,
             nboots=0, ks=True, ks_method="auto", distance_tolerance=1e-5,
             tolerance=None, min_weight=0, max_weight=1000, Domains=None,
             paired=True, loss=1, data_type_integer=False, restrict=None,
             seed=12345, optimizer="genetic", mutation=.20, de_scale=.8,
             de_crossover=.7, gp_features=2, gp_depth=3, gp_penalty=.001,
             workers=1, **unsupported):
    """Check the arguments; return the problem, kept rows, Y and starting values."""
    if unsupported:
        raise TypeError("unsupported GenMatch argument(s): " + ", ".join(sorted(unsupported)))
    objective = "custom" if callable(fit_func) else fit_func
    if objective not in ("pvals", "custom") + QQ_OBJECTIVES + ("smd",):
        raise ValueError("fit_func must be pvals, an eQQ objective, smd, or a callable")
    if callable(loss):
        loss_name = "custom"
    elif loss in (1, 2):
        loss_name = ("lexical", "max")[loss-1]
    else:
        raise ValueError("loss must be 1, 2, or a callable")
    options = Options(estimand=str(estimand).upper(), m=M, replacement=replace,
                      ties=ties, distance_tolerance=distance_tolerance,
                      numerical_tolerance=(np.sqrt(np.finfo(float).eps) if tolerance is None
                                           else tolerance),
                      ks=ks, paired=paired, objective=objective, loss=loss_name,
                      population=pop_size, generations=max_generations, wait=wait_generations,
                      min_weight=min_weight, max_weight=max_weight, mutation=mutation,
                      seed=seed, nboots=nboots, ks_method=ks_method, optimizer=optimizer,
                      integer=data_type_integer, memory=MemoryMatrix,
                      hard_generation_limit=hard_generation_limit, workers=workers,
                      de_scale=de_scale, de_crossover=de_crossover, gp_features=gp_features,
                      gp_depth=gp_depth, gp_penalty=gp_penalty)
    X, Tr = np.asarray(X, dtype=float), np.asarray(Tr, dtype=float)
    X = X[:, None] if X.ndim == 1 else X
    Y = None if Y is None else np.asarray(Y, dtype=float)
    if Y is not None and Y.shape != (len(X),):
        raise ValueError("Y must have one value per row of X")
    rows = np.arange(len(X))
    if CommonSupport:
        # restrict and the returned matches keep the caller's row numbers.
        keep = common_support_mask(X, Tr, distance_tolerance)
        rows = np.flatnonzero(keep)
        X, Tr = X[keep], Tr[keep]
        Y = None if Y is None else Y[keep]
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
    return problem, rows, Y, starting_values


def _result(problem, rows, Y, w, matches, balance, fitness, **search):
    if balance is None:
        raise ValueError("fewer than two focal observations were matched")
    opt = problem.options
    # As in R, Weight_matrix includes the ridge used for matching; par does not.
    ridge = opt.numerical_tolerance if w.min() < opt.numerical_tolerance else 0.0
    return GenMatchResult(
        par=w, Weight_matrix=np.diag(w + ridge),
        matches=np.column_stack((rows[matches.treated] + 1, rows[matches.control] + 1,
                                 matches.weight)),
        value=-fitness if opt.objective in ("custom",) + QQ_OBJECTIVES else fitness,
        fitness=fitness, balance=balance,
        # The outcome is used only here, after the design is final.
        effect=None if Y is None else effect(Y, matches),
        n_matched=matches.n_anchors, n_dropped=len(matches.dropped),
        _pairs=matches, _rows=rows, **search)


def GenMatch(Tr, X, BalanceMatrix=None, **options):
    """Search for distance weights that balance ``BalanceMatrix`` after matching.

    ``Tr`` is 0/1, ``X`` the matching variables (one column each) and
    ``BalanceMatrix`` the variables to balance, ``X`` if omitted. Options:

    Y : outcome; adds the matched difference as ``effect``. Never used in the search.
    estimand ("ATT"), M (1), weights, exact, caliper, replace (True), ties (True),
    CommonSupport (False), restrict, distance_tolerance (1e-5), tolerance :
        matching rules, with the same meanings as in R GenMatch.
    fit_func ("pvals") : also "smd", the eQQ names such as "qqmean.max", or a
        callable ``f(matches, balance_matrix)`` to minimize.
    loss (1) : 1 lexical, 2 worst value only, or a callable of the p-values to maximize.
    ks (True), ks_method ("auto"), nboots (0), paired (True) : balance scores.
    optimizer ("genetic") : also "de", "random" or "gp" (genetic programming).
    pop_size (100), max_generations (100), wait_generations (4),
    hard_generation_limit (False), starting_values, min_weight (0), max_weight (1000),
    Domains, data_type_integer (False), MemoryMatrix (True), seed (12345), workers (1),
    mutation (.2), de_scale (.8), de_crossover (.7), gp_features (2), gp_depth (3),
    gp_penalty (.001) : search settings.

    rgenoud-only arguments raise TypeError instead of being ignored.
    """
    problem, rows, Y, start = _prepare(Tr, X, BalanceMatrix, **options)
    r = problem.optimize(start)
    search = dict(history=r.history, generations=r.generations, evaluations=r.evaluations,
                  converged=r.converged)
    if problem.options.optimizer == "gp":
        from .gp import expression
        names = ["x" + str(j+1) for j in range(problem.x.shape[1])]
        features = np.full((len(np.asarray(Tr)), len(r.trees)), np.nan)
        features[rows] = r.feature_values
        search.update(expressions=[expression(t, names) for t in r.trees], features=features)
        problem = r.problem
    return _result(problem, rows, Y, r.weights, r.matches, r.balance, r.fitness, **search)


def gm_match(Tr, X, Weight, BalanceMatrix=None, **options):
    """Match with given distance weights, without a search.

    ``Weight`` is one weight per column of ``X`` or a diagonal matrix, such as
    ``result.par`` from :func:`GenMatch`. Use the same matching options and seed
    as the search. Takes the options of :func:`GenMatch`; search settings have
    no effect. After ``optimizer="gp"``, match on
    ``np.column_stack((X, result.features))``.
    """
    if options.get("optimizer") == "gp":
        raise ValueError('add the saved features to X instead of using optimizer="gp"')
    problem, rows, Y, _ = _prepare(Tr, X, BalanceMatrix, **options)
    w, k = np.asarray(Weight, dtype=float), problem.x.shape[1]
    if w.shape == (k, k):
        if not np.array_equal(w, np.diag(np.diag(w))):
            raise ValueError("Weight must be a vector or a diagonal matrix")
        w = np.diag(w).copy()
    elif w.shape != (k,):
        raise ValueError("Weight must have one value per column of X")
    matches, balance, fitness = problem.evaluate(w)
    worst = np.nan if fitness is None else fitness[0]
    return _result(problem, rows, Y, w, matches, balance, fitness, generations=0, evaluations=1,
                   converged=False, history=np.array([[0, worst, matches.n_anchors, 1]]))


def gm_balance(result, Tr, BalanceMatrix, *, weights=None, ks=True, ks_method="auto",
               nboots=0, paired=True, seed=12345):
    """Balance table for any variables, before and after the matches in ``result``.

    Give the same rows, in the same order, as when matching; repeat ``weights``
    if observation weights were used then.
    """
    options = Options(ks=ks, ks_method=ks_method, nboots=nboots, paired=paired, seed=seed)
    options.validate()
    Tr, B = np.asarray(Tr, dtype=float), np.asarray(BalanceMatrix, dtype=float)
    B = B[:, None] if B.ndim == 1 else B
    if Tr.ndim != 1 or len(B) != len(Tr) or len(Tr) <= result._rows.max():
        raise ValueError("Tr and BalanceMatrix must have the rows used for matching")
    rows, pairs = result._rows, result._pairs
    Tr, B = Tr[rows], B[rows]
    if not (Tr[pairs.treated] == 1).all() or not (Tr[pairs.control] == 0).all():
        raise ValueError("Tr does not agree with the matches; were rows reordered?")
    weights = None if weights is None else np.asarray(weights, dtype=float)[rows]
    return balance_table(B, Tr, pairs, options, weights)
