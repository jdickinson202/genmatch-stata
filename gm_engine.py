"""Local numerical engine for genmatch-stata. Independent of R and of Stata.

Copyright (C) 2026 genmatch-stata contributors. GPL-3.0-only.
See COMPATIBILITY.md for deliberate differences from Matching::GenMatch.
"""
from dataclasses import dataclass
import hashlib
import numpy as np
from scipy import stats
from concurrent.futures import ThreadPoolExecutor

QQ_OBJECTIVES = ("qqmean.mean", "qqmean.max", "qqmedian.median",
                 "qqmedian.mean", "qqmedian.max", "qqmax.mean", "qqmax.max")


@dataclass(frozen=True)
class Options:
    estimand: str = "ATT"
    m: int = 1
    replacement: bool = True
    ties: bool = True
    distance_tolerance: float = 1e-5
    numerical_tolerance: float = np.sqrt(np.finfo(float).eps)
    ks: bool = True
    paired: bool = True
    objective: str = "pvals"
    loss: str = "lexical"
    population: int = 100
    generations: int = 100
    wait: int = 4
    min_weight: float = 0.0
    max_weight: float = 1000.0
    mutation: float = 0.20
    seed: int = 12345
    nboots: int = 0
    ks_method: str = "asymptotic"
    optimizer: str = "genetic"
    integer: bool = False
    memory: bool = True
    hard_generation_limit: bool = True
    workers: int = 1
    load_balance: bool = True
    de_scale: float = 0.8
    de_crossover: float = 0.7
    gp_features: int = 2
    gp_depth: int = 3
    gp_penalty: float = 0.001

    def validate(self):
        if self.estimand not in ("ATT", "ATC", "ATE"):
            raise ValueError("estimand must be ATT, ATC, or ATE")
        for key in ("m", "population", "generations", "wait", "seed", "nboots", "workers"):
            v = getattr(self, key)
            if not isinstance(v, (int, np.integer)) or v < (0 if key in ("seed", "nboots") else 1):
                raise ValueError(key + " must be an integer in its allowed range")
        if self.population < 4:
            raise ValueError("population must be at least 4")
        if self.objective not in ("pvals", "smd", "custom") + QQ_OBJECTIVES or self.loss not in ("lexical", "max", "custom"):
            raise ValueError("invalid objective or loss")
        if self.optimizer not in ("genetic", "de", "random", "gp"):
            raise ValueError("optimizer must be genetic, de, random, or gp")
        for name, upper in (("gp_features", 10), ("gp_depth", 6)):
            value = getattr(self, name)
            if not isinstance(value, (int, np.integer)) or not 1 <= value <= upper:
                raise ValueError(name + " must be an integer between 1 and " + str(upper))
        if not np.isfinite(self.gp_penalty) or self.gp_penalty < 0:
            raise ValueError("gp_penalty must be finite and nonnegative")
        if self.ks_method not in ("asymptotic", "auto", "exact"):
            raise ValueError("ks_method must be asymptotic, auto, or exact")
        if self.loss == "custom" and self.objective != "pvals":
            raise ValueError("custom loss applies only to the pvals objective")
        if not np.isfinite(self.de_scale) or not 0 < self.de_scale < 2:
            raise ValueError("de_scale must be between zero and two")
        if not np.isfinite(self.de_crossover) or not 0 <= self.de_crossover <= 1:
            raise ValueError("de_crossover must be between zero and one")
        for key in ("distance_tolerance", "numerical_tolerance", "min_weight", "max_weight", "mutation"):
            if not np.isfinite(getattr(self, key)):
                raise ValueError(key + " must be finite")
        if self.distance_tolerance < 0 or self.numerical_tolerance <= 0:
            raise ValueError("tolerances must be nonnegative/positive respectively")
        if not 0 <= self.min_weight < self.max_weight:
            raise ValueError("require 0 <= minweight < maxweight")
        if not 0 <= self.mutation <= 1:
            raise ValueError("mutation must be between zero and one")


@dataclass
class Matches:
    treated: np.ndarray
    control: np.ndarray
    anchor: np.ndarray
    weight: np.ndarray
    distance: np.ndarray  # squared distance in standardized covariates
    dropped: np.ndarray

    @property
    def n_anchors(self):
        return len(np.unique(self.anchor))


@dataclass
class Result:
    weights: np.ndarray
    matches: Matches
    balance: np.ndarray
    fitness: np.ndarray
    history: np.ndarray
    generations: int
    evaluations: int
    converged: bool


def _matrix(x, name):
    x = np.asarray(x, dtype=float)
    if x.ndim == 1:
        x = x[:, None]
    if x.ndim != 2 or x.shape[1] == 0 or not np.isfinite(x).all():
        raise ValueError(name + " must be a finite numeric matrix with at least one column")
    return x


def weighted_moments(x, w):
    """Frequency-weight moments with a population variance."""
    x = np.asarray(x)
    mean = np.average(x, axis=0, weights=w)
    var = np.average((x - mean) ** 2, axis=0, weights=w)
    return mean, var


def paired_pvalue(t, c, w, paired=True):
    """Matching's Mt.test.pvalue / Mt.test.unpaired.pvalue formulas.

    The paired formula deliberately uses the R implementation's population
    variance / sum(weights), not scipy.stats.ttest_rel's sample correction.
    """
    n = float(np.sum(w))
    if n <= 1:
        return 0.0  # insufficient information is never rewarded
    if paired:
        mean, var = weighted_moments(t - c, w)
        se2, df = var / n, n - 1
    else:
        mt, vt = weighted_moments(t, w)
        mc, vc = weighted_moments(c, w)
        mean = mt - mc
        a, b = vt / (n - 1), vc / (n - 1)
        se2 = a + b
        df = se2**2 / ((a*a + b*b) / (n-1)) if se2 else n-1
    if se2 <= 0:
        return 1.0 if mean == 0 else 0.0
    return float(2 * stats.t.sf(abs(mean) / np.sqrt(se2), df))


def ks_measure(t, c, method="asymptotic"):
    """Unweighted expanded-row KS, following GenBalance's input convention.

    R's ks.test's default exact/asymptotic choice and SciPy's choices differ;
    always use the asymptotic Kolmogorov survival function here.
    """
    t, c = np.sort(t), np.sort(c)
    if method != "asymptotic":
        result = stats.ks_2samp(t, c, method=method)
        return float(result.statistic), float(result.pvalue)
    vals = np.unique(np.concatenate((t, c)))
    d = np.max(np.abs(np.searchsorted(t, vals, side="right") / len(t)
                      - np.searchsorted(c, vals, side="right") / len(c)))
    en = len(t) * len(c) / (len(t) + len(c))
    return float(d), float(stats.kstwobign.sf(np.sqrt(en) * d))


BALANCE_COLUMNS = ("mean_t_before", "mean_c_before", "smd_before",
                   "mean_t_after", "mean_c_after", "smd_after",
                   "variance_ratio", "paired_t_p", "ks_d", "ks_p")


def balance_table(b, tr, matches, options, observation_weights=None):
    b = _matrix(b, "balance")
    nt, nc = np.sum(tr == 1), np.sum(tr == 0)
    if min(nt, nc) < 2:
        raise ValueError("at least two observations in each treatment group are required")
    ow = np.ones(len(tr)) if observation_weights is None else np.asarray(observation_weights)
    mt, vt = weighted_moments(b[tr == 1], ow[tr == 1])
    mc, vc = weighted_moments(b[tr == 0], ow[tr == 0])
    # Frequency-weight pre-match sample variances, unchanged when all weights = 1.
    vt *= ow[tr == 1].sum() / max(ow[tr == 1].sum()-1, options.numerical_tolerance)
    vc *= ow[tr == 0].sum() / max(ow[tr == 0].sum()-1, options.numerical_tolerance)
    # Fixed, pre-match pooled SD makes before/after SMD comparable.
    scale = np.sqrt((vt + vc) / 2)
    t, c = b[matches.treated], b[matches.control]
    mat = np.full((b.shape[1], len(BALANCE_COLUMNS)), np.nan)
    for j in range(b.shape[1]):
        ma, va = weighted_moments(t[:, j], matches.weight)
        mb, vb = weighted_moments(c[:, j], matches.weight)
        def smd(diff):
            return diff / scale[j] if scale[j] > 0 else (0.0 if diff == 0 else np.sign(diff) * np.inf)
        p = paired_pvalue(t[:, j], c[:, j], matches.weight, options.paired)
        d, kp = (np.nan, np.nan)
        if options.ks and len(np.unique(b[:, j])) > 2:
            d, kp = ks_measure(t[:, j], c[:, j], options.ks_method)
        mat[j] = [mt[j], mc[j], smd(mt[j]-mc[j]), ma, mb,
                  smd(ma-mb), va/vb if vb > 0 else (1 if va == 0 else np.inf), p, d, kp]
    if options.ks and options.nboots > 9:
        from gm_diagnostics import bootstrap_ks_columns
        mat[:, 9] = bootstrap_ks_columns(t, c, b, options.nboots, options.seed)
    return mat


def fitness(balance, b, options, matches=None, fit_function=None, loss_function=None):
    if options.objective == "custom":
        if fit_function is None:
            raise ValueError("objective(custom) requires a fitness callable")
        rr = np.column_stack((matches.treated+1, matches.control+1, matches.weight))
        # GenMatch custom fitness is minimized; internal selection always maximizes.
        f = -np.atleast_1d(np.asarray(fit_function(rr, b), dtype=float))
    elif options.objective in QQ_OBJECTIVES:
        from gm_diagnostics import qqstats
        first, aggregate = options.objective.split(".")
        metric = {"qqmean": "mean", "qqmedian": "median", "qqmax": "max"}[first]
        values = np.array([qqstats(b[matches.treated, j], b[matches.control, j])[metric]
                           for j in range(b.shape[1])])
        if aggregate == "max":
            f = -np.sort(values)[::-1]
        else:
            # qqmedian.mean is the manual's spelling of qqmedian.median.
            f = -np.array([np.median(values) if first == "qqmedian" else np.mean(values)])
    elif options.objective == "smd":
        # Minimize the largest absolute SMD, then the next largest, etc.
        f = -np.sort(np.abs(balance[:, 5]))[::-1]
    else:
        values = list(balance[:, 7])
        if options.ks:
            # R GenBalance duplicates t-p values for binary/constant columns.
            values.extend(balance[j, 9] if len(np.unique(b[:, j])) > 2
                          else balance[j, 7] for j in range(b.shape[1]))
        if options.loss == "custom":
            if loss_function is None:
                raise ValueError("loss(custom) requires a loss callable")
            f = np.atleast_1d(np.asarray(loss_function(np.asarray(values)), dtype=float))
        else:
            f = np.sort(np.asarray(values))
    valid_numbers = not np.isnan(f).any() if options.objective == "smd" else np.isfinite(f).all()
    if f.ndim != 1 or not len(f) or not valid_numbers:
        raise ValueError("fitness must return a nonempty finite scalar or vector")
    return f[:1] if options.loss == "max" and options.objective in ("pvals", "smd") else f


class MatchingProblem:
    """Preprocess once; calculate distances one focal unit at a time.

    Memory is O(n*k), rather than O(n_t*n_c*k). Runtime remains quadratic
    in group sizes for each evaluated candidate, with candidate-result caching.
    """
    def __init__(self, x, tr, balance=None, options=None, exact=None, caliper=None,
                 observation_weights=None, restrict=None, domains=None,
                 fit_function=None, loss_function=None):
        self.options = options or Options()
        self.options.validate()
        self.x = _matrix(x, "X")
        self.tr = np.asarray(tr, dtype=float)
        n, k = self.x.shape
        if self.tr.shape != (n,) or not np.isin(self.tr, [0, 1]).all():
            raise ValueError("treatment must be a length-N vector containing only zero and one")
        if min(np.sum(self.tr == 0), np.sum(self.tr == 1)) < 2:
            raise ValueError("at least two observations in each treatment group are required")
        self.b = self.x if balance is None else _matrix(balance, "balance")
        if self.b.shape[0] != n:
            raise ValueError("X and balance must have equal row counts")
        self.observation_weights = np.ones(n) if observation_weights is None else np.asarray(observation_weights, dtype=float)
        ow = self.observation_weights
        if ow.shape != (n,) or not np.isfinite(ow).all() or (ow <= 0).any():
            raise ValueError("observation weights must be a finite positive length-N vector")
        mean, variance = weighted_moments(self.x, ow)
        sd = np.sqrt(variance * n / (n-1))
        if (sd <= self.options.numerical_tolerance).any():
            raise ValueError("matching covariates must have positive variance; remove constant columns")
        self.z = (self.x - mean) / sd
        self.exact = np.zeros(k, dtype=bool) if exact is None else np.asarray(exact, dtype=bool)
        if self.exact.shape != (k,):
            raise ValueError("exact mask must have one entry per matching covariate")
        self.raw_caliper = np.full(k, np.inf)
        if caliper is not None:
            cp = np.asarray(caliper, dtype=float)
            if cp.ndim == 0 or cp.size == 1:
                cp = np.full(k, float(cp.ravel()[0]))
            if cp.shape != (k,) or np.isnan(cp).any() or (cp < 0).any():
                raise ValueError("caliper must be a nonnegative scalar or length-K vector")
            # GenMatch's unweighted enforced caliper uses population SD.
            # Upstream uses a weighted mean but an unweighted squared-deviation
            # numerator, divided by sum(weights); preserve this unusual formula.
            self.raw_caliper = cp * np.sqrt(np.sum((self.x-mean)**2, axis=0)/ow.sum())
        self.raw_caliper[self.exact] = self.options.distance_tolerance
        est = self.options.estimand
        self.anchors = np.flatnonzero(self.tr == (1 if est == "ATT" else 0)) if est != "ATE" else np.arange(n)
        if est == "ATE":
            max_m = min(ow[self.tr == 0].sum(), ow[self.tr == 1].sum())
        else:
            max_m = ow[self.tr != (1 if est == "ATT" else 0)].sum()
        if self.options.m > max_m:
            raise ValueError("m exceeds the available comparison group size")
        self.controls = {v: np.flatnonzero(self.tr != v) for v in (0, 1)}
        # Fixed seeded priorities keep all candidate evaluations reproducible.
        self.priority = np.random.default_rng(self.options.seed).random(n)
        self.restrictions = {}
        if restrict is not None:
            restrictions = np.asarray(restrict, dtype=float)
            if restrictions.ndim != 2 or restrictions.shape[1] != 3 or not np.isfinite(restrictions).all():
                raise ValueError("restrict must be a finite three-column matrix (i, j, distance)")
            for i, j, distance in restrictions:
                if i != int(i) or j != int(j) or not (1 <= i <= n and 1 <= j <= n) or i == j:
                    raise ValueError("restriction indices must be distinct 1-based observation numbers")
                self.restrictions[int(i)-1, int(j)-1] = distance
                self.restrictions[int(j)-1, int(i)-1] = distance
        self.domains = np.tile([self.options.min_weight, self.options.max_weight], (k, 1)) if domains is None else np.asarray(domains, dtype=float)
        if self.domains.shape != (k, 2) or not np.isfinite(self.domains).all() or (self.domains[:, 0] < 0).any() or (self.domains[:, 0] > self.domains[:, 1]).any() or self.domains[:, 1].max() <= 0:
            raise ValueError("domains must be a finite K-by-2 matrix with 0 <= lower <= upper and a positive upper bound")
        if self.options.integer and (np.ceil(self.domains[:, 0]) > np.floor(self.domains[:, 1])).any():
            raise ValueError("each integer domain must contain an integer")
        self.fit_function, self.loss_function = fit_function, loss_function
        if self.options.objective == "custom" and not callable(fit_function):
            raise ValueError("objective(custom) requires a fitness callable")
        if self.options.loss == "custom" and not callable(loss_function):
            raise ValueError("loss(custom) requires a loss callable")

    def match(self, weights):
        w = np.asarray(weights, dtype=float)
        k = self.x.shape[1]
        if w.shape != (k,) or not np.isfinite(w).all() or (w < 0).any() or not (w > 0).any():
            raise ValueError("weights must be a finite nonnegative length-K vector, with a positive entry")
        # Same ridge convention as R GenMatch: add tolerance to all diagonal
        # entries if the smallest weight is below numerical tolerance.
        if w.min() < self.options.numerical_tolerance:
            w = w + self.options.numerical_tolerance
        t, c, a, pw, ds, dropped = [], [], [], [], [], []
        used = np.zeros(len(self.tr), dtype=bool)
        opt = self.options
        for i in self.anchors:
            candidates = self.controls[self.tr[i]]
            if not opt.replacement:
                candidates = candidates[~used[candidates]]
            if len(candidates):
                rawdiff = np.abs(self.x[candidates] - self.x[i])
                candidates = candidates[np.all(rawdiff <= self.raw_caliper, axis=1)]
            if self.observation_weights[candidates].sum() < opt.m:
                dropped.append(i)
                continue
            delta = self.z[candidates] - self.z[i]
            dist = (delta * delta) @ w
            for pos, j in enumerate(candidates):
                restriction = self.restrictions.get((i, j))
                if restriction is not None:
                    dist[pos] = np.inf if restriction < 0 else restriction
            valid = np.isfinite(dist)
            candidates, dist = candidates[valid], dist[valid]
            if self.observation_weights[candidates].sum() < opt.m:
                dropped.append(i)
                continue
            order = np.argsort(dist, kind="stable")
            cumulative = np.cumsum(self.observation_weights[candidates[order]])
            cutoff = dist[order[np.searchsorted(cumulative, opt.m)]]
            if opt.ties and opt.replacement:
                chosen = np.flatnonzero(dist <= cutoff + opt.distance_tolerance)
            else:
                # Keep all strictly nearer neighbors, fill only the boundary
                # from a fixed random priority. No jitter changes distances.
                strict = np.flatnonzero(dist < cutoff - opt.distance_tolerance)
                boundary = np.flatnonzero((dist >= cutoff-opt.distance_tolerance)
                                          & (dist <= cutoff+opt.distance_tolerance))
                boundary = boundary[np.argsort(self.priority[candidates[boundary]], kind="stable")]
                remaining = opt.m - self.observation_weights[candidates[strict]].sum()
                take = np.searchsorted(np.cumsum(self.observation_weights[candidates[boundary]]), remaining) + 1 if remaining > 0 else 0
                chosen = np.r_[strict, boundary[:take]]
            picked = candidates[chosen]
            for j, dj in zip(picked, dist[chosen]):
                t.append(i if self.tr[i] == 1 else j)
                c.append(j if self.tr[i] == 1 else i)
                a.append(i)
                pw.append(self.observation_weights[i] * self.observation_weights[j] / self.observation_weights[picked].sum())
                ds.append(dj)
            if not opt.replacement:
                used[picked] = True
        return Matches(np.asarray(t, dtype=int), np.asarray(c, dtype=int),
                       np.asarray(a, dtype=int), np.asarray(pw), np.asarray(ds),
                       np.asarray(dropped, dtype=int))

    def evaluate(self, weights):
        matches = self.match(weights)
        if matches.n_anchors < 2:
            return matches, None, None
        bal = balance_table(self.b, self.tr, matches, self.options, self.observation_weights)
        return matches, bal, fitness(bal, self.b, self.options, matches, self.fit_function, self.loss_function)

    def _score_candidate(self, weights):
        """Bound method can be pickled by an external process/cluster mapper."""
        matches, _, f = self.evaluate(weights)
        coverage = matches.n_anchors if not self.options.replacement else 0
        return (coverage, *f) if f is not None else (-1,)

    def optimize(self, starting=None, progress=None, evaluation_progress=None, map_function=None,
                 population_progress=None):
        if self.options.optimizer == "gp":
            from gm_gp import GeneticProgram
            return GeneticProgram(self).optimize(starting, progress, evaluation_progress,
                                                 map_function, population_progress)
        opt, k = self.options, self.x.shape[1]
        low, high = self.domains[:, 0].copy(), self.domains[:, 1].copy()
        if opt.integer:
            low, high = np.ceil(low), np.floor(high)
        start = np.ones(k) if starting is None else np.asarray(starting, dtype=float)
        if start.shape != (k,) or not np.isfinite(start).all() or (start < low).any() or (start > high).any() or not (start > 0).any():
            raise ValueError("starting weights must be within the search bounds and not all zero")
        if opt.integer and (start != np.round(start)).any():
            raise ValueError("starting weights must be integers for integer search")
        rng = np.random.default_rng(opt.seed)
        def repair(w):
            w = np.clip(w, low, high)
            if opt.integer:
                w = np.round(w)
            if not (w > 0).any():
                positive = np.flatnonzero(high > 0)
                if not len(positive):
                    raise ValueError("domains permit no positive weights")
                j = rng.choice(positive)
                w[j] = high[j]
            return w
        def random_candidate():
            w = rng.uniform(low, high)
            if opt.integer:
                w = np.array([rng.integers(int(a), int(b)+1) for a, b in zip(low, high)], dtype=float)
            return repair(w)
        pop = np.array([random_candidate() for _ in range(opt.population)])
        pop[0] = start
        cache, history = {}, []
        best_key, best_w, best_data = None, None, None
        stale, evaluations, gen, fitness_size = 0, 0, 0, None
        def score_population(candidates, mapper):
            nonlocal evaluations, fitness_size
            keys = [w.tobytes() for w in candidates]
            if opt.memory:
                pending = {}
                for key, w in zip(keys, candidates):
                    if key not in cache:
                        pending.setdefault(key, w)
                values = list(mapper(self._score_candidate, pending.values()))
                cache.update(zip(pending, values))
                scores = [cache[key] for key in keys]
            else:
                values = list(mapper(self._score_candidate, candidates))
                scores = values
            evaluations += len(values)
            for score in scores:
                if len(score) > 1:
                    if fitness_size is None:
                        fitness_size = len(score)
                    elif fitness_size != len(score):
                        raise ValueError("custom fitness/loss returned inconsistent vector lengths")
            if evaluation_progress:
                for value in values:
                    evaluation_progress(evaluations, value)
            return scores
        executor = ThreadPoolExecutor(max_workers=opt.workers) if opt.workers > 1 and map_function is None else None
        mapper = map_function or (executor.map if executor else map)
        # ThreadPoolExecutor queues individual work items dynamically. A static
        # mode assigns consecutive chunks to workers, keeping returned order.
        if executor and not opt.load_balance:
            def mapper(func, items):
                items = list(items)
                blocks = [items[i::opt.workers] for i in range(opt.workers)]
                grouped = list(executor.map(lambda block: [func(w) for w in block], blocks))
                return [grouped[i % opt.workers][i // opt.workers] for i in range(len(items))]
        try:
            scores = score_population(pop, mapper)
            while True:
                order = sorted(range(opt.population), key=lambda i: scores[i], reverse=True)
                winner = order[0]
                improved = best_key is None or scores[winner] > best_key
                if improved:
                    best_key, best_w = scores[winner], pop[winner].copy()
                    matches = self.match(best_w)
                    bal = balance_table(self.b, self.tr, matches, opt, self.observation_weights) if len(best_key) > 1 else None
                    best_data = matches, bal, np.array(best_key[1:]) if bal is not None else None
                    stale = 0
                elif gen > 0:
                    stale += 1
                display_f = best_data[2][0] if best_data[1] is not None else np.nan
                nanchors = best_data[0].n_anchors if best_data[1] is not None else 0
                history.append([gen, display_f, nanchors, evaluations])
                if population_progress:
                    population_progress(gen, pop.copy(), list(scores))
                if progress:
                    progress(gen, display_f, nanchors)
                if stale >= opt.wait or (opt.hard_generation_limit and gen >= opt.generations):
                    break
                if opt.optimizer == "de":
                    trials = []
                    # DE/rand/1/bin with deferred updates and exact tuple ranking.
                    for i in range(opt.population):
                        pool = np.delete(np.arange(opt.population), i)
                        a, b, c = rng.choice(pool, 3, replace=False)
                        mutant = pop[a] + opt.de_scale*(pop[b]-pop[c])
                        mask = rng.random(k) < opt.de_crossover
                        mask[rng.integers(k)] = True
                        trials.append(repair(np.where(mask, mutant, pop[i])))
                    trials = np.asarray(trials)
                    trial_scores = score_population(trials, mapper)
                    for i, score in enumerate(trial_scores):
                        if score > scores[i]:
                            pop[i], scores[i] = trials[i], score
                elif opt.optimizer == "random":
                    pop = np.array([best_w.copy()] + [random_candidate() for _ in range(opt.population-1)])
                    scores = score_population(pop, mapper)
                else:
                    elite = max(1, opt.population // 10)
                    newpop = [pop[i].copy() for i in order[:elite]]
                    def parent():
                        contestants = rng.choice(opt.population, 3, replace=False)
                        return pop[max(contestants, key=lambda i: scores[i])]
                    while len(newpop) < opt.population:
                        if rng.random() < .10:
                            child = random_candidate()
                        else:
                            p1, p2 = parent(), parent()
                            child = np.where(rng.random(k) < .5, p1, p2).copy()
                            mask = rng.random(k) < opt.mutation
                            child[mask] += rng.normal(0, (high-low)[mask]*.15)
                            child = repair(child)
                        newpop.append(child)
                    pop = np.array(newpop)
                    scores = score_population(pop, mapper)
                gen += 1
        finally:
            if executor:
                executor.shutdown(wait=True)
        matches, bal, f = best_data
        if bal is None:
            raise ValueError("no candidate produced at least two matched focal observations")
        return Result(best_w, matches, bal, f, np.asarray(history), gen, evaluations, stale >= opt.wait)


def effect(y, matches):
    y = np.asarray(y, dtype=float)
    if y.ndim != 1 or not np.isfinite(y).all():
        raise ValueError("outcome must be finite for every observation in the design sample")
    if not len(matches.weight):
        raise ValueError("no matched pairs")
    return float(np.average(y[matches.treated] - y[matches.control], weights=matches.weight))


def dataset_signature(values):
    """Hash row order, dimensions and numeric values; canonicalize missing NaNs."""
    x = np.asarray(values, dtype="<f8").copy()
    x[np.isnan(x)] = np.nan
    h = hashlib.sha256(str(x.shape).encode("ascii"))
    h.update(x.tobytes())
    return h.hexdigest()
