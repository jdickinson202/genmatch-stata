"""Experimental, outcome-blind expression-tree genetic programming for matching.

GPL-3.0-only. Expressions are data, never executable Python strings.
Original covariates/constraints and the prespecified balance matrix stay fixed.
"""
from dataclasses import dataclass
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from gm_engine import MatchingProblem, Result, weighted_moments

UNARY = ("square", "abs", "logabs", "sqrtabs", "neg")
BINARY = ("add", "sub", "mul", "ratio")
LIMIT = 1e6


def nodes(tree):
    return 1 + sum(nodes(child) for child in tree[1:]) if tree[0] not in ("x", "one") else 1


def depth(tree):
    return 0 if tree[0] in ("x", "one") else 1 + max(depth(child) for child in tree[1:])


def expression(tree, names):
    if tree[0] == "x":
        return "z_" + names[tree[1]]
    if tree[0] == "one":
        return "1"
    return tree[0] + "(" + ",".join(expression(t, names) for t in tree[1:]) + ")"


def transform(tree, z):
    """Protected operations, with clipping after every operation."""
    op = tree[0]
    if op == "x":
        return z[:, tree[1]]
    if op == "one":
        return np.ones(len(z))
    a = transform(tree[1], z)
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        if op in BINARY:
            b = transform(tree[2], z)
            value = {"add": lambda: a+b, "sub": lambda: a-b,
                     "mul": lambda: a*b, "ratio": lambda: a/(1+np.abs(b))}[op]()
        else:
            value = {"square": lambda: a*a, "abs": lambda: np.abs(a),
                     "logabs": lambda: np.log1p(np.abs(a)),
                     "sqrtabs": lambda: np.sqrt(np.abs(a)), "neg": lambda: -a}[op]()
    return np.clip(value, -LIMIT, LIMIT)


def paths(tree):
    out = [()]
    if tree[0] not in ("x", "one"):
        for i, child in enumerate(tree[1:], 1):
            out.extend((i,) + p for p in paths(child))
    return out


def subtree(tree, path):
    for i in path:
        tree = tree[i]
    return tree


def replace_subtree(tree, path, new):
    if not path:
        return new
    parts = list(tree)
    parts[path[0]] = replace_subtree(parts[path[0]], path[1:], new)
    return tuple(parts)


@dataclass
class Individual:
    weights: np.ndarray
    trees: tuple

    def copy(self):
        return Individual(self.weights.copy(), self.trees)


@dataclass
class GPResult(Result):
    problem: MatchingProblem
    trees: tuple
    feature_values: np.ndarray
    scaling: np.ndarray
    complexity: int
    selection_score: np.ndarray


class GeneticProgram:
    def __init__(self, problem):
        self.base, self.opt = problem, problem.options
        self.k = problem.x.shape[1]
        self.low = np.r_[problem.domains[:, 0], np.zeros(self.opt.gp_features)]
        self.high = np.r_[problem.domains[:, 1], np.full(self.opt.gp_features, self.opt.max_weight)]
        if self.opt.integer:
            self.low, self.high = np.ceil(self.low), np.floor(self.high)
        mean, variance = weighted_moments(problem.x, problem.observation_weights)
        sd = np.sqrt(variance * len(problem.x)/(len(problem.x)-1))
        self.scaling = np.column_stack((mean, sd))
        self.z = np.clip(problem.z, -LIMIT, LIMIT)

    def random_tree(self, rng, remaining):
        if remaining == 0 or rng.random() < .25:
            return ("x", int(rng.integers(self.k))) if rng.random() < .95 else ("one",)
        if rng.random() < .5:
            return (UNARY[int(rng.integers(len(UNARY)))], self.random_tree(rng, remaining-1))
        return (BINARY[int(rng.integers(len(BINARY)))], self.random_tree(rng, remaining-1),
                self.random_tree(rng, remaining-1))

    def problem_for(self, individual):
        trees, values, weights = [], [], list(individual.weights[:self.k])
        for w, tree in zip(individual.weights[self.k:], individual.trees):
            if tree is None or w == 0:
                continue
            value = transform(tree, self.z)
            _, variance = weighted_moments(value, self.base.observation_weights)
            if not np.isfinite(value).all() or np.sqrt(variance) <= self.opt.numerical_tolerance:
                return None
            trees.append(tree)
            values.append(value)
            weights.append(w)
        extra = np.column_stack(values) if values else np.empty((len(self.z), 0))
        if not trees:
            return self.base, np.asarray(weights), tuple(), extra
        restrictions = [[i+1, j+1, d] for (i, j), d in self.base.restrictions.items() if i < j]
        p = MatchingProblem(np.column_stack((self.base.x, extra)), self.base.tr,
                            self.base.b, self.opt, np.r_[self.base.exact, np.zeros(len(trees), bool)],
                            observation_weights=self.base.observation_weights,
                            restrict=np.asarray(restrictions).reshape(-1, 3),
                            fit_function=self.base.fit_function, loss_function=self.base.loss_function)
        # Calipers/exact constraints apply to the original raw variables only.
        p.raw_caliper[:self.k] = self.base.raw_caliper
        return p, np.asarray(weights), tuple(trees), extra

    def score(self, individual):
        design = self.problem_for(individual)
        if design is None:
            return (-1,)
        p, w, trees, _ = design
        score = p._score_candidate(w)
        if len(score) < 2:
            return score
        penalty = self.opt.gp_penalty * sum(nodes(t) for t in trees)
        return (score[0], *(v-penalty for v in score[1:]))

    def optimize(self, starting=None, progress=None, evaluation_progress=None,
                 map_function=None, population_progress=None):
        opt, rng = self.opt, np.random.default_rng(self.opt.seed)
        start = (self.base.starting_weights(self.low[:self.k], self.high[:self.k])
                 if starting is None else np.asarray(starting, float))
        if (start.shape != (self.k,) or not np.isfinite(start).all()
                or (start < self.low[:self.k]).any() or (start > self.high[:self.k]).any()
                or not (start > 0).any()):
            raise ValueError("starting weights must be within the original-variable bounds and not all zero")
        if opt.integer and (start != np.round(start)).any():
            raise ValueError("starting weights must be integers for integer search")

        def repair(w):
            w = np.clip(w, self.low, self.high)
            if opt.integer:
                w = np.round(w)
            if not (w[:self.k] > 0).any():
                j = int(rng.choice(np.flatnonzero(self.high[:self.k] > 0)))
                w[j] = self.high[j]
            return w

        def random_individual():
            w = rng.uniform(self.low, self.high)
            if opt.integer:
                w = np.array([rng.integers(int(a), int(b)+1) for a,b in zip(self.low,self.high)], float)
            return Individual(repair(w), tuple(self.random_tree(rng, opt.gp_depth)
                                               for _ in range(opt.gp_features)))

        baseline = Individual(np.r_[start, np.zeros(opt.gp_features)], (None,)*opt.gp_features)
        pop = [baseline] + [random_individual() for _ in range(opt.population-1)]
        # Seed useful small programs; subsequent crossover/mutation evolves subtrees.
        for i in range(1, min(opt.population, self.k+1)):
            pop[i].trees = (("square", ("x", i-1)),) + (None,)*(opt.gp_features-1)
            pop[i].weights = np.r_[start, min(1., self.high[self.k]), np.zeros(opt.gp_features-1)]
        cache, history, evaluations, size = {}, [], 0, None
        best, best_key, stale, gen = None, None, 0, 0
        executor = ThreadPoolExecutor(max_workers=opt.workers) if opt.workers > 1 and map_function is None else None
        mapper = map_function or (executor.map if executor else map)
        if executor and not opt.load_balance:
            def mapper(func, items):
                items = list(items)
                blocks = [items[i::opt.workers] for i in range(opt.workers)]
                grouped = list(executor.map(lambda block: [func(v) for v in block], blocks))
                return [grouped[i % opt.workers][i // opt.workers] for i in range(len(items))]
        try:
            while True:
                keys = [(v.weights.tobytes(), v.trees) for v in pop]
                pending = {}
                if opt.memory:
                    for key, v in zip(keys, pop):
                        if key not in cache:
                            pending.setdefault(key, v)
                    values = list(mapper(self.score, pending.values()))
                    cache.update(zip(pending, values))
                    scores = [cache[key] for key in keys]
                else:
                    values = list(mapper(self.score, pop))
                    scores = values
                evaluations += len(values)
                for score in scores:
                    if len(score) > 1:
                        if size is None:
                            size = len(score)
                        elif size != len(score):
                            raise ValueError("custom fitness/loss returned inconsistent vector lengths")
                if evaluation_progress:
                    for score in values:
                        evaluation_progress(evaluations, score)
                order = sorted(range(len(pop)), key=lambda i: scores[i], reverse=True)
                if best_key is None or scores[order[0]] > best_key:
                    best, best_key, stale = pop[order[0]].copy(), scores[order[0]], 0
                elif gen:
                    stale += 1
                display = best_key[1] if len(best_key) > 1 else np.nan
                design = self.problem_for(best)
                count = design[0].match(design[1]).n_anchors if design is not None else 0
                history.append([gen, display, count, evaluations])
                if progress:
                    progress(gen, display, count)
                if population_progress:
                    population_progress(gen, np.array([v.weights for v in pop]), scores)
                if stale >= opt.wait or (opt.hard_generation_limit and gen >= opt.generations):
                    break
                newpop = [pop[i].copy() for i in order[:max(1,opt.population//10)]]
                def parent():
                    contestants = rng.choice(opt.population, 3, replace=False)
                    return pop[max(contestants, key=lambda i: scores[i])]
                while len(newpop) < opt.population:
                    if rng.random() < .1:
                        newpop.append(random_individual())
                        continue
                    a, b = parent(), parent()
                    w = np.where(rng.random(len(self.low)) < .5, a.weights, b.weights).copy()
                    mask = rng.random(len(w)) < opt.mutation
                    w[mask] += rng.normal(0, (self.high-self.low)[mask]*.15)
                    trees = []
                    for j in range(opt.gp_features):
                        tree = a.trees[j] if rng.random() < .5 else b.trees[j]
                        donor = b.trees[j]
                        if tree is not None and donor is not None and rng.random() < .5:
                            ps, qs = paths(tree), paths(donor)
                            candidate = replace_subtree(tree, ps[int(rng.integers(len(ps)))],
                                                        subtree(donor, qs[int(rng.integers(len(qs)))]))
                            if depth(candidate) <= opt.gp_depth:
                                tree = candidate
                        if rng.random() < opt.mutation or (tree is None and rng.random() < .25):
                            tree = tree or ("x", int(rng.integers(self.k)))
                            ps = paths(tree)
                            path = ps[int(rng.integers(len(ps)))]
                            tree = replace_subtree(tree, path, self.random_tree(rng,opt.gp_depth-len(path)))
                            if w[self.k+j] == 0:
                                w[self.k+j] = rng.uniform(0, self.high[self.k+j])
                        trees.append(tree)
                    newpop.append(Individual(repair(w), tuple(trees)))
                pop, gen = newpop, gen+1
        finally:
            if executor:
                executor.shutdown(wait=True)
        design = self.problem_for(best)
        if len(best_key) < 2 or design is None:
            raise ValueError("no GP candidate produced at least two matched focal observations")
        p, w, trees, extra = design
        matches, bal, f = p.evaluate(w)
        return GPResult(w, matches, bal, f, np.asarray(history), gen, evaluations, stale >= opt.wait,
                        p, trees, extra, self.scaling, sum(nodes(t) for t in trees), np.asarray(best_key[1:]))
