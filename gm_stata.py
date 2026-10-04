"""Stata 16+ SFI adapter. Called only by the bundled ado commands."""
from pathlib import Path
import sys
import importlib
import json
import re

# Stata's python script does not guarantee that the script directory is on
# sys.path. Find the sibling engine without changing the working directory.
if "__file__" in globals():
    _script_path = __file__
else:
    # Stata's python script evaluates source without defining __file__.
    from sfi import Macro as _StataMacro
    _script_path = _StataMacro.getLocal("engine")
    if not _script_path:
        raise RuntimeError("gm_stata.py must be called by its ado wrapper")
_directory = str(Path(_script_path).resolve().parent)
if _directory not in sys.path:
    sys.path.insert(0, _directory)
try:
    import numpy as np
    from gm_engine import (Options, MatchingProblem, balance_table,
                           effect, dataset_signature, QQ_OBJECTIVES)
except ImportError as exc:
    raise ImportError("genmatch needs NumPy and SciPy in Stata's configured Python. "
                      "See README.md / help genmatch for setup.") from exc


def run():
    from sfi import Data, Frame, Macro, Matrix, SFIToolkit
    def local(name):
        return Macro.getLocal(name)
    def number(name, cast=float):
        return cast(local(name))
    def optional_number(name, default, cast=float):
        return cast(local(name)) if local(name) else default
    def callback(name):
        spec = local(name)
        if not spec:
            return None
        if not re.fullmatch(r"[A-Za-z_]\w*(?:\.[A-Za-z_]\w*)*:[A-Za-z_]\w*", spec):
            raise ValueError(name + " must have the form python_module:function")
        module, function = spec.split(":")
        result = getattr(importlib.import_module(module), function)
        if not callable(result):
            raise ValueError(name + " must name a callable")
        return result
    def show(message):
        SFIToolkit.display(message + "\n")
    def putmatrix(macro, values):
        # Stata represents missing values differently from IEEE NaN.
        from sfi import Missing
        values = np.asarray(values, dtype=float)
        out = [[float(v) if np.isfinite(v) else Missing.getValue()
                for v in row] for row in np.atleast_2d(values)]
        Matrix.store(local(macro), out)
    action = local("gm_action")
    if action == "balance":
        frame = Frame.connect(local("pairs"))
        source = frame.getAt("_gm_source", 0).split()
        expected = frame.getAt("_gm_sha256", 0)
        current = Data.get(var=source, missingval=np.nan)
        if dataset_signature(current) != expected:
            raise ValueError("data values, row order, or sample marker changed since matching; rerun genmatch")
        bvars = local("varlist").split()
        raw = np.asarray(Data.get(var=bvars, missingval=np.nan), dtype=float)
        tr = np.asarray(Data.get(var=[local("treatment")], missingval=np.nan), dtype=float).ravel()
        rows = np.asarray(frame.get(var=["treated_obs", "control_obs", "anchor_obs", "pair_weight", "distance"]), dtype=float)
        # The frame records sampled source observation numbers. The before
        # sample is retained as a bitmask in one metadata string, not inferred
        # from matched pairs (which would omit caliper-dropped observations).
        sample = np.array([int(v)-1 for v in frame.getAt("_gm_sample", 0).split()], dtype=int)
        if not np.isfinite(raw[sample]).all() or not np.isfinite(tr[sample]).all():
            raise ValueError("balance covariates/treatment contain missing values in the original design sample")
        original_treat = frame.getAt("_gm_treat", 0)
        if local("treatment") != original_treat:
            raise ValueError("treatment() must be the treatment variable used for matching")
        from gm_engine import Matches
        reverse = {v: i for i, v in enumerate(sample)}
        try:
            tidx = np.array([reverse[int(v)-1] for v in rows[:, 0]])
            cidx = np.array([reverse[int(v)-1] for v in rows[:, 1]])
            aidx = np.array([reverse[int(v)-1] for v in rows[:, 2]])
        except KeyError as exc:
            raise ValueError("pair frame contains observation numbers outside the design sample") from exc
        if not (tr[sample][tidx] == 1).all() or not (tr[sample][cidx] == 0).all():
            raise ValueError("pair frame treatment labels are inconsistent with the data")
        if not np.isfinite(rows).all() or (rows[:, 3] <= 0).any():
            raise ValueError("pair frame contains invalid weights or missing values")
        matches = Matches(tidx, cidx, aidx, rows[:, 3], rows[:, 4], np.array([], dtype=int))
        opt = Options(ks=not bool(local("noks")), paired=not bool(local("unpaired")),
                      nboots=optional_number("nboots", 0, int),
                      seed=optional_number("seed", 12345, int),
                      ks_method=local("ksmethod") or "asymptotic")
        opt.validate()
        # Old pair frames lack this metadata and used unit observation weights.
        try:
            obsweight_var = frame.getAt("_gm_obsweight", 0)
        except (ValueError, KeyError):
            obsweight_var = ""
        ow = np.asarray(Data.get(var=[obsweight_var]), dtype=float).ravel()[sample] if obsweight_var else None
        bal = balance_table(raw[sample], tr[sample], matches, opt, ow)
        putmatrix("gm_bmat", bal)
        return

    xvars = local("varlist").split()
    bvars = local("balance").split() or xvars
    treat = local("treatment")
    obsweight_var = local("obsweights")
    source = list(dict.fromkeys([treat] + xvars + bvars + ([obsweight_var] if obsweight_var else [])))
    whole = np.asarray(Data.get(var=source, missingval=np.nan), dtype=float)
    mask = np.asarray(Data.get(var=[local("touse")]), dtype=float).ravel() != 0
    sample = np.flatnonzero(mask)
    selected = whole[mask]
    def cols(names):
        return selected[:, [source.index(v) for v in names]]
    x, b, tr = cols(xvars), cols(bvars), cols([treat]).ravel()
    support_drops = 0
    if local("commonsupport"):
        from gm_diagnostics import common_support_mask
        support = common_support_mask(x, tr, number("dtolerance"))
        support_drops = int(np.sum(~support))
        sample, selected = sample[support], selected[support]
        x, b, tr = cols(xvars), cols(bvars), cols([treat]).ravel()
    ow = cols([obsweight_var]).ravel() if obsweight_var else None
    exactvars = local("exact").split()
    if set(exactvars) - set(xvars):
        raise ValueError("exact() variables must also appear in the matching varlist")
    cptext = local("caliper")
    caliper = np.array([float(v) for v in cptext.split()]) if cptext else None
    opt = Options(estimand=local("estimand").upper(), m=number("m", int),
                  replacement=not bool(local("noreplacement")), ties=not bool(local("noties")),
                  ks=not bool(local("noks")), paired=not bool(local("unpaired")),
                  objective=local("objective"), loss=local("loss"),
                  population=number("popsize", int), generations=number("generations", int),
                  wait=number("wait", int), seed=number("seed", int),
                  min_weight=number("minweight"), max_weight=number("maxweight"),
                  mutation=number("mutation"), distance_tolerance=number("dtolerance"),
                  numerical_tolerance=optional_number("tolerance", np.sqrt(np.finfo(float).eps)),
                  nboots=optional_number("nboots", 0, int),
                  ks_method=local("ksmethod") or "asymptotic",
                  optimizer=local("optimizer") or "genetic", integer=bool(local("integer")),
                  memory=not bool(local("nomemory")),
                  hard_generation_limit=not bool(local("softlimit")),
                  workers=optional_number("workers", 1, int),
                  load_balance=not bool(local("noloadbalance")),
                  de_scale=optional_number("descale", .8),
                  de_crossover=optional_number("decrossover", .7),
                  gp_features=optional_number("gpfeatures", 2, int),
                  gp_depth=optional_number("gpdepth", 3, int),
                  gp_penalty=optional_number("gppenalty", .001))
    domains = np.asarray(Matrix.get(local("domains")), dtype=float) if local("domains") else None
    restrictions = None
    if local("restrict"):
        restrictions = np.asarray(Matrix.get(local("restrict")), dtype=float)
        if restrictions.ndim != 2 or restrictions.shape[1] != 3:
            raise ValueError("restrict() must have three columns (original observation i, j, distance)")
        reverse = {v+1: i+1 for i, v in enumerate(sample)}
        remapped = []
        for i, j, distance in restrictions:
            if not np.isfinite([i, j, distance]).all() or i != int(i) or j != int(j) or not (1 <= i <= len(whole) and 1 <= j <= len(whole)) or i == j:
                raise ValueError("restrict() indices must be distinct original 1-based observation numbers")
            if i in reverse and j in reverse:
                remapped.append([reverse[i], reverse[j], distance])
        restrictions = np.asarray(remapped).reshape(-1, 3)
    problem = MatchingProblem(x, tr, b, opt, [v in exactvars for v in xvars], caliper,
                              observation_weights=ow, restrict=restrictions, domains=domains,
                              fit_function=callback("fitfunction"), loss_function=callback("lossfunction"))
    fixed = local("weights")
    if fixed and opt.optimizer == "gp":
        raise ValueError("reuse GP weights with gm_match and its saved expanded covariate list")
    original_xvars = list(xvars)
    gp_result, gp_names, gp_expressions = None, [], []
    debug_populations = []
    if fixed:
        wm = np.asarray(Matrix.get(fixed), dtype=float)
        if wm.shape == (len(xvars), len(xvars)):
            if not np.allclose(wm, np.diag(np.diag(wm)), atol=0, rtol=0):
                raise ValueError("weights() only accepts diagonal matrices or row/column vectors")
            w = np.diag(wm)
        elif wm.shape in ((1, len(xvars)), (len(xvars), 1)):
            w = wm.ravel()
        else:
            raise ValueError("weights() has incorrect dimensions")
        matches, bal, fit = problem.evaluate(w)
        if bal is None:
            raise ValueError("fewer than two focal observations were matched")
        history = np.array([[0, fit[0], matches.n_anchors, 1]])
        ngen, neval, converged = 0, 1, False
    else:
        starttext = local("starting")
        start = np.array([float(v) for v in starttext.split()]) if starttext else None
        printlevel = 0 if local("nolog") else optional_number("printlevel", 1, int)
        if printlevel not in range(4):
            raise ValueError("printlevel() must be 0, 1, 2, or 3")
        def progress(g, f, n):
            if printlevel:
                show("generation {:3d}: worst fitness = {: .6g}; matched focal units = {}".format(g, f, n))
        def evaluation_progress(count, score):
            if local("verbose") or printlevel == 3:
                show("fitness evaluation batch ending at {}: {}".format(count, tuple(float(v) for v in score)))
        def population_progress(g, pop, scores):
            feasible = [score[1] for score in scores if len(score) > 1]
            if printlevel >= 2 and feasible:
                show("population fitness: min={:.6g}, mean={:.6g}, max={:.6g}; {} feasible candidates".format(
                    min(feasible), np.mean(feasible), max(feasible), len(feasible)))
            if printlevel == 3 and local("projectpath"):
                debug_populations.append(dict(generation=g, weights=pop.tolist(), scores=[list(s) for s in scores]))
        result = problem.optimize(start, progress, evaluation_progress,
                                  map_function=callback("mapfunction"), population_progress=population_progress)
        w, matches, bal, fit, history = result.weights, result.matches, result.balance, result.fitness, result.history
        ngen, neval, converged = result.generations, result.evaluations, result.converged
        if opt.optimizer == "gp":
            from gm_gp import expression
            gp_result, problem = result, result.problem
            prefix = local("gpprefix") or "gp_"
            if not re.fullmatch(r"[A-Za-z_]\w*", prefix) or len(prefix)+len(str(opt.gp_features)) > 32:
                raise ValueError("gpprefix() must leave room for a number within Stata's 32-character name limit")
            gp_names = [prefix+str(i+1) for i in range(len(result.trees))]
            for name in gp_names:
                try:
                    Data.get(var=[name])
                except (ValueError, KeyError):
                    pass
                else:
                    raise ValueError("GP feature variable already exists: " + name)
            gp_expressions = [expression(t, original_xvars) for t in result.trees]
            xvars += gp_names
            show("GP selected {} learned features ({} expression nodes).".format(len(gp_names), result.complexity))
            for name, expr in zip(gp_names, gp_expressions):
                show(name + " = " + expr)
            putmatrix("gm_smat", result.scaling)
            putmatrix("gm_gmat", result.selection_score[None, :])
            Macro.setLocal("gm_gp_features", " ".join(gp_names))
            Macro.setLocal("gm_gp_expressions", " ".join(gp_expressions))
            Macro.setLocal("gm_gp_nodes", str(result.complexity))
    Macro.setLocal("gm_covariates", " ".join(xvars))
    # Outcome is never part of sample selection or optimization. Fail explicitly
    # on missing outcomes instead of silently redesigning the matched sample.
    estimate = None
    if local("outcome"):
        y = np.asarray(Data.get(var=[local("outcome")], missingval=np.nan), dtype=float).ravel()[sample]
        estimate = effect(y, matches)
    matrix_weights = w + opt.numerical_tolerance if w.min() < opt.numerical_tolerance else w
    putmatrix("gm_wmat", np.diag(matrix_weights))
    putmatrix("gm_bmat", bal)
    putmatrix("gm_fmat", fit[None, :])
    putmatrix("gm_hmat", history)
    putmatrix("gm_cmat", problem.raw_caliper[None, :])
    if local("gm_pmat"):
        putmatrix("gm_pmat", w[None, :])
    if local("gm_vmat"):
        raw_fitness = -fit if opt.objective in ("custom",) + QQ_OBJECTIVES else fit
        putmatrix("gm_vmat", raw_fitness[None, :])
    for name, value in (("gm_n", len(tr)), ("gm_nt", np.sum(tr==1)), ("gm_nc", np.sum(tr==0)),
                        ("gm_matched", matches.n_anchors), ("gm_dropped", len(matches.dropped)),
                        ("gm_pairs", len(matches.weight)), ("gm_gen", ngen),
                        ("gm_eval", neval), ("gm_converged", int(converged)),
                        ("gm_support_dropped", support_drops), ("gm_wn", float(matches.weight.sum()))):
        Macro.setLocal(name, str(value))
    if estimate is not None:
        Macro.setLocal("gm_effect", repr(estimate))
    # Hash all rows of design variables, not the outcome, so reordering or
    # changing covariates cannot silently misalign row-number-based pairs.
    signature = dataset_signature(whole)
    target = local("pairs")
    newframe, madevar, madefeatures = None, False, []
    try:
        for j, name in enumerate(gp_names):
            from sfi import Missing
            Data.addVarDouble(name)
            madefeatures.append(name)
            values = np.full(Data.getObsTotal(), Missing.getValue())
            values[sample] = gp_result.feature_values[:, j]
            Data.store(var=[name], obs=None, val=values[:, None].tolist())
            Data.setVarLabel(name, ("GP: " + gp_expressions[j])[:80])
        if gp_names:
            source += gp_names
            whole = np.asarray(Data.get(var=source, missingval=np.nan), dtype=float)
            signature = dataset_signature(whole)
        newframe = Frame.create(target)
        columns = ["treated_obs", "control_obs", "anchor_obs", "pair_weight", "distance"]
        for v in columns:
            newframe.addVarDouble(v)
        newframe.setObsTotal(len(matches.weight))
        rows = np.column_stack((sample[matches.treated]+1, sample[matches.control]+1,
                                sample[matches.anchor]+1, matches.weight, matches.distance))
        newframe.store(var=columns, obs=None, val=rows.tolist())
        # Metadata lives only in the first row. Treat the pair frame as immutable.
        for name, value in (("_gm_sha256", signature), ("_gm_source", " ".join(source)),
                            ("_gm_sample", " ".join(str(v+1) for v in sample)), ("_gm_treat", treat),
                            ("_gm_obsweight", obsweight_var)):
            newframe.addVarStrL(name)
            newframe.storeAt(name, 0, value)
        if gp_result is not None:
            newframe.addVarStrL("_gm_gp")
            newframe.storeAt("_gm_gp", 0, json.dumps(dict(
                input_covariates=original_xvars, features=gp_names, expressions=gp_expressions,
                trees=gp_result.trees, scaling=gp_result.scaling.tolist(),
                nodes=gp_result.complexity, penalty=opt.gp_penalty)))
        newframe.setVarLabel("distance", "Squared distance in standardized matching covariates")
        newframe.setVarLabel("pair_weight", "Focal unit weight divided among its neighbors")
        if local("generate"):
            name = local("generate")
            usage = np.zeros(Data.getObsTotal())
            np.add.at(usage, sample[matches.treated], matches.weight)
            np.add.at(usage, sample[matches.control], matches.weight)
            Data.addVarDouble(name)
            madevar = True
            Data.store(var=[name], obs=None, val=usage[:, None].tolist())
            Data.setVarLabel(name, "Total genetic matching usage weight (both sides)")
        if local("projectpath"):
            # Explicit output path, exclusive create: never overwrite prior runs.
            record = dict(optimizer=opt.optimizer, seed=opt.seed,
                          covariates=xvars, balancevars=bvars,
                          par=w.tolist(), fitness=fit.tolist(), history=history.tolist(),
                          evaluations=neval, converged=converged,
                          source_sha256=signature, pairs=rows.tolist(), populations=debug_populations)
            if gp_result is not None:
                record["gp"] = dict(expressions=gp_expressions, trees=gp_result.trees,
                                    scaling=gp_result.scaling.tolist(), nodes=gp_result.complexity,
                                    penalty=opt.gp_penalty, selection_score=gp_result.selection_score.tolist())
            def json_finite(value):
                if isinstance(value, dict):
                    return {key: json_finite(v) for key, v in value.items()}
                if isinstance(value, (list, tuple)):
                    return [json_finite(v) for v in value]
                if isinstance(value, (float, np.floating)) and not np.isfinite(value):
                    return None
                return value
            with open(local("projectpath"), "x", encoding="utf-8") as output:
                json.dump(json_finite(record), output, indent=2, allow_nan=False)
    except Exception:
        if madevar:
            Data.dropVar(local("generate"))
        if newframe is not None:
            newframe.drop()
        for name in madefeatures:
            Data.dropVar(name)
        raise


if __name__ == "__main__":
    run()
