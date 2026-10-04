"""Importable callbacks for genmatch, fitfunction(custom_fitness:smd_loss).

Put this examples directory on Stata's Python sys.path before using it.
Callbacks receive 1-based local design-sample indices, as in R GenMatch.
"""
import numpy as np


def smd_loss(matches, balance):
    treated = balance[matches[:, 0].astype(int)-1]
    control = balance[matches[:, 1].astype(int)-1]
    scale = np.std(balance, axis=0, ddof=1)
    scale = np.where(scale > 0, scale, 1)
    diff = np.average(treated-control, axis=0, weights=matches[:, 2])
    # A custom fitness is minimized in its returned order.
    return np.sort(np.abs(diff/scale))[::-1]


def mean_pvalue(scores):
    # A custom p-value loss is maximized, like R GenMatch's loss function.
    return float(np.mean(scores))
