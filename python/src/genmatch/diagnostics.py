"""GenMatch balance helpers, translated from Matching 4.10-15.

GPL-3.0-only. Upstream attribution and snapshot are in upstream/README.md.
"""
import numpy as np


def qqstats(x, y, standardize=True):
    """Mean, median and maximum eCDF (or raw eQQ) differences.

    GenMatch calls these standardized eQQ statistics; its implementation
    actually compares empirical CDFs at all distinct pooled observations.
    """
    x, y = np.sort(np.asarray(x, dtype=float)), np.sort(np.asarray(y, dtype=float))
    if x.ndim != 1 or y.ndim != 1 or not len(x) or not len(y) or not np.isfinite(x).all() or not np.isfinite(y).all():
        raise ValueError("qqstats requires two nonempty finite vectors")
    if standardize:
        values = np.unique(np.r_[x, y])
        difference = np.abs(np.searchsorted(x, values, side="right")/len(x)
                            - np.searchsorted(y, values, side="right")/len(y))
    else:
        # R approx(method='constant', n=...) at equally spaced original indices.
        size = min(len(x), len(y))
        x = x[np.floor(np.linspace(0, len(x)-1, size)).astype(int)]
        y = y[np.floor(np.linspace(0, len(y)-1, size)).astype(int)]
        difference = np.abs(x-y)
    return dict(mean=float(np.mean(difference)), median=float(np.median(difference)),
                max=float(np.max(difference)))


def bootstrap_ks_columns(t, c, original, nboots, seed, draw_rows=None):
    """Pooled-null KS resampling, sharing bootstrap draws across columns.

    A fixed bootstrap stream makes candidate comparisons independent of
    evaluation order, caching, and worker scheduling. R consumes global RNG
    draws instead, so same-seed bootstrap results need not coincide.
    ``draw_rows(size)`` can supply the resampled row numbers, for tests.
    """
    t, c = np.asarray(t), np.asarray(c)
    pooled = np.vstack((t, c))
    active = [j for j in range(t.shape[1]) if len(np.unique(original[:, j])) > 2]
    result = np.full(t.shape[1], np.nan)
    observed = {j: qqstats(t[:, j], c[:, j])["max"] for j in active}
    count = np.zeros(t.shape[1], dtype=int)
    if draw_rows is None:
        rng = np.random.default_rng(seed)
        draw_rows = lambda size: rng.integers(size, size=size)
    for _ in range(nboots):
        draw = pooled[draw_rows(len(pooled))]
        for j in active:
            d = qqstats(draw[:len(t), j], draw[len(t):, j])["max"]
            count[j] += d >= observed[j]-np.sqrt(np.finfo(float).eps)
    for j in active:
        result[j] = count[j]/nboots
    return result


def common_support_mask(x, tr, tolerance=1e-5):
    """Overlap of group ranges of the first matching covariate."""
    x, tr = np.asarray(x), np.asarray(tr)
    first = x if x.ndim == 1 else x[:, 0]
    if not np.isin(tr, [0, 1]).all() or not np.any(tr == 0) or not np.any(tr == 1):
        raise ValueError("common support requires both treatment groups")
    lower = max(first[tr == 0].min(), first[tr == 1].min())
    upper = min(first[tr == 0].max(), first[tr == 1].max())
    return (first >= lower-tolerance) & (first <= upper+tolerance)
