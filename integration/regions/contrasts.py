"""Section-stratified ranks, pseudobulk contrasts and exact finite randomizations."""
from __future__ import annotations

from itertools import combinations, product
from math import comb

import numpy as np
from scipy import sparse
from scipy.special import ndtr, stdtr
from scipy.stats import rankdata


def allocations(blocks, k, margins=None):
    """Canonical lexicographic assignment order, indexed by region count."""
    blocks = np.asarray(blocks)
    m = np.zeros((comb(len(blocks), k), len(blocks)), float)
    indices = np.array(list(combinations(range(len(blocks)), k)), dtype=int)
    np.put_along_axis(m, indices, 1, axis=1)
    if margins is None:
        return m
    counts = m @ (blocks[:, None] == np.unique(blocks))
    return m[np.all(counts == margins, axis=1)]


def bh_count(p, alpha=.05):
    """BH discoveries within each row. An unestimable row has a missing count."""
    n = p.shape[1]
    ranks = np.arange(1, n + 1)
    passes = np.sort(p, axis=1) <= alpha * ranks / n
    result = np.max(passes * ranks, axis=1)
    ok = np.isfinite(p).all(axis=1)
    return result if ok.all() else np.where(ok, result, np.nan)


def welch(m, allocation):
    """Two-sided Welch contrast on the rows of a region-by-gene matrix."""
    def moments(x):
        size = x.sum(axis=1, keepdims=True)
        mean = (x @ m) / size
        numerator = (x @ (m*m)) - size * mean**2
        return mean, np.maximum(numerator / (size - 1), 0.) / size, size

    left, a, n = moments(allocation)
    right, b, k = moments(1 - allocation)
    se2 = a + b
    with np.errstate(divide="ignore", invalid="ignore"):
        df = se2**2 / (a*a/(n-1) + b*b/(k-1))
        p = 2 * stdtr(df, -np.abs(left-right) / np.sqrt(se2))
    return np.where(se2 > 0, p, 1.)


def residuals(y, blocks):
    """Within-section demeaning with input precision preserved for historical ranks."""
    x = y.copy()
    for level in np.unique(blocks):
        mask = blocks == level
        x[mask] -= y[mask].mean(axis=0)
    return x


def blocked(m, allocation, blocks):
    """OLS with a separate intercept per section, using Frisch–Waugh–Lovell."""
    y = residuals(np.asarray(m, float), blocks)
    x = residuals(np.asarray(allocation, float).T, blocks).T
    df = len(blocks) - len(np.unique(blocks)) - 1
    if df < 1:
        raise ValueError("No residual degrees of freedom")
    ss = np.sum(x*x, axis=1, keepdims=True)
    cross = x @ y
    total = np.sum(y*y, axis=0)
    scale = np.maximum(0., ss * total - cross**2)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = cross * np.sqrt(df) / np.sqrt(scale)
    t = np.where((cross == 0) | (total < 1.e-24), 0., t)
    t[ss.ravel() < 1.e-12] = np.nan
    return t, 2 * stdtr(df, -np.abs(t))


def index_matrix(code, regions):
    return sparse.csr_matrix((np.ones(len(code), np.float32), (code, np.arange(len(code)))),
                             shape=(regions, len(code)))


def rank_statistic(y, code, blocks, allocation):
    """Combine strata as in van Elteren, using finite-population midrank variance."""
    z_num = np.zeros((len(allocation), y.shape[1]))
    z_var = np.zeros_like(z_num)
    for level in np.unique(blocks):
        use = blocks == level
        n = use.sum()
        if n < 2:
            continue
        ranks = rankdata(y[use], axis=0, method="average").astype(np.float32)
        groups = index_matrix(code[use], allocation.shape[1])
        selected = allocation @ np.asarray(groups.sum(axis=1))
        sums = allocation @ (groups @ ranks).astype(float)
        z_num += (sums - selected * (n + 1) / 2.) / (n + 1)
        centered = ranks.astype(float) - (n+1)/2.
        var = (centered*centered).sum(axis=0) / (n*(n-1.))
        z_var += selected * (n - selected) * var / (n+1.)**2
    return np.divide(z_num, np.sqrt(z_var), where=z_var > 0, out=np.zeros_like(z_num))


def exact_tail(statistic):
    """Every assignment is a target, with ties retained in the absolute tail."""
    absolute = np.abs(statistic)
    if np.isnan(absolute).any() or not len(absolute):
        raise ValueError("Missing or undefined statistic in the enumeration")
    order = np.sort(absolute, axis=0)
    p = np.empty_like(absolute, float)
    for j in range(p.shape[1]):
        p[:, j] = (len(p) - np.searchsorted(order[:, j], absolute[:, j] - 1.e-9)) / len(p)
    return p


def donor_differences(values, allocation, sections, mice):
    """One contrast per informative section, then average sections within animal."""
    diffs = np.full((len(allocation), len(np.unique(mice))), np.nan)
    for j, mouse in enumerate(np.unique(mice)):
        total, count = np.zeros(len(allocation)), np.zeros(len(allocation))
        for sid in np.unique(sections[mice == mouse]):
            mask = (sections == sid) & (mice == mouse)
            weight = allocation[:, mask]
            use = (weight.sum(1) > 0) & (weight.sum(1) < mask.sum())
            treated = weight[use]
            control = 1 - treated
            total[use] += ((treated @ values[mask])/treated.sum(1)
                           - (control @ values[mask])/control.sum(1))
            count += use
        np.divide(total, count, where=count > 0, out=diffs[:, j])
    return diffs


def sign_test(differences):
    values = np.asarray(differences)[np.isfinite(differences)]
    if not len(values):
        return np.nan, np.nan
    signs = np.array(list(product([-1, 1], repeat=len(values))))
    p = (np.abs(signs @ values) >= abs(values.sum())-1.e-12).mean()
    return values.mean(), p


def two_sided_normal(z):
    return 2 * ndtr(-np.abs(z))
