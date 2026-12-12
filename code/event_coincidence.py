"""
Event-coincidence networks for extreme daily rainfall (Section 2.4, Eq. 3).

Companion code to Tiwari, Turnbull and Wainwright (2026), Journal of Hydrology 137000.

Extremes: wet days (> 0.25 mm) exceeding a cell's percentile of wet-day rainfall,
with the percentile computed over the full record. Two extremes are coincident if
they occur within +/- TAU days. For cells x and y with n(x) and n(y) events,
    Q(x,y) = [c(x|y) + c(y|x)] / [2 sqrt(n(x) n(y))]
where c(x|y) counts events at x falling within the event windows of y, each event
counted at most once. No significance filter is applied. Networks retain pairs
with Q >= Q_THRESHOLD.
"""
import numpy as np
from scipy.sparse.csgraph import shortest_path

WET_MM = 0.25
TAU = 2
Q_THRESHOLD = 0.20


def extreme_events(R, pct, wet_mm=WET_MM):
    """Boolean (days x cells) array of extreme events for percentile pct."""
    wet = R > wet_mm
    thr = np.array([np.percentile(R[wet[:, j], j], pct) for j in range(R.shape[1])])
    return (R >= thr[None, :]) & wet


def _dilate(E, tau=TAU):
    """Mark every day within +/- tau days of an event."""
    D = E.copy()
    for k in range(1, tau + 1):
        D[k:] = np.maximum(D[k:], E[:-k])
        D[:-k] = np.maximum(D[:-k], E[k:])
    return D


def coincidence_strength(E, tau=TAU):
    """Symmetric normalised coincidence matrix Q (Eq. 3) and event counts n."""
    E = E.astype(np.float64)
    n = E.sum(0)
    C = E.T @ _dilate(E, tau)          # C[x, y] = c(x|y)
    Q = (C + C.T) / (2 * np.sqrt(np.outer(n, n)) + 1e-12)
    np.fill_diagonal(Q, 0.0)
    return Q, n


def coincidence_network_metrics(Q, q_threshold=Q_THRESHOLD):
    """Mean Q over all pairs, link density and global efficiency of the
    network retaining pairs with Q >= q_threshold."""
    W = np.where(Q >= q_threshold, Q, 0.0)
    np.fill_diagonal(W, 0.0)
    iu = np.triu_indices(len(W), 1)
    L = np.where(W > 0, 1.0 / np.maximum(W, 1e-9), np.inf)
    np.fill_diagonal(L, 0)
    d = shortest_path(L, method='D', directed=False)
    inv = np.where(np.isfinite(d) & (d > 0), 1.0 / np.maximum(d, 1e-9), 0.0)
    return {'mean_Q': Q[iu].mean(),
            'link_density': (W[iu] > 0).mean(),
            'global_efficiency': inv[iu].mean()}


def daily_footprint(E):
    """Fraction of cells experiencing an extreme on each day."""
    return E.sum(1) / E.shape[1]
