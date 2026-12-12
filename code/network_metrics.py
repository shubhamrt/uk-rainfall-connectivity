"""
Network construction and connectivity metrics for daily rainfall.

Companion code to:
  Tiwari, S., Turnbull, L., Wainwright, J. (2026). The spatial connectivity of
  UK daily rainfall contracted over six decades: A complex network analysis.
  Journal of Hydrology, 137000. https://doi.org/10.1016/j.jhydrol.2026.137000

Input: a rainfall array R of shape (n_days, n_cells) and cell coordinates.
All functions use numpy/scipy only.
"""
import numpy as np
from scipy import stats
from scipy.sparse.csgraph import shortest_path


def spearman_matrix(R):
    """Spearman rank correlation between all pairs of columns of R (days x cells).
    All days are used, including dry days (zeros); ties receive average ranks."""
    Rk = np.apply_along_axis(stats.rankdata, 0, R).astype(np.float64)
    Rk -= Rk.mean(0)
    Rk /= np.linalg.norm(Rk, axis=0)
    C = Rk.T @ Rk
    np.fill_diagonal(C, 1.0)
    return C


def great_circle_km(lat, lon):
    """Great-circle distance (km) between all pairs of points (haversine)."""
    la, lo = np.radians(lat), np.radians(lon)
    dla = la[:, None] - la[None, :]
    dlo = lo[:, None] - lo[None, :]
    h = np.sin(dla / 2) ** 2 + np.cos(la)[:, None] * np.cos(la)[None, :] * np.sin(dlo / 2) ** 2
    return 6371.0 * 2 * np.arcsin(np.sqrt(np.clip(h, 0, 1)))


def adjacency(C, ct):
    """Weighted adjacency matrix (Eq. 2): A = SCC where SCC >= CT, else 0."""
    A = np.where(C >= ct, C, 0.0)
    np.fill_diagonal(A, 0.0)
    return A


def mean_correlation(C):
    """Mean Spearman correlation over all unique pairs (no threshold)."""
    iu = np.triu_indices(len(C), 1)
    return C[iu].mean()


def network_metrics(C, ct):
    """Network density, average edge weight and global efficiency at threshold ct.
    Global efficiency uses edge lengths 1/A(x,y) (Latora and Marchiori, 2001);
    disconnected pairs contribute zero."""
    A = adjacency(C, ct)
    iu = np.triu_indices(len(A), 1)
    v = A[iu]
    e = v > 0
    L = np.where(A > 0, 1.0 / np.maximum(A, 1e-9), np.inf)
    np.fill_diagonal(L, 0)
    d = shortest_path(L, method='D', directed=False)
    inv = np.where(np.isfinite(d) & (d > 0), 1.0 / np.maximum(d, 1e-9), 0.0)
    return {'density': e.mean(),
            'mean_edge_weight': v[e].mean() if e.any() else np.nan,
            'global_efficiency': inv[iu].mean()}


def node_metrics(C, ct, D, long_range_km=300.0):
    """Node-level metrics at threshold ct.
    D: great-circle distance matrix (km).
    Returns strength centrality, mean link distance (km) and number of
    long-range links (connected neighbours more than long_range_km away)."""
    A = adjacency(C, ct)
    conn = A > 0
    k = conn.sum(1)
    strength = A.sum(1)
    mld = np.array([D[i, conn[i]].mean() if k[i] > 0 else np.nan for i in range(len(A))])
    lrl = (conn & (D > long_range_km)).sum(1)
    return {'strength': strength, 'degree': k,
            'mean_link_distance_km': mld, 'long_range_links': lrl}


if __name__ == '__main__':
    # Minimal example with synthetic data
    rng = np.random.default_rng(1)
    R = np.maximum(rng.gamma(0.6, 4, size=(3650, 20)) - 1, 0)
    lat, lon = rng.uniform(50, 58, 20), rng.uniform(-5, 1, 20)
    C = spearman_matrix(R)
    print(mean_correlation(C), network_metrics(C, 0.05))
    print(node_metrics(C, 0.05, great_circle_km(lat, lon))['strength'][:5])
