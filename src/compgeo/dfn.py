"""2D discrete fracture networks (DFN) and percolation.

A fracture is a line segment.  The network's connectivity is a graph:
nodes = fractures (+ two boundary nodes), edges = intersections.
The network percolates if a path joins the two boundaries.

Key result (stick percolation): for N sticks of length l in area A the
dimensionless density  p = N <l^2> / A  controls connectivity, with an
isotropic critical value p_c ~ 5.64 (Li & Zhang, 2009; Bour & Davy, 1997).
"""
from __future__ import annotations

import numpy as np


def sample_power_law(n, a, lmin, lmax, rng):
    """Truncated power law n(l) ~ l^-a by inverse-transform sampling.

    CDF F(l) = (lmin^(1-a) - l^(1-a)) / (lmin^(1-a) - lmax^(1-a));
    solve F(l) = u for l.
    """
    u = rng.uniform(size=n)
    k = 1 - a
    return (lmin ** k - u * (lmin ** k - lmax ** k)) ** (1 / k)


def generate_dfn(n, domain=1.0, length=0.1, length_dist="constant", a=2.5,
                 lmax=None, sets=None, seed=None):
    """Poisson DFN in [0, domain]^2.

    sets : None for isotropic, else list of (mean_deg, kappa, weight) von Mises.
    Returns segments array (n, 4): x0, y0, x1, y1 and lengths.
    """
    rng = np.random.default_rng(seed)
    if length_dist == "constant":
        L = np.full(n, length)
    elif length_dist == "powerlaw":
        L = sample_power_law(n, a, length, lmax or domain, rng)
    else:
        raise ValueError(length_dist)
    if sets is None:
        th = rng.uniform(0, np.pi, n)
    else:
        w = np.array([s[2] for s in sets], float)
        k = rng.choice(len(sets), size=n, p=w / w.sum())
        th = np.array([rng.vonmises(2 * np.deg2rad(sets[i][0]), sets[i][1]) / 2 for i in k])
    c = rng.uniform(0, domain, (n, 2))
    d = 0.5 * L[:, None] * np.c_[np.cos(th), np.sin(th)]
    seg = np.c_[c - d, c + d]
    return seg, L


def segment_intersections(seg):
    """All pairwise intersections (vectorised O(n^2)). Returns i, j index arrays.

    Segments P + t r and Q + u s intersect iff 0<=t<=1 and 0<=u<=1 where
        t = (Q-P) x s / (r x s),   u = (Q-P) x r / (r x s).
    """
    P, R = seg[:, :2], seg[:, 2:] - seg[:, :2]
    i, j = np.triu_indices(len(seg), 1)
    rxs = R[i, 0] * R[j, 1] - R[i, 1] * R[j, 0]
    qp = P[j] - P[i]
    with np.errstate(divide="ignore", invalid="ignore"):
        t = (qp[:, 0] * R[j, 1] - qp[:, 1] * R[j, 0]) / rxs
        u = (qp[:, 0] * R[i, 1] - qp[:, 1] * R[i, 0]) / rxs
    hit = (rxs != 0) & (t >= 0) & (t <= 1) & (u >= 0) & (u <= 1)
    return i[hit], j[hit]


def connectivity_graph(seg, domain=1.0, axis=0):
    """networkx graph with fractures + 'IN'/'OUT' boundary nodes (x=0 / x=domain)."""
    import networkx as nx
    G = nx.Graph()
    G.add_nodes_from(range(len(seg)))
    i, j = segment_intersections(seg)
    G.add_edges_from(zip(i.tolist(), j.tolist()))
    lo = np.minimum(seg[:, axis], seg[:, axis + 2])
    hi = np.maximum(seg[:, axis], seg[:, axis + 2])
    G.add_node("IN"); G.add_node("OUT")
    G.add_edges_from(("IN", k) for k in np.where(lo <= 0)[0])
    G.add_edges_from(("OUT", k) for k in np.where(hi >= domain)[0])
    return G


def percolates(seg, domain=1.0, axis=0):
    import networkx as nx
    return nx.has_path(connectivity_graph(seg, domain, axis), "IN", "OUT")


def network_stats(seg, L, domain=1.0):
    """Topology summary in the spirit of Sanderson & Nixon (2015)."""
    import networkx as nx
    G = connectivity_graph(seg, domain)
    Gf = G.subgraph([n for n in G if isinstance(n, (int, np.integer))])
    comps = list(nx.connected_components(Gf))
    sizes = np.array(sorted((len(c) for c in comps), reverse=True))
    n_int = Gf.number_of_edges()
    return dict(
        n_fractures=len(seg),
        p_dimensionless=float(np.sum(L ** 2) / domain ** 2),
        P21=float(L.sum() / domain ** 2),
        n_intersections=int(n_int),
        intersections_per_fracture=float(2 * n_int / max(len(seg), 1)),
        n_clusters=len(comps),
        largest_cluster_fraction=float(sizes[0] / len(seg)) if len(seg) else 0.0,
        percolates=bool(nx.has_path(G, "IN", "OUT")),
    )


def percolation_curve(densities, n_real=50, domain=1.0, length=0.1, seed=0, **kw):
    """Monte Carlo P(percolation) vs. dimensionless density p = N l^2 / A."""
    rng = np.random.default_rng(seed)
    out = []
    for p in densities:
        n = int(round(p * domain ** 2 / length ** 2))
        hits = sum(percolates(generate_dfn(n, domain, length, seed=rng.integers(1 << 31), **kw)[0], domain)
                   for _ in range(n_real))
        out.append((p, hits / n_real))
    return np.array(out)


def estimate_pc(curve):
    """Linear interpolation of the density where P(percolation) = 0.5."""
    p, P = curve[:, 0], curve[:, 1]
    k = np.where((P[:-1] < 0.5) & (P[1:] >= 0.5))[0]
    if not len(k):
        return np.nan
    k = k[0]
    return float(p[k] + (0.5 - P[k]) * (p[k + 1] - p[k]) / (P[k + 1] - P[k]))
