"""Geodesic tortuosity with the Fast Marching Method (FMM).

Geodesic tortuosity  tau_g = L_geodesic / L_euclidean, where L_geodesic is
the length of the shortest path that stays inside the pore space.

FMM (Sethian, 1996) solves the eikonal equation

        |grad T(x)| = 1 / F(x),     T = 0 on the inlet face,

with speed F = 1 in pores and 0 in grains.  T(x) is then the geodesic
distance from the inlet.  FMM is Dijkstra's algorithm with an upwind
finite-difference update instead of a graph edge, which removes the
"metrication error" of grid graphs (a 6-connected Dijkstra measures
Manhattan distance and overestimates diagonal paths by up to sqrt(3)).
"""
from __future__ import annotations

import heapq

import numpy as np
from scipy import ndimage as ndi


def geodesic_distance(pore, axis=0, dx=1.0):
    """Geodesic distance from the inlet face (index 0 along `axis`).

    Voxels not connected to the inlet are returned as NaN.
    """
    import skfmm

    pore = np.asarray(pore, bool)
    # keep only pore voxels reachable from the inlet
    lab, _ = ndi.label(pore)
    inlet_labels = np.unique(np.take(lab, 0, axis=axis))
    reach = np.isin(lab, inlet_labels[inlet_labels > 0])

    # level-set: phi < 0 on the inlet slice, phi > 0 elsewhere.
    # The zero contour sits half a voxel in front of the inlet.
    phi = np.ones(pore.shape)
    sl = [slice(None)] * pore.ndim
    sl[axis] = 0
    phi[tuple(sl)] = -1
    phi = np.ma.MaskedArray(phi, mask=~reach)
    T = skfmm.distance(phi, dx=dx)
    T = np.abs(np.ma.filled(T.astype(float), np.nan))
    T[~reach] = np.nan
    # Reference plane: the zero level set, between slices 0 and 1.
    # Slice k (k >= 1) is at Euclidean distance (k - 0.5) dx from it.
    return T


def geodesic_tortuosity(pore, axis=0, dx=1.0):
    """Tortuosity statistics at the outlet face, plus a depth profile.

    Returns dict with
        tau_mean, tau_median, tau_std : over outlet voxels connected to inlet
        profile                       : (depth, mean tau at that depth)
        T                             : geodesic distance field
    """
    T = geodesic_distance(pore, axis, dx)
    n = pore.shape[axis]
    depth = (np.arange(n) - 0.5) * dx          # Euclidean distance from the reference plane
    out_T = np.take(T, -1, axis=axis)
    tau = out_T[np.isfinite(out_T)] / depth[-1]
    prof = []
    for k in range(1, n):
        s = np.take(T, k, axis=axis)
        s = s[np.isfinite(s)]
        prof.append(np.mean(s) / depth[k] if s.size else np.nan)
    return dict(
        tau_mean=float(np.mean(tau)) if tau.size else np.nan,
        tau_median=float(np.median(tau)) if tau.size else np.nan,
        tau_std=float(np.std(tau)) if tau.size else np.nan,
        tau_values=tau,
        profile=(depth[1:], np.array(prof)),
        T=T,
    )


def dijkstra_distance(pore, axis=0, connectivity=1):
    """Grid-graph Dijkstra, for comparison with FMM (didactic; slow in pure Python).

    connectivity=1 -> 6/4-neighbour steps of length 1  (Manhattan metric)
    connectivity=ndim -> 26/8-neighbour steps of length 1, sqrt2, sqrt3
    """
    pore = np.asarray(pore, bool)
    offs = [o for o in np.ndindex(*(3,) * pore.ndim)]
    offs = [np.array(o) - 1 for o in offs]
    offs = [o for o in offs if 0 < np.abs(o).sum() <= connectivity]
    w = [float(np.linalg.norm(o)) for o in offs]
    D = np.full(pore.shape, np.inf)
    heap = []
    for idx in zip(*np.nonzero(pore)):
        if idx[axis] == 0:
            D[idx] = -0.5          # same reference plane as the FMM version
            heap.append((-0.5, idx))
    heapq.heapify(heap)
    shape = np.array(pore.shape)
    while heap:
        d, idx = heapq.heappop(heap)
        if d > D[idx]:
            continue
        for o, wo in zip(offs, w):
            nb = tuple(np.array(idx) + o)
            if any(c < 0 or c >= s for c, s in zip(nb, shape)) or not pore[nb]:
                continue
            nd = d + wo
            if nd < D[nb]:
                D[nb] = nd
                heapq.heappush(heap, (nd, nb))
    D[~np.isfinite(D)] = np.nan
    return np.abs(D)
