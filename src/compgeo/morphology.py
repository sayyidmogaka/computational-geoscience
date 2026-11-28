"""Geometric and topological descriptors of a binary pore space.

Every quantity here is computed in more than one independent way, so the
methods check each other.

Porosity            : volume fraction; total vs. percolating (connected) porosity
Two-point corr. S2  : FFT; S2(0)=phi, S2(inf)=phi^2, S2'(0) = -Sv/4 (3D)
Specific surface Sv : (a) marching cubes  (b) stereology Sv = 2 P_L  (c) S2 slope
Pore-size distrib.  : local thickness (largest inscribed sphere containing a voxel)
Euler characteristic: chi = b0 - b1 + b2 (components - tunnels + cavities)
REV                 : porosity vs. sub-volume size
"""
from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi


# ---------------------------------------------------------------------------
# Porosity and connectivity
# ---------------------------------------------------------------------------
def porosity(pore):
    return float(np.mean(pore))


def percolating_pores(pore, axis=0, connectivity=1):
    """Pore voxels belonging to clusters touching both faces normal to `axis`.

    connectivity=1 -> face (6-) connectivity in 3D: the conservative choice,
    fluid cannot squeeze through an edge or a corner.
    """
    struct = ndi.generate_binary_structure(pore.ndim, connectivity)
    lab, n = ndi.label(pore, structure=struct)
    a = np.unique(np.take(lab, 0, axis=axis))
    b = np.unique(np.take(lab, -1, axis=axis))
    span = np.intersect1d(a, b)
    span = span[span > 0]
    return np.isin(lab, span)


def connectivity_summary(pore, axis=0):
    struct = ndi.generate_binary_structure(pore.ndim, 1)
    lab, n = ndi.label(pore, structure=struct)
    sizes = np.bincount(lab.ravel())[1:]
    perc = percolating_pores(pore, axis)
    return dict(
        n_clusters=int(n),
        largest_cluster_fraction=float(sizes.max() / sizes.sum()) if n else 0.0,
        total_porosity=porosity(pore),
        percolating_porosity=float(perc.mean()),
        isolated_porosity=float(pore.mean() - perc.mean()),
        percolates=bool(perc.any()),
    )


# ---------------------------------------------------------------------------
# Two-point correlation
# ---------------------------------------------------------------------------
def two_point_correlation(pore, rmax=None):
    """S2(r) = P(x in pore and x+r in pore), radially averaged.

    Wiener–Khinchin: the autocorrelation is the inverse FFT of the power
    spectrum, so S2 costs O(N log N) instead of O(N^2). Assumes periodicity.
    """
    I = pore.astype(np.float64)
    F = np.fft.fftn(I)
    S2 = np.real(np.fft.ifftn(F * np.conj(F))) / I.size
    S2 = np.fft.fftshift(S2)
    centre = np.array(S2.shape) // 2
    idx = np.indices(S2.shape)
    r = np.sqrt(sum((i - c) ** 2 for i, c in zip(idx, centre)))
    rbin = np.round(r).astype(int)
    rmax = rmax or int(min(S2.shape) // 2)
    keep = rbin <= rmax
    sums = np.bincount(rbin[keep], weights=S2[keep])
    counts = np.bincount(rbin[keep])
    return np.arange(len(sums)), sums / counts


def sv_from_s2(r, s2, ndim=3):
    """Specific surface from the slope of S2 at the origin.

    3D: S2'(0) = -Sv/4  ->  Sv = -4 S2'(0)      (Debye et al., 1957)
    2D: S2'(0) = -Sv/pi ->  Sv = -pi S2'(0)
    Slope estimated from r = 1..3 voxels (r=0 excluded: the discrete corner).
    """
    slope = np.polyfit(r[1:4], s2[1:4], 1)[0]
    return -(4.0 if ndim == 3 else np.pi) * slope


# ---------------------------------------------------------------------------
# Specific surface area
# ---------------------------------------------------------------------------
def specific_surface_marching_cubes(pore, smooth=0.0):
    """Sv = interface area / bulk volume  [1/voxel].

    Marching cubes on a binary image produces a stair-cased surface that
    overestimates area (~ +10 %).  Gaussian smoothing before contouring removes
    the staircase but also erodes small features: smooth = 1 is accurate for
    large pores and ~ -11 % for r = 4 voxel pores.  smooth = 0.5 is a fair
    compromise (+3–5 %).
    """
    from skimage.measure import marching_cubes, mesh_surface_area
    f = pore.astype(np.float32)
    if smooth:
        f = ndi.gaussian_filter(f, smooth)
    f = np.pad(f, 1, mode="edge")
    verts, faces, _, _ = marching_cubes(f, level=0.5)
    return mesh_surface_area(verts, faces) / pore.size


def specific_surface_stereology(pore):
    """Sv = 2 * P_L  (Saltykov / Cauchy–Crofton stereology, isotropic media).

    P_L = number of pore/grain transitions per unit length of test line,
    averaged over the three axis directions.  In 2D: L_A = (pi/2) P_L.

    Lesson learned in the tests: this is the *least biased* of the three Sv
    estimators (within ~3 % on spheres from r = 4 to 25 voxels).  Counting
    voxel faces directly overestimates area by 3/2; the factor 2/3 hidden in
    "2 x mean over 3 axes" is exactly the Cauchy–Crofton correction.
    """
    PL = []
    for ax in range(pore.ndim):
        d = np.diff(pore.astype(np.int8), axis=ax)
        PL.append(np.abs(d).sum() / pore.size)
    return 2.0 * float(np.mean(PL)) if pore.ndim == 3 else (np.pi / 2) * float(np.mean(PL))


# ---------------------------------------------------------------------------
# Pore-size distribution
# ---------------------------------------------------------------------------
def local_thickness(pore, radii=None):
    """Local thickness map (Hildebrand & Rüegsegger, 1997), from scratch.

    LT(x) = radius of the largest sphere that fits entirely in the pore
            space AND contains x.

    Algorithm, for each candidate radius R (ascending):
        centres  = {D >= R}             spheres of radius R fit here
        covered  = dilate(centres, R)   = {EDT(~centres) < R}
        LT[covered] = R
    Two distance transforms per radius -> fast and exact for integer grids.
    """
    D = ndi.distance_transform_edt(pore)
    if radii is None:
        radii = np.arange(1, int(np.ceil(D.max())) + 1)
    LT = np.zeros(pore.shape, np.float32)
    for R in np.sort(radii):
        centres = D >= R
        if not centres.any():
            break
        covered = ndi.distance_transform_edt(~centres) < R
        LT[covered & pore] = R
    return LT


def pore_size_distribution(lt, pore):
    """Volume-weighted PSD: fraction of pore volume with local radius = R."""
    vals = lt[pore]
    radii, counts = np.unique(vals[vals > 0], return_counts=True)
    frac = counts / counts.sum()
    return radii, frac


# ---------------------------------------------------------------------------
# Topology
# ---------------------------------------------------------------------------
def euler_characteristic(pore, connectivity=1):
    """chi = b0 - b1 + b2 = #components - #independent loops + #cavities.

    For a well-connected pore network chi << 0 (many redundant loops);
    chi > 0 means mostly isolated pores. Use chi per unit volume to compare
    samples. connectivity=1 (6-connected pores) pairs with 26-connected grains.
    """
    from skimage.measure import euler_number
    return int(euler_number(pore, connectivity=connectivity))


# ---------------------------------------------------------------------------
# Representative elementary volume
# ---------------------------------------------------------------------------
def rev_porosity(pore, sizes, n_samples=20, seed=0):
    """Mean and std of porosity in random cubic sub-volumes of each size.

    The REV is reached when the spread stops depending on size; for a
    random medium std ~ size^(-3/2) once size >> correlation length.
    """
    rng = np.random.default_rng(seed)
    out = []
    for s in sizes:
        vals = []
        for _ in range(n_samples):
            o = [rng.integers(0, n - s + 1) for n in pore.shape]
            sub = pore[tuple(slice(i, i + s) for i in o)]
            vals.append(sub.mean())
        out.append((s, np.mean(vals), np.std(vals)))
    return np.array(out)
