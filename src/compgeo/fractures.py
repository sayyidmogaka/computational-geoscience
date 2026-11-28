"""Fracture detection and characterisation in 2D images (core photos, CT slices).

Pipeline
--------
1. ridge enhancement : multiscale Hessian "valleyness" (from scratch) vs. Frangi/Sato
2. binarisation      : hysteresis threshold + small-object removal
3. skeletonisation   : 1-pixel-wide centre lines
4. trace extraction  : skeleton -> graph -> branches between end/junction nodes
5. per trace         : length, orientation (PCA), aperture (2 x distance map)
6. orientation field : structure tensor
7. intensities       : P10 (scanlines), P20, P21  (Dershowitz & Herda, 1992)
"""
from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi


# ---------------------------------------------------------------------------
# 1. Ridge / valley enhancement
# ---------------------------------------------------------------------------
def hessian_eigen(img, sigma):
    """Eigenvalues (l1 <= l2) and eigenvector of l2 of the scale-normalised Hessian."""
    Hyy = ndi.gaussian_filter(img, sigma, order=(2, 0)) * sigma ** 2
    Hxx = ndi.gaussian_filter(img, sigma, order=(0, 2)) * sigma ** 2
    Hxy = ndi.gaussian_filter(img, sigma, order=(1, 1)) * sigma ** 2
    tr, det = Hxx + Hyy, Hxx * Hyy - Hxy ** 2
    disc = np.sqrt(np.maximum((tr / 2) ** 2 - det, 0))
    return tr / 2 - disc, tr / 2 + disc


def valleyness(img, sigmas=(1, 1.5, 2, 3), beta=0.5, c=None):
    """Dark thin line detector (Frangi-type, written out).

    Across a dark crack the intensity curves upward strongly (l2 >> 0);
    along it, it is flat (l1 ~ 0).  Frangi's measure:

        Rb = l1 / l2              (blob vs line)
        S  = sqrt(l1^2 + l2^2)    (structure vs flat background)
        V  = exp(-Rb^2 / 2b^2) * (1 - exp(-S^2 / 2c^2))   if l2 > 0

    Maximum over scales sigma makes it respond to many apertures.
    """
    out = np.zeros_like(img, dtype=float)
    for s in sigmas:
        l1, l2 = hessian_eigen(img.astype(float), s)
        S = np.hypot(l1, l2)
        cc = c or 0.5 * S.max()
        Rb = np.abs(l1) / (np.abs(l2) + 1e-12)
        V = np.exp(-Rb ** 2 / (2 * beta ** 2)) * (1 - np.exp(-S ** 2 / (2 * cc ** 2)))
        V[l2 <= 0] = 0
        out = np.maximum(out, V)
    return out / (out.max() + 1e-12)


def flatten_illumination(img, sigma=30):
    """Remove slow illumination gradients (very common in core photographs)."""
    return img - ndi.gaussian_filter(img, sigma)


# ---------------------------------------------------------------------------
# 2–3. Binarise and skeletonise
# ---------------------------------------------------------------------------
def binarise(resp, low=None, high=None, min_size=60):
    from skimage.filters import apply_hysteresis_threshold, threshold_otsu
    from skimage.morphology import remove_small_objects
    high = high if high is not None else threshold_otsu(resp)
    low = low if low is not None else 0.5 * high
    m = apply_hysteresis_threshold(resp, low, high)
    return remove_small_objects(m, max_size=min_size)


def skeleton(mask):
    from skimage.morphology import skeletonize
    return skeletonize(mask)


# ---------------------------------------------------------------------------
# 4–5. Traces
# ---------------------------------------------------------------------------
def skeleton_graph(skel):
    """8-connected pixel graph of the skeleton (networkx), edge weight = step length."""
    import networkx as nx
    G = nx.Graph()
    ys, xs = np.nonzero(skel)
    pix = set(zip(ys.tolist(), xs.tolist()))
    for y, x in pix:
        G.add_node((y, x))
        for dy, dx in ((0, 1), (1, -1), (1, 0), (1, 1)):
            nb = (y + dy, x + dx)
            if nb in pix:
                G.add_edge((y, x), nb, weight=float(np.hypot(dy, dx)))
    return G


def extract_traces(skel, dist=None, min_length=15, merge_angle=20):
    """Split skeleton into branches between endpoints/junctions; measure each.

    Branches meeting at a junction with near-parallel orientation are kept as
    separate segments here; `merge_angle` is used in `merge_collinear`.
    Returns list of dicts: pixels, length, angle_deg, aperture, p0, p1.
    """
    G = skeleton_graph(skel)
    deg = dict(G.degree())
    nodes_special = {n for n, d in deg.items() if d != 2}
    H = G.copy()
    # remove junction pixels to cut the skeleton into branches
    H.remove_nodes_from([n for n, d in deg.items() if d > 2])
    traces = []
    import networkx as nx
    for comp in nx.connected_components(H):
        comp = list(comp)
        if len(comp) < 2:
            continue
        sub = H.subgraph(comp)
        length = sum(d["weight"] for *_, d in sub.edges(data=True))
        if length < min_length:
            continue
        P = np.array(comp, float)
        traces.append(_describe(P, length, dist))
    return traces


def _describe(P, length, dist):
    c = P.mean(0)
    U, S, Vt = np.linalg.svd(P - c, full_matrices=False)
    d = Vt[0]                                  # principal direction (dy, dx)
    angle = np.rad2deg(np.arctan2(-d[0], d[1])) % 180  # from x-axis, CCW, image y down
    proj = (P - c) @ d
    p0, p1 = c + proj.min() * d, c + proj.max() * d
    ap = float(np.median(2 * dist[tuple(P.astype(int).T)])) if dist is not None else np.nan
    return dict(pixels=P, length=float(length), angle_deg=float(angle),
                aperture=ap, p0=p0, p1=p1)


def hough_traces(mask, threshold=40, min_line_length=30, max_line_gap=8):
    """OpenCV probabilistic Hough transform, as an independent comparison."""
    import cv2
    lines = cv2.HoughLinesP(mask.astype(np.uint8) * 255, 1, np.pi / 180, threshold,
                            minLineLength=min_line_length, maxLineGap=max_line_gap)
    out = []
    if lines is None:
        return out
    for x0, y0, x1, y1 in np.asarray(lines).reshape(-1, 4):  # OpenCV 4: (N,1,4); 5: (N,4)
        ang = np.rad2deg(np.arctan2(-(y1 - y0), x1 - x0)) % 180
        out.append(dict(p0=np.array([y0, x0], float), p1=np.array([y1, x1], float),
                        length=float(np.hypot(x1 - x0, y1 - y0)), angle_deg=float(ang)))
    return out


# ---------------------------------------------------------------------------
# 6. Structure tensor orientation
# ---------------------------------------------------------------------------
def structure_tensor_orientation(img, sigma_grad=1.0, sigma_int=4.0):
    """Dominant local orientation of linear features and its coherence.

    J = G_rho * (grad I grad I^T). Its leading eigenvector points ACROSS the
    feature (along the gradient), so the feature direction is +90 deg.
    coherence = ((l1-l2)/(l1+l2))^2 in [0,1]: 1 = perfectly linear.
    """
    Iy = ndi.gaussian_filter(img, sigma_grad, order=(1, 0))
    Ix = ndi.gaussian_filter(img, sigma_grad, order=(0, 1))
    Jxx = ndi.gaussian_filter(Ix * Ix, sigma_int)
    Jyy = ndi.gaussian_filter(Iy * Iy, sigma_int)
    Jxy = ndi.gaussian_filter(Ix * Iy, sigma_int)
    grad_angle = 0.5 * np.arctan2(2 * Jxy, Jxx - Jyy)       # gradient direction (y down)
    feat = (np.rad2deg(-grad_angle) + 90) % 180              # feature, CCW from x, y up
    tmp = np.sqrt((Jxx - Jyy) ** 2 + 4 * Jxy ** 2)
    coh = (tmp / (Jxx + Jyy + 1e-12)) ** 2
    return feat, coh


# ---------------------------------------------------------------------------
# 7. Fracture intensities
# ---------------------------------------------------------------------------
def p21(traces, area):
    """Total trace length per unit area [1/length]."""
    return sum(t["length"] for t in traces) / area


def p20(traces, area):
    return len(traces) / area


def p10_scanlines(skel, n_lines=20, axis=1):
    """Linear intensity P10: skeleton crossings per unit scanline length.

    For isotropic orientations in 2D, P10 = (2/pi) P21 along any scanline,
    which is a useful consistency check between the two estimates.
    """
    idx = np.linspace(0, skel.shape[1 - axis] - 1, n_lines + 2)[1:-1].astype(int)
    lines = skel[idx, :] if axis == 1 else skel[:, idx].T
    crossings = [np.count_nonzero(np.diff(np.r_[0, l.astype(int), 0]) == 1) for l in lines]
    return float(np.mean(crossings) / skel.shape[axis])


def detection_scores(pred, truth, tol=2):
    """Pixel precision/recall with a spatial tolerance (centre lines are thin)."""
    td = ndi.binary_dilation(truth, iterations=tol)
    pd = ndi.binary_dilation(pred, iterations=tol)
    precision = np.sum(pred & td) / max(pred.sum(), 1)
    recall = np.sum(truth & pd) / max(truth.sum(), 1)
    f1 = 2 * precision * recall / max(precision + recall, 1e-12)
    return dict(precision=float(precision), recall=float(recall), f1=float(f1))


# ---------------------------------------------------------------------------
# Skeleton clean-up
# ---------------------------------------------------------------------------
def prune_spurs(skel, max_length=10, min_component=20):
    """Remove short terminal branches (tip -> junction shorter than max_length)
    and tiny isolated pieces. Spurs are skeletonisation artefacts of rough
    mask edges; left in, they inflate tip (I-node) counts and P20."""
    import networkx as nx
    sk = skel.copy()
    lab, n = ndi.label(sk, structure=np.ones((3, 3)))
    sizes = np.bincount(lab.ravel())
    sk[np.isin(lab, np.where(sizes < min_component)[0]) & (lab > 0)] = False
    G = skeleton_graph(sk)
    deg = dict(G.degree())
    for tip in [n_ for n_, d in deg.items() if d == 1]:
        path, cur, prev, L = [tip], tip, None, 0.0
        while True:
            nbrs = [v for v in G.neighbors(cur) if v != prev]
            if len(nbrs) != 1 or G.degree(cur) > 2 and cur != tip:
                break
            prev, cur = cur, nbrs[0]
            L += G[prev][cur]["weight"]
            if G.degree(cur) > 2:          # reached a junction
                if L < max_length:
                    for p in path:
                        sk[p] = False
                break
            path.append(cur)
            if L >= max_length:
                break
    return sk


# ---------------------------------------------------------------------------
# Aperture from grey levels (blur-independent)
# ---------------------------------------------------------------------------
def aperture_missing_attenuation(img, skel, angle_deg, contrast, half_width=8, step=1):
    """Aperture = integrated intensity deficit across the fracture / full contrast.

    Blur spreads a fracture's dark signal over more pixels but conserves its
    integral, so  a = sum(I_background - I(s)) ds / (I_background - I_void)
    is insensitive to the point-spread function (the "missing attenuation"
    idea of Johns et al., 1993, and Ketcham et al., 2010, for CT).

    contrast : (I_background - I_void) / I_background, i.e. the fractional
               intensity drop of a fully open pixel. Calibrate it on real data
               (e.g. from a wide, fully resolved fracture or the air outside the core).
    angle_deg: feature orientation map (structure tensor) to get the normal.
    """
    ys, xs = np.nonzero(skel)
    ys, xs = ys[::step], xs[::step]
    th = np.deg2rad(angle_deg[ys, xs])
    # feature direction (x, y_up) = (cos, sin) -> image (row, col) = (-sin, cos); normal:
    nr, nc = np.cos(th), np.sin(th)
    s = np.arange(-half_width, half_width + 1)
    R = ys[:, None] + s[None, :] * nr[:, None]
    C = xs[:, None] + s[None, :] * nc[:, None]
    prof = ndi.map_coordinates(img, [R.ravel(), C.ravel()], order=1, mode="nearest").reshape(R.shape)
    base = np.median(np.c_[prof[:, :3], prof[:, -3:]], axis=1)
    # Do NOT clip negative deficits to zero: clipping turns zero-mean noise
    # into a positive bias (~1 px here). The signed sum lets noise cancel.
    core = slice(3, 2 * half_width - 2)
    deficit = (base[:, None] - prof[:, core]).sum(1)
    return deficit / (contrast * base)
