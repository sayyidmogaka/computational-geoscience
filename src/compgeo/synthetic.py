"""Synthetic ground-truth data.

Why synthetic first?  With real micro-CT you never know the "true" pore
space, so you cannot tell whether a number is wrong because of your
segmentation, your algorithm, or the rock.  With synthetic data you control
the truth, so every algorithm can be *validated* before it is *applied*.

Contents
--------
blobs3d            : correlated random porous medium (Gaussian random field, thresholded)
ct_forward_model   : turn a binary truth into a realistic grey-scale "scan"
fracture_image     : 2D core-slab image with known fracture traces
"""
from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi


# ---------------------------------------------------------------------------
# Porous media
# ---------------------------------------------------------------------------
def blobs3d(shape=(128, 128, 128), porosity=0.25, blobiness=1.0, seed=None):
    """Binary porous medium from a thresholded Gaussian random field.

    1. white noise  -> 2. Gaussian smoothing (sets the correlation length)
    3. threshold at the `porosity` quantile -> exactly the requested porosity.

    Larger `blobiness` -> smaller sigma -> finer, more numerous pores.

    Returns
    -------
    pore : bool ndarray, True = pore voxel
    """
    rng = np.random.default_rng(seed)
    shape = tuple(shape)
    sigma = np.mean(shape) / (40.0 * blobiness)
    field = ndi.gaussian_filter(rng.standard_normal(shape), sigma=sigma, mode="wrap")
    return field < np.quantile(field, porosity)


def ct_forward_model(pore, pore_grey=0.25, grain_grey=0.70, blur=1.0,
                     noise=0.08, ring_strength=0.0, seed=None):
    """Simulate the imaging physics that make segmentation hard.

    * attenuation contrast  : pores (air/resin) dark, quartz bright
    * point-spread function : Gaussian blur -> partial-volume effect at edges
    * detector noise        : additive Gaussian noise
    * ring artefact (opt.)  : concentric rings, typical of real micro-CT
    """
    rng = np.random.default_rng(seed)
    img = np.where(pore, pore_grey, grain_grey).astype(np.float32)
    if blur > 0:
        img = ndi.gaussian_filter(img, blur)
    if ring_strength > 0:
        yy, xx = np.indices(img.shape[-2:])
        cy, cx = (np.array(img.shape[-2:]) - 1) / 2
        r = np.hypot(yy - cy, xx - cx)
        img = img + ring_strength * np.sin(r / 2.0)
    img = img + rng.normal(0, noise, img.shape).astype(np.float32)
    return img


# ---------------------------------------------------------------------------
# Fractures
# ---------------------------------------------------------------------------
def _draw_thick_polyline(mask, pts, half_width):
    """Rasterise a polyline with given half-width (in pixels) into mask."""
    H, W = mask.shape
    yy, xx = np.mgrid[0:H, 0:W]
    for (y0, x0), (y1, x1), hw in zip(pts[:-1], pts[1:], half_width):
        dy, dx = y1 - y0, x1 - x0
        L2 = dy * dy + dx * dx + 1e-12
        # bounding box for speed
        pad = int(np.ceil(hw)) + 2
        ys = slice(max(int(min(y0, y1)) - pad, 0), min(int(max(y0, y1)) + pad, H))
        xs = slice(max(int(min(x0, x1)) - pad, 0), min(int(max(x0, x1)) + pad, W))
        Y, X = yy[ys, xs], xx[ys, xs]
        t = np.clip(((Y - y0) * dy + (X - x0) * dx) / L2, 0, 1)
        d = np.hypot(Y - (y0 + t * dy), X - (x0 + t * dx))
        mask[ys, xs] |= d <= hw


def fracture_image(shape=(512, 512), n_fractures=12, sets=((30, 15), (120, 15)),
                   length_range=(80, 350), aperture_range=(1.0, 3.0),
                   noise=0.06, seed=None):
    """2D synthetic core-slab / CT-slice image with open (dark) fractures.

    Orientations are drawn from von Mises distributions, one per joint set
    ``sets = ((mean_deg, spread_deg), ...)``; angle measured from the x-axis,
    counter-clockwise, in [0, 180).

    Returns
    -------
    img    : float image (fractures dark)
    mask   : bool ground-truth fracture pixels
    traces : list of dicts {p0, p1, length, angle_deg, aperture}
    """
    rng = np.random.default_rng(seed)
    H, W = shape
    mask = np.zeros(shape, bool)
    traces = []
    for i in range(n_fractures):
        mu, spread = sets[i % len(sets)]
        kappa = 1.0 / np.deg2rad(spread) ** 2
        theta = (np.rad2deg(rng.vonmises(np.deg2rad(2 * mu), kappa) / 2)) % 180
        L = rng.uniform(*length_range)
        cy, cx = rng.uniform(0, H), rng.uniform(0, W)
        t = np.deg2rad(theta)
        # image rows grow downwards, so "up" in angle = -y
        d = np.array([-np.sin(t), np.cos(t)])
        n_seg = 12
        s = np.linspace(-L / 2, L / 2, n_seg + 1)
        wiggle = np.cumsum(rng.normal(0, 0.8, n_seg + 1))
        wiggle -= np.linspace(wiggle[0], wiggle[-1], n_seg + 1)  # keep end points on line
        normal = np.array([d[1], -d[0]])
        pts = np.array([cy, cx]) + s[:, None] * d + wiggle[:, None] * normal
        ap = rng.uniform(*aperture_range)
        hw = np.full(n_seg, ap / 2) * rng.uniform(0.7, 1.3, n_seg)
        _draw_thick_polyline(mask, pts, np.maximum(hw, 0.5))
        traces.append(dict(p0=pts[0], p1=pts[-1], length=L, angle_deg=theta, aperture=ap))

    # rock matrix: grain-scale texture + slow illumination gradient
    tex = ndi.gaussian_filter(rng.standard_normal(shape), 2.0)
    tex = 0.06 * tex / tex.std()
    illum = 0.08 * np.linspace(-1, 1, W)[None, :]
    img = 0.65 + tex + illum
    soft = ndi.gaussian_filter(mask.astype(float), 0.7)
    img = img * (1 - 0.6 * soft)
    img = img + rng.normal(0, noise, shape)
    return img.astype(np.float32), mask, traces
