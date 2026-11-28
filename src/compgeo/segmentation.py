"""Segmentation: grey-scale image -> phases.

Implemented from scratch first, then checked against scikit-image, so you
know exactly what the library is doing.

otsu_threshold      : Otsu (1979) maximisation of between-class variance
denoise             : median / non-local means pre-filtering
watershed_pores     : split the connected pore space into individual pores
segmentation_scores : accuracy, IoU, Dice, porosity bias vs ground truth
"""
from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi


def otsu_threshold(img, nbins=256):
    """Otsu threshold, written out explicitly.

    For a threshold t splitting the histogram into classes 0 (<= t) and 1:

        w0(t)   = sum_{i<=t} p_i                  (class probability)
        mu(t)   = sum_{i<=t} i * p_i              (cumulative mean)
        mu_T    = sum_i i * p_i                   (global mean)
        s_B^2(t)= (mu_T w0 - mu)^2 / (w0 (1-w0))  (between-class variance)

    Maximising s_B^2 is equivalent to minimising the within-class variance,
    because s_W^2 + s_B^2 = s_T^2 is constant.
    """
    hist, edges = np.histogram(np.asarray(img).ravel(), bins=nbins)
    centres = 0.5 * (edges[:-1] + edges[1:])
    p = hist / hist.sum()
    w0 = np.cumsum(p)
    mu = np.cumsum(p * centres)
    mu_T = mu[-1]
    with np.errstate(divide="ignore", invalid="ignore"):
        sB2 = (mu_T * w0 - mu) ** 2 / (w0 * (1 - w0))
    sB2 = np.nan_to_num(sB2)
    # Subtle point: if the two modes are perfectly separated, sB2 is constant
    # over every empty bin between them, and argmax would return the *edge*
    # of the first mode. Take the middle of the plateau of maximal values.
    best = np.flatnonzero(sB2 >= sB2.max() * (1 - 1e-9))
    return 0.5 * (centres[best[0]] + centres[best[-1]])


def denoise(img, method="median", size=3, h=None):
    """Edge-preserving noise reduction before thresholding.

    median : robust to salt-and-pepper, preserves edges better than Gaussian
    nlm    : non-local means (scikit-image), best quality, slower
    """
    if method == "median":
        return ndi.median_filter(img, size=size)
    if method == "gaussian":
        return ndi.gaussian_filter(img, size / 3)
    if method == "nlm":
        from skimage.restoration import denoise_nl_means, estimate_sigma
        sigma = float(np.mean(estimate_sigma(img)))
        return denoise_nl_means(img, h=h or 0.8 * sigma, sigma=sigma,
                                patch_size=3, patch_distance=3, fast_mode=True)
    raise ValueError(method)


def watershed_pores(pore, min_distance=4, sigma=0.5):
    """Marker-based watershed on the distance map (the classic approach).

    1. distance transform D: distance of each pore voxel to the nearest grain
    2. local maxima of D = pore *bodies* (centres of the largest spheres)
    3. flood -D from those markers; the watershed lines fall on the
       constrictions = pore *throats*.

    Over-segmentation is the main failure mode; `min_distance` and the
    smoothing `sigma` control it (SNOW, Gostick 2017, is a refinement).
    """
    from skimage.feature import peak_local_max
    from skimage.segmentation import watershed

    D = ndi.distance_transform_edt(pore)
    Ds = ndi.gaussian_filter(D, sigma) if sigma else D
    coords = peak_local_max(Ds, min_distance=min_distance, labels=pore.astype(int),
                            exclude_border=False)
    markers = np.zeros(pore.shape, np.int32)
    markers[tuple(coords.T)] = np.arange(1, len(coords) + 1)
    return watershed(-Ds, markers, mask=pore)


def segmentation_scores(pred, truth):
    pred, truth = np.asarray(pred, bool), np.asarray(truth, bool)
    tp = np.sum(pred & truth)
    fp = np.sum(pred & ~truth)
    fn = np.sum(~pred & truth)
    tn = np.sum(~pred & ~truth)
    return dict(
        accuracy=(tp + tn) / pred.size,
        iou=tp / (tp + fp + fn),
        dice=2 * tp / (2 * tp + fp + fn),
        porosity_pred=pred.mean(),
        porosity_true=truth.mean(),
    )
