"""Project 05 - Fracture detection and network connectivity analysis.

    python projects/05-fracture-detection-and-network-connectivity/run_pipeline.py              # synthetic core image
    python projects/05-fracture-detection-and-network-connectivity/run_pipeline.py --image core.jpg --px 0.1   # mm per pixel

Stages
------
A  image        : synthetic core slab with two joint sets (truth known)
B  enhancement  : own Hessian valleyness vs. skimage Frangi / Sato
C  traces       : skeleton -> branches -> length, orientation, aperture; Hough check
D  topology     : I / Y / X nodes, connections per branch (Sanderson & Nixon 2015)
E  intensities  : P10 (scanlines), P20, P21 - detected vs. truth
F  connectivity : does the detected network span the sample?
G  DFN study    : stick percolation threshold; effect of length distribution & orientation
"""
from __future__ import annotations

import argparse
import json
import sys
import time
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from compgeo import dfn, fractures, synthetic  # noqa: E402

warnings.filterwarnings("ignore")
FIG = Path(__file__).parent / "figures"
FIG.mkdir(exist_ok=True)
plt.rcParams.update({"figure.dpi": 110, "font.size": 9, "axes.spines.top": False,
                     "axes.spines.right": False})
BLUE, ORANGE, GREY = "#2a6fbb", "#e07b39", "#7a7a7a"


def skeleton_length(sk):
    G = fractures.skeleton_graph(sk)
    return sum(d["weight"] for *_, d in G.edges(data=True))


def node_topology(sk):
    """Classify skeleton nodes: I (tips, degree 1), Y (degree 3), X (degree >= 4).

    Pixel skeletons turn an X crossing into two nearby Y nodes, so junction
    pixels within 3 px are merged into one node first, and its degree is the
    number of distinct branches leaving the cluster.
    """
    G = fractures.skeleton_graph(sk)
    deg = dict(G.degree())
    tips = sum(1 for d in deg.values() if d == 1)
    jmask = np.zeros(sk.shape, bool)
    for (y, x), d in deg.items():
        if d >= 3:
            jmask[y, x] = True
    lab, n = ndi.label(ndi.binary_dilation(jmask, iterations=2) & ndi.binary_dilation(sk, iterations=2))
    nY = nX = 0
    br = sk & ~ndi.binary_dilation(jmask, iterations=3)
    brlab, _ = ndi.label(br, structure=np.ones((3, 3)))
    for k in range(1, n + 1):
        ring = ndi.binary_dilation(lab == k, iterations=2)
        nb = len(np.setdiff1d(np.unique(brlab[ring]), [0]))
        if nb == 3:
            nY += 1
        elif nb >= 4:
            nX += 1
    NB = (tips + 3 * nY + 4 * nX) / 2
    return dict(I=tips, Y=nY, X=nX, branches=NB,
                connections_per_branch=(3 * nY + 4 * nX) / NB if NB else 0.0)


def rose(ax, angles, weights, color, label):
    bins = np.deg2rad(np.arange(0, 361, 10))
    a = np.deg2rad(np.r_[angles, np.asarray(angles) + 180])
    w = np.r_[weights, weights]
    h, _ = np.histogram(a, bins, weights=w)
    ax.bar(bins[:-1], h / h.max(), width=np.deg2rad(10), align="edge", color=color, alpha=.55,
           edgecolor="white", lw=.4, label=label)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--image", help="core photograph or CT slice")
    ap.add_argument("--px", type=float, default=1.0, help="pixel size (e.g. mm)")
    ap.add_argument("--realisations", type=int, default=60)
    args = ap.parse_args()
    t0 = time.time()
    res = {}

    # ------------------------------------------------------------------ A
    if args.image:
        from skimage import color, io
        img = io.imread(args.image)
        img = color.rgb2gray(img[..., :3]) if img.ndim == 3 else img.astype(float)
        img = img.astype(np.float32); truth = None; true_traces = []
    else:
        img, truth, true_traces = synthetic.fracture_image((512, 512), n_fractures=14, seed=3)
    H, W = img.shape
    area = H * W * args.px ** 2

    # ------------------------------------------------------------------ B
    flat = fractures.flatten_illumination(img, 30)
    sig = (1, 1.5, 2, 3)
    resp_own = fractures.valleyness(flat, sig)
    from skimage.filters import frangi, sato
    resp_frangi = frangi(flat, sigmas=sig, black_ridges=True); resp_frangi /= resp_frangi.max()
    resp_sato = sato(flat, sigmas=sig, black_ridges=True); resp_sato /= resp_sato.max()
    masks, skels, scores = {}, {}, {}
    truth_sk = fractures.prune_spurs(fractures.skeleton(truth), 10) if truth is not None else None
    for name, r in [("own Hessian", resp_own), ("Frangi", resp_frangi), ("Sato", resp_sato)]:
        m = fractures.binarise(r, min_size=80)
        masks[name], skels[name] = m, fractures.prune_spurs(fractures.skeleton(m), 10)
        if truth is not None:
            scores[name] = fractures.detection_scores(skels[name], truth_sk, tol=3)
    res["detection_scores"] = scores
    best = "own Hessian"
    mask, sk = masks[best], skels[best]

    fig, ax = plt.subplots(1, 4, figsize=(15, 4), layout="constrained")
    ax[0].imshow(img, cmap="gray"); ax[0].set_title("A. core image (synthetic)" if truth is not None else "core image")
    ax[1].imshow(resp_own, cmap="magma"); ax[1].set_title("B. own Hessian valleyness")
    ax[2].imshow(resp_sato, cmap="magma"); ax[2].set_title("skimage Sato (reference)")
    ov = np.dstack([img / img.max()] * 3)
    if truth is not None:
        ov[ndi.binary_dilation(truth_sk, iterations=1)] = (0.1, 0.1, 0.1)
    ov[ndi.binary_dilation(sk, iterations=1)] = (0.88, 0.48, 0.22)
    ax[3].imshow(ov)
    ttl = "detected (orange)" + (" vs truth (black)" if truth is not None else "")
    if truth is not None:
        ttl += f"\nF1 = {scores[best]['f1']:.2f}"
    ax[3].set_title(ttl)
    for a in ax: a.axis("off")
    fig.savefig(FIG / "01_detection.png"); plt.close(fig)

    # ------------------------------------------------------------------ C
    dist = ndi.distance_transform_edt(mask)
    traces = fractures.extract_traces(sk, dist, min_length=12)
    hough = fractures.hough_traces(sk, threshold=30, min_line_length=30, max_line_gap=10)
    st_angle, st_coh = fractures.structure_tensor_orientation(-flat, 1.0, 6.0)
    res["n_branches_detected"] = len(traces)
    res["n_true_fractures"] = len(true_traces)

    # apertures: compare to truth at the same skeleton positions
    # synthetic contrast: open pixel = 0.4 x background -> 0.6 (calibrate on real data)
    ap_ma = fractures.aperture_missing_attenuation(img, sk, st_angle, contrast=0.6)
    res["aperture_px"] = dict(mask_width_median=float(np.median(2 * dist[sk])),
                              missing_attenuation_median=float(np.median(ap_ma)))
    if truth is not None:
        res["aperture_px"]["truth_area_over_length"] = float(truth.sum() / skeleton_length(truth_sk))
        res["aperture_px"]["truth_nominal_median"] = float(np.median([t["aperture"] for t in true_traces]))

    fig = plt.figure(figsize=(14, 4), layout="constrained")
    a0 = fig.add_subplot(141)
    a0.imshow(img, cmap="gray", alpha=.5)
    cm = plt.get_cmap("hsv")
    for t in traces:
        P = t["pixels"]; a0.plot(P[:, 1], P[:, 0], ".", ms=1, color=cm(t["angle_deg"] / 180))
    a0.set_title(f"C. {len(traces)} branches, colour = strike"); a0.axis("off")
    a1 = fig.add_subplot(142, projection="polar")
    if true_traces:
        rose(a1, [t["angle_deg"] for t in true_traces], [t["length"] for t in true_traces], GREY, "truth")
    rose(a1, [t["angle_deg"] for t in traces], [t["length"] for t in traces], ORANGE, "detected")
    a1.set_title("length-weighted rose"); a1.set_yticklabels([]); a1.legend(fontsize=7, loc="upper left", bbox_to_anchor=(-0.25, 1.12), frameon=False)
    a2 = fig.add_subplot(143, projection="polar")
    if hough:
        rose(a2, [h["angle_deg"] for h in hough], [h["length"] for h in hough], BLUE, "Hough")
    sel = st_coh > 0.5
    rose(a2, st_angle[sel][::50], st_coh[sel][::50], GREY, "structure tensor")
    a2.set_title("independent checks"); a2.set_yticklabels([]); a2.legend(fontsize=7, loc="upper left", bbox_to_anchor=(-0.25, 1.12), frameon=False)
    a3 = fig.add_subplot(144)
    a3.hist([t["length"] * args.px for t in traces], bins=15, color=BLUE)
    a3.set_xlabel("branch length"); a3.set_title("branch length distribution")
    fig.savefig(FIG / "02_traces_orientation.png"); plt.close(fig)

    # ------------------------------------------------------------------ D
    topo = node_topology(sk)
    res["topology_detected"] = topo
    if truth is not None:
        res["topology_truth"] = node_topology(truth_sk)

    # ------------------------------------------------------------------ E
    L_det = skeleton_length(sk) * args.px
    inten = dict(P21=L_det / area, P20=len(traces) / area,
                 P10_horizontal=fractures.p10_scanlines(sk, 40, axis=1) / args.px,
                 P10_vertical=fractures.p10_scanlines(sk, 40, axis=0) / args.px)
    res["intensity_detected"] = inten
    if truth is not None:
        L_true = skeleton_length(truth_sk) * args.px
        res["intensity_truth"] = dict(P21=L_true / area,
                                      P10_horizontal=fractures.p10_scanlines(truth_sk, 40, axis=1) / args.px,
                                      P10_vertical=fractures.p10_scanlines(truth_sk, 40, axis=0) / args.px)

    # ------------------------------------------------------------------ F
    lab, n = ndi.label(sk, structure=np.ones((3, 3)))
    left = set(np.unique(lab[:, :3])) - {0}; right = set(np.unique(lab[:, -3:])) - {0}
    top = set(np.unique(lab[:3, :])) - {0}; bottom = set(np.unique(lab[-3:, :])) - {0}
    sizes = np.bincount(lab.ravel())[1:]
    if truth is not None:
        lt_, _ = ndi.label(truth_sk, structure=np.ones((3, 3)))
        res["image_connectivity_truth"] = dict(
            spans_left_right=bool((set(np.unique(lt_[:, :3])) - {0}) & (set(np.unique(lt_[:, -3:])) - {0})),
            spans_top_bottom=bool((set(np.unique(lt_[:3])) - {0}) & (set(np.unique(lt_[-3:])) - {0})))
    res["image_connectivity"] = dict(n_clusters=int(n), largest_cluster_fraction=float(sizes.max() / sizes.sum()),
                                     spans_left_right=bool(left & right), spans_top_bottom=bool(top & bottom))

    fig, ax = plt.subplots(1, 2, figsize=(9, 4), layout="constrained")
    rng = np.random.default_rng(1)
    cmap = matplotlib.colors.ListedColormap(np.r_[[[1, 1, 1]], rng.uniform(.15, .9, (n, 3))])
    ax[0].imshow(ndi.grey_dilation(lab, size=3), cmap=cmap, interpolation="nearest")
    c = res["image_connectivity"]
    ax[0].set_title(f"F. {n} clusters · spans L–R: {c['spans_left_right']} · T–B: {c['spans_top_bottom']}"); ax[0].axis("off")
    names = ["I", "Y", "X"]
    w = 0.38
    ax[1].bar(np.arange(3) - w / 2, [topo[k] for k in names], w, color=ORANGE, label="detected")
    if truth is not None:
        tt = res["topology_truth"]; ax[1].bar(np.arange(3) + w / 2, [tt[k] for k in names], w, color=GREY, label="truth")
    ax[1].set_xticks(range(3), ["I (tips)", "Y (abutting)", "X (crossing)"])
    ax[1].set_title(f"D. node topology · C_B = {topo['connections_per_branch']:.2f}"); ax[1].legend(frameon=False)
    fig.savefig(FIG / "03_connectivity_topology.png"); plt.close(fig)

    # ------------------------------------------------------------------ G
    print("  DFN Monte Carlo ...")
    ps_ = np.linspace(2.5, 10.0, 12)
    nr = args.realisations
    curves = {
        "isotropic, constant l": dfn.percolation_curve(ps_, nr, 1.0, 0.1, seed=1),
        "isotropic, constant l (L/l = 20)": dfn.percolation_curve(ps_, max(nr // 2, 10), 1.0, 0.05, seed=2),
        "two orthogonal sets (0°, 90°)": dfn.percolation_curve(ps_, nr, 1.0, 0.1, seed=3, sets=[(0, 30, 1), (90, 30, 1)]),
        "one sub-parallel set (∥ flow)": dfn.percolation_curve(ps_, nr, 1.0, 0.1, seed=4, sets=[(0, 30, 1)]),
    }
    res["percolation_pc"] = {k: dfn.estimate_pc(v) for k, v in curves.items()}

    # power-law networks: same P21, different exponent
    pl = {}
    for a in (2.0, 2.5, 3.5):
        rows = []
        for s in range(30):
            seg, L = dfn.generate_dfn(4000, 1.0, length=0.02, length_dist="powerlaw", a=a, lmax=1.0, seed=1000 + s)
            # keep fractures until a common P21 = 40 (same total trace length per area)
            keep = np.cumsum(L) <= 40.0
            st = dfn.network_stats(seg[keep], L[keep])
            rows.append(st)
        pl[a] = dict(P_percolation=float(np.mean([r["percolates"] for r in rows])),
                     largest_cluster=float(np.mean([r["largest_cluster_fraction"] for r in rows])),
                     p_dimensionless=float(np.mean([r["p_dimensionless"] for r in rows])),
                     n_fractures=float(np.mean([r["n_fractures"] for r in rows])))
    res["powerlaw_same_P21"] = pl

    fig, ax = plt.subplots(1, 3, figsize=(14, 4), layout="constrained")
    seg, L = dfn.generate_dfn(int(6.0 / 0.01), 1.0, 0.1, seed=9)
    G = dfn.connectivity_graph(seg)
    import networkx as nx
    comp = nx.node_connected_component(G, "IN") if nx.has_path(G, "IN", "OUT") else set()
    for k, s in enumerate(seg):
        ax[0].plot(s[[0, 2]], s[[1, 3]], color=ORANGE if k in comp else GREY, lw=.8)
    ax[0].set_xlim(0, 1); ax[0].set_ylim(0, 1); ax[0].set_aspect("equal")
    ax[0].set_title("G. DFN at p = 6 (orange = spanning cluster)")
    for (k, v), col, ls in zip(curves.items(), [BLUE, "k", ORANGE, GREY], ["-", ":", "-", "-"]):
        ax[1].plot(v[:, 0], v[:, 1], ls, color=col, marker="o", ms=3, label=f"{k}  p_c ≈ " + (f"{res['percolation_pc'][k]:.2f}" if np.isfinite(res['percolation_pc'][k]) else f"> {ps_[-1]:.0f}"))
    ax[1].axvline(5.64, color="k", lw=.6, ls="--"); ax[1].text(5.7, 0.05, "5.64 (infinite system)", fontsize=7)
    ax[1].set_xlabel("dimensionless density p = Σl² / A"); ax[1].set_ylabel("P(percolation, left→right)")
    ax[1].legend(fontsize=6.5, frameon=False, loc="upper left"); ax[1].set_title("stick percolation")
    aa = list(pl)
    ax[2].bar([str(a) for a in aa], [pl[a]["P_percolation"] for a in aa], color=BLUE, alpha=.8, label="P(percolation)")
    ax[2].plot([str(a) for a in aa], [pl[a]["largest_cluster"] for a in aa], "o-", color=ORANGE, label="largest cluster fraction")
    for i_, a in enumerate(aa):
        ax[2].text(i_, 0.02, f"p = {pl[a]['p_dimensionless']:.1f}", ha="center", fontsize=7, color="white")
    ax[2].set_xlabel("power-law exponent a  (n(l) ∝ l⁻ᵃ)"); ax[2].set_ylim(0, 1.05)
    ax[2].set_title("same P21, different length laws"); ax[2].legend(frameon=False, fontsize=7)
    fig.savefig(FIG / "04_dfn_percolation.png"); plt.close(fig)

    res["runtime_s"] = time.time() - t0
    with open(Path(__file__).parent / "results.json", "w") as f:
        json.dump(res, f, indent=2, default=float)
    print(json.dumps(res, indent=2, default=float))


if __name__ == "__main__":
    main()
