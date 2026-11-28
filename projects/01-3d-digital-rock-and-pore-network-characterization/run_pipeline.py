"""Project 01 — 3D digital rock image processing and pore-space characterisation.

    python projects/01-3d-digital-rock-and-pore-network-characterization/run_pipeline.py            # synthetic demo
    python projects/01-3d-digital-rock-and-pore-network-characterization/run_pipeline.py --raw FILE --shape 400 400 400 --voxel 3.0e-6

Stages
------
A  imaging     : truth -> simulated micro-CT (blur, noise)       [synthetic only]
B  segmentation: denoise -> Otsu (own) vs skimage -> scores vs truth
C  geometry    : porosity, percolating porosity, S2, Sv (3 ways), PSD, Euler
D  tortuosity  : geodesic tortuosity by Fast Marching
E  flow        : pore network (SNOW2) + own Hagen-Poiseuille solver -> K
F  study       : 12 rocks -> which descriptors predict permeability?
G  REV         : porosity fluctuation vs sub-volume size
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

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from compgeo import flow, io, morphology, segmentation, synthetic, tortuosity  # noqa: E402

warnings.filterwarnings("ignore")
FIG = Path(__file__).parent / "figures"
FIG.mkdir(exist_ok=True)
plt.rcParams.update({"figure.dpi": 110, "font.size": 9, "axes.spines.top": False,
                     "axes.spines.right": False})
BLUE, ORANGE, GREY = "#2a6fbb", "#e07b39", "#7a7a7a"


def characterise(pore, voxel=1.0, do_flow=True):
    """All descriptors for one binary pore volume (flow axis = 0)."""
    out = {}
    out.update(morphology.connectivity_summary(pore, axis=0))
    out["Sv_stereology"] = morphology.specific_surface_stereology(pore) / voxel
    out["Sv_marching_cubes"] = morphology.specific_surface_marching_cubes(pore, 0.5) / voxel
    r, s2 = morphology.two_point_correlation(pore)
    out["Sv_s2"] = morphology.sv_from_s2(r, s2) / voxel
    # correlation length: where (S2 - phi^2) falls to 1/e of (phi - phi^2)
    phi = pore.mean()
    g = (s2 - phi ** 2) / (phi - phi ** 2)
    out["correlation_length"] = float(r[np.argmax(g < np.exp(-1))]) * voxel
    lt = morphology.local_thickness(pore)
    out["mean_pore_radius"] = float(np.mean(lt[pore])) * voxel
    out["euler_density"] = morphology.euler_characteristic(pore) / (pore.size * voxel ** 3)
    tau = tortuosity.geodesic_tortuosity(pore, axis=0, dx=voxel)
    out["tau_geodesic"] = tau["tau_mean"]
    if do_flow and out["percolates"]:
        net = flow.extract_network(pore, voxel_size=voxel)
        out["n_pores"] = int(len(net["pore.coords"]))
        out["K_network"] = float(flow.network_permeability(net, pore.shape, 0, voxel_size=voxel))
        out["K_network_equiv"] = float(flow.network_permeability(net, pore.shape, 0, voxel_size=voxel,
                                                                 size="equivalent"))
    out["K_carman"] = float(flow.kozeny_carman(out["percolating_porosity"], out["Sv_stereology"]))
    out["K_kc_tau"] = float(flow.kozeny_carman(out["percolating_porosity"], out["Sv_stereology"],
                                               tau=out["tau_geodesic"], c0=2.0))
    return out, dict(s2=(r, s2), lt=lt, tau=tau)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", help="headerless raw greyscale volume")
    ap.add_argument("--shape", type=int, nargs=3)
    ap.add_argument("--dtype", default="uint8")
    ap.add_argument("--voxel", type=float, default=1.0, help="voxel size (any unit)")
    ap.add_argument("--size", type=int, default=128, help="cube size")
    ap.add_argument("--study", type=int, default=12, help="number of rocks in study")
    args = ap.parse_args()
    t0 = time.time()
    results = {}

    # ------------------------------------------------------------- A. imaging
    if args.raw:
        grey = io.crop_centre(io.load_raw(args.raw, args.shape, args.dtype), args.size).astype(np.float32)
        truth = None
    else:
        truth = synthetic.blobs3d((args.size,) * 3, porosity=0.22, blobiness=0.8, seed=7)
        grey = synthetic.ct_forward_model(truth, blur=1.0, noise=0.09, seed=7)
    k = grey.shape[0] // 2

    # -------------------------------------------------------- B. segmentation
    den = segmentation.denoise(grey, "median", size=3)
    t_raw = segmentation.otsu_threshold(grey)
    t_den = segmentation.otsu_threshold(den)
    from skimage.filters import threshold_otsu
    t_ref = float(threshold_otsu(den))
    pore = den < t_den
    from skimage.morphology import remove_small_objects
    pore = remove_small_objects(pore, max_size=8)  # speckle that survived
    results["thresholds"] = dict(raw=float(t_raw), denoised=float(t_den), skimage=t_ref)
    if truth is not None:
        results["segmentation_raw"] = segmentation.segmentation_scores(grey < t_raw, truth)
        results["segmentation_denoised"] = segmentation.segmentation_scores(pore, truth)

    fig, ax = plt.subplots(1, 4, figsize=(13, 3.3))
    ax[0].imshow(grey[k], cmap="gray"); ax[0].set_title("A. simulated micro-CT slice" if truth is not None else "micro-CT slice")
    ax[1].imshow(den[k], cmap="gray"); ax[1].set_title("median-filtered (3³)")
    ax[2].hist(grey.ravel()[::7], 200, color=GREY, alpha=.6, label="raw")
    ax[2].hist(den.ravel()[::7], 200, color=BLUE, alpha=.6, label="denoised")
    ax[2].axvline(t_den, color=ORANGE, lw=1.5, label=f"Otsu (own) {t_den:.3f}")
    ax[2].axvline(t_ref, color="k", ls=":", lw=1.2, label=f"skimage {t_ref:.3f}")
    ax[2].set_title("grey-level histogram"); ax[2].legend(fontsize=7, frameon=False)
    if truth is not None:
        err = np.zeros(pore[k].shape + (3,))
        err[pore[k] & truth[k]] = (0.16, 0.44, 0.73)
        err[pore[k] & ~truth[k]] = (0.88, 0.48, 0.22)
        err[~pore[k] & truth[k]] = (0.1, 0.1, 0.1)
        err[~pore[k] & ~truth[k]] = (0.95, 0.95, 0.95)
        ax[3].imshow(err)
        s = results["segmentation_denoised"]
        ax[3].set_title(f"vs truth: IoU = {s['iou']:.3f}\nblue ok · orange false · black missed")
    else:
        ax[3].imshow(pore[k], cmap="gray_r"); ax[3].set_title("segmented pore space")
    for a in ax[[0, 1, 3]]:
        a.axis("off")
    fig.tight_layout(); fig.savefig(FIG / "01_segmentation.png"); plt.close(fig)

    # watershed: individual pores
    labels = segmentation.watershed_pores(pore, min_distance=5)
    results["n_watershed_pores"] = int(labels.max())
    rng = np.random.default_rng(0)
    cmap = matplotlib.colors.ListedColormap(np.r_[[[1, 1, 1]], rng.uniform(.2, .95, (labels.max(), 3))])
    fig, ax = plt.subplots(1, 2, figsize=(7.5, 3.6))
    from scipy import ndimage as ndi
    ax[0].imshow(ndi.distance_transform_edt(pore)[k], cmap="magma"); ax[0].set_title("distance map (pore → nearest grain)")
    ax[1].imshow(labels[k], cmap=cmap, interpolation="nearest"); ax[1].set_title(f"watershed pores (n = {labels.max()})")
    for a in ax: a.axis("off")
    fig.tight_layout(); fig.savefig(FIG / "02_watershed.png"); plt.close(fig)

    # --------------------------------------------- C–E. geometry, tau, flow
    desc, extra = characterise(pore, voxel=args.voxel)
    results["descriptors"] = desc
    if truth is not None:
        results["descriptors_truth"] = characterise(truth, voxel=args.voxel)[0]

    r, s2 = extra["s2"]; lt = extra["lt"]; tau = extra["tau"]
    radii, frac = morphology.pore_size_distribution(lt, pore)
    fig, ax = plt.subplots(1, 4, figsize=(15, 3.6), layout="constrained")
    im = ax[0].imshow(np.where(pore[k], lt[k], np.nan), cmap="viridis"); ax[0].axis("off")
    ax[0].set_title("local thickness [voxel]"); plt.colorbar(im, ax=ax[0], fraction=.046)
    ax[1].bar(radii, frac, color=BLUE, width=.8); ax[1].set_xlabel("radius [voxel]"); ax[1].set_ylabel("pore-volume fraction")
    ax[1].set_title("pore-size distribution")
    phi = pore.mean()
    ax[2].plot(r, s2, color=BLUE, marker="o", ms=2.5)
    ax[2].axhline(phi ** 2, color=GREY, ls="--", lw=1); ax[2].text(38, phi ** 2 * 1.15, "φ²", ha="right", fontsize=8)
    ax[2].plot([0, 6], [phi, phi - desc["Sv_s2"] / 4 * 6], color=ORANGE, lw=1, label="slope = −Sv/4")
    ax[2].set_xlim(0, 40); ax[2].set_xlabel("r [voxel]"); ax[2].set_title("two-point correlation S₂(r)"); ax[2].legend(frameon=False, fontsize=7)
    sv = [desc["Sv_stereology"], desc["Sv_marching_cubes"], desc["Sv_s2"]]
    ax[3].bar(["2·P_L", "march. cubes", "S₂ slope"], sv, color=[BLUE, GREY, ORANGE])
    ax[3].set_title("Sv, three independent ways"); ax[3].set_ylabel("Sv [1/voxel]")
    fig.savefig(FIG / "03_geometry.png"); plt.close(fig)

    T = tau["T"]
    fig, ax = plt.subplots(1, 3, figsize=(12, 3.5))
    im = ax[0].imshow(T[:, :, k], cmap="turbo", origin="upper"); ax[0].set_title("geodesic distance from inlet (FMM)\nflow ↓, grey = grains / unreachable")
    ax[0].set_facecolor("0.85"); ax[0].set_xticks([]); ax[0].set_yticks([]); plt.colorbar(im, ax=ax[0], fraction=.046)
    ax[1].hist(tau["tau_values"], 40, color=BLUE); ax[1].set_xlabel("τ at outlet voxels"); ax[1].set_title(f"geodesic tortuosity  mean = {tau['tau_mean']:.3f}")
    d, p = tau["profile"]
    ax[2].plot(d, p, color=BLUE); ax[2].set_xlabel("depth [voxel]"); ax[2].set_ylabel("⟨τ⟩ at depth")
    ax[2].set_title("tortuosity converges with depth (REV)")
    fig.tight_layout(); fig.savefig(FIG / "04_tortuosity.png"); plt.close(fig)

    # ---------------------------------------------------------------- G. REV
    rev = morphology.rev_porosity(pore, sizes=[8, 12, 16, 24, 32, 48, 64, 96], n_samples=40)
    results["rev"] = rev.tolist()

    # -------------------------------------------------------------- F. study
    rows = []
    rng = np.random.default_rng(42)
    for i in range(args.study):
        phi_i = rng.uniform(0.12, 0.35)
        bl_i = rng.uniform(0.5, 1.5)
        im_i = synthetic.blobs3d((96,) * 3, phi_i, bl_i, seed=100 + i)
        d_i, _ = characterise(im_i, voxel=args.voxel)
        d_i.update(phi_target=phi_i, blobiness=bl_i)
        rows.append(d_i)
        print(f"  study {i + 1}/{args.study}: phi={phi_i:.3f} K={d_i.get('K_network', np.nan):.3g} tau={d_i['tau_geodesic']:.3f}")
    results["study"] = rows

    ok = [r_ for r_ in rows if "K_network" in r_]
    K = np.array([r_["K_network"] for r_ in ok])
    feats = {"φ (percolating)": "percolating_porosity", "Sv": "Sv_stereology", "τ geodesic": "tau_geodesic",
             "mean pore radius": "mean_pore_radius", "χ density": "euler_density"}
    corr = {name: float(np.corrcoef(np.array([r_[key] for r_ in ok]), np.log10(K))[0, 1]) for name, key in feats.items()}
    results["corr_with_logK"] = corr
    kc = np.array([r_["K_carman"] for r_ in ok]); kct = np.array([r_["K_kc_tau"] for r_ in ok])
    results["kc_log_rmse"] = dict(carman=float(np.sqrt(np.mean(np.log10(kc / K) ** 2))),
                                  kc_tau=float(np.sqrt(np.mean(np.log10(kct / K) ** 2))))

    fig, ax = plt.subplots(1, 3, figsize=(13, 3.6))
    phis = np.array([r_["percolating_porosity"] for r_ in ok]); taus = np.array([r_["tau_geodesic"] for r_ in ok])
    sc = ax[0].scatter(phis, K, c=taus, cmap="viridis", s=30); ax[0].set_yscale("log")
    ax[0].set_xlabel("percolating porosity"); ax[0].set_ylabel("K network [voxel²]"); plt.colorbar(sc, ax=ax[0], label="τ")
    ax[0].set_title("permeability vs porosity")
    lo, hi = K.min() / 3, K.max() * 3
    ax[1].loglog(K, kc, "o", color=GREY, ms=5, label=f"Carman φ³/5Sv²  (rmse {results['kc_log_rmse']['carman']:.2f} dec)")
    ax[1].loglog(K, kct, "o", color=ORANGE, ms=5, label=f"KC with FMM τ  (rmse {results['kc_log_rmse']['kc_tau']:.2f} dec)")
    ax[1].plot([lo, hi], [lo, hi], "k--", lw=.8); ax[1].set_xlabel("K network"); ax[1].set_ylabel("K Kozeny–Carman")
    ax[1].legend(frameon=False, fontsize=7); ax[1].set_title("empirical model vs network model")
    ax[2].barh(list(corr), list(corr.values()), color=[BLUE if v > 0 else ORANGE for v in corr.values()])
    ax[2].axvline(0, color="k", lw=.6); ax[2].set_xlim(-1, 1); ax[2].set_title("correlation with log₁₀ K")
    fig.tight_layout(); fig.savefig(FIG / "05_permeability_study.png"); plt.close(fig)

    fig, ax = plt.subplots(figsize=(4.6, 3.3))
    ax.errorbar(rev[:, 0], rev[:, 1], yerr=rev[:, 2], color=BLUE, capsize=3, marker="o", ms=3)
    ax.axhline(pore.mean(), color=GREY, ls="--", lw=1)
    ax.set_xlabel("sub-volume edge [voxel]"); ax.set_ylabel("porosity (mean ± sd)"); ax.set_title("REV: porosity fluctuations shrink with size")
    fig.tight_layout(); fig.savefig(FIG / "06_rev.png"); plt.close(fig)

    results["runtime_s"] = time.time() - t0
    with open(Path(__file__).parent / "results.json", "w") as f:
        json.dump(results, f, indent=2, default=float)
    print(json.dumps({k_: v for k_, v in results.items() if k_ not in ("study", "rev")}, indent=2, default=float))


if __name__ == "__main__":
    main()
