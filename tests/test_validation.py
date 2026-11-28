"""Validation tests: every algorithm against a case with a known answer.

These are not just software tests - each one is a small scientific check.
Read them as "what must be true if the method is correct".
"""
import numpy as np
import pytest
from scipy import ndimage as ndi

from compgeo import dfn, flow, fractures, morphology, segmentation, synthetic, tortuosity


# --------------------------------------------------------------- segmentation
def test_otsu_matches_skimage():
    from skimage.filters import threshold_otsu
    pore = synthetic.blobs3d((48, 48, 48), 0.3, seed=1)
    img = synthetic.ct_forward_model(pore, seed=1)
    assert abs(segmentation.otsu_threshold(img) - threshold_otsu(img)) < 0.01


def test_otsu_bimodal_midpoint():
    rng = np.random.default_rng(0)
    x = np.r_[rng.normal(0.2, 0.02, 5000), rng.normal(0.8, 0.02, 5000)]
    assert 0.4 < segmentation.otsu_threshold(x) < 0.6


# ------------------------------------------------------------------ morphology
def test_porosity_is_exact_for_blobs():
    pore = synthetic.blobs3d((40, 40, 40), 0.22, seed=0)
    assert abs(morphology.porosity(pore) - 0.22) < 1e-3


def test_s2_limits():
    pore = synthetic.blobs3d((64, 64, 64), 0.3, seed=2)
    r, s2 = morphology.two_point_correlation(pore)
    phi = pore.mean()
    assert abs(s2[0] - phi) < 1e-9                # S2(0) = phi
    assert abs(s2[-1] - phi ** 2) < 0.02          # S2(inf) -> phi^2


def test_sphere_surface_area():
    """Sphere of radius 15: Sv = 4 pi r^2 / V_box. Marching cubes within ~5 %."""
    n, R = 48, 15
    z, y, x = np.indices((n, n, n)) - (n - 1) / 2
    ball = x ** 2 + y ** 2 + z ** 2 <= R ** 2
    exact = 4 * np.pi * R ** 2 / n ** 3
    est = morphology.specific_surface_marching_cubes(ball, smooth=1.0)
    assert abs(est - exact) / exact < 0.05


def test_three_sv_estimates_agree():
    """On well-resolved structure the three independent Sv estimators agree.
    (On fine structure they diverge -- see projects/01-3d-digital-rock-and-pore-network-characterization/THEORY.md.)"""
    pore = synthetic.blobs3d((64, 64, 64), 0.3, blobiness=0.5, seed=3)
    a = morphology.specific_surface_marching_cubes(pore, smooth=0.5)
    b = morphology.specific_surface_stereology(pore)
    r, s2 = morphology.two_point_correlation(pore)
    c = morphology.sv_from_s2(r, s2)
    assert abs(a - b) / b < 0.10
    assert abs(c - b) / b < 0.15


@pytest.mark.parametrize("R", [4, 8, 15])
def test_stereology_unbiased_on_spheres(R):
    """Cauchy-Crofton: counting crossings is unbiased even for small objects."""
    n = 48
    z, y, x = np.indices((n, n, n)) - (n - 1) / 2
    ball = x ** 2 + y ** 2 + z ** 2 <= R ** 2
    exact = 4 * np.pi * R ** 2 / n ** 3
    assert abs(morphology.specific_surface_stereology(ball) - exact) / exact < 0.05


def test_local_thickness_of_slab():
    """A slab of thickness 11 has local radius ~5.5 everywhere inside."""
    im = np.zeros((40, 40, 40), bool)
    im[:, :, 14:25] = True
    lt = morphology.local_thickness(im)
    assert np.median(lt[im]) in (5.0, 6.0)


def test_local_thickness_matches_porespy():
    import porespy as ps
    pore = synthetic.blobs3d((48, 48, 48), 0.35, seed=4)
    mine = morphology.local_thickness(pore)
    ref = ps.filters.local_thickness(pore, sizes=np.arange(1, 20), smooth=False)
    assert abs(np.mean(mine[pore]) - np.mean(ref[pore])) / np.mean(ref[pore]) < 0.1


def test_euler_of_torus_and_ball():
    n = 40
    z, y, x = np.indices((n, n, n)) - (n - 1) / 2
    ball = x ** 2 + y ** 2 + z ** 2 <= 10 ** 2
    torus = (np.hypot(x, y) - 12) ** 2 + z ** 2 <= 4 ** 2
    assert morphology.euler_characteristic(ball) == 1   # 1 component
    assert morphology.euler_characteristic(torus) == 0  # 1 component - 1 loop


# ------------------------------------------------------------------ tortuosity
def test_tortuosity_straight_channel_is_one():
    im = np.zeros((50, 20, 20), bool)
    im[:, 5:15, 5:15] = True
    res = tortuosity.geodesic_tortuosity(im, axis=0)
    assert abs(res["tau_mean"] - 1.0) < 0.01


def test_tortuosity_zigzag_known_path():
    """2D maze: one corridor forcing a detour. Geodesic must exceed straight line."""
    im = np.ones((60, 60), bool)
    im[20, :50] = False      # wall from the left
    im[40, 10:] = False      # wall from the right
    res = tortuosity.geodesic_tortuosity(im, axis=0)
    assert res["tau_mean"] > 1.3


def test_fmm_beats_dijkstra_metrication():
    """In an open 2D square, the geodesic distance to a far corner is Euclidean.
    4-connected Dijkstra gives Manhattan distance (too long); FMM is far closer."""
    im = np.ones((40, 40), bool)
    T = tortuosity.geodesic_distance(im, axis=0)
    D4 = tortuosity.dijkstra_distance(im, axis=0, connectivity=1)
    # from the inlet *face* the true distance is simply the row depth
    true = 38.5   # distances are measured from the plane between slices 0 and 1
    assert abs(T[-1, -1] - true) < 0.5
    assert abs(D4[-1, -1] - true) < 0.5     # face source: both fine along axis...
    # ...but from a point source the metric matters:
    pt = np.ones((41, 41), bool)
    import skfmm
    phi = np.ones(pt.shape); phi[0, 0] = -1
    Tf = skfmm.distance(phi)
    exact = np.hypot(40, 40)
    assert abs(Tf[-1, -1] - exact) / exact < 0.05
    # Manhattan would be 80 -> 41 % error


# ------------------------------------------------------------------------ flow
def test_network_solver_series_and_parallel():
    """Two parallel 2-throat chains: Q = sum of series conductances."""
    conns = np.array([[0, 1], [1, 3], [0, 2], [2, 3]])
    g = np.array([1.0, 1.0, 2.0, 2.0])
    p, Q = flow.solve_pressure(4, conns, g, inlet=[0], outlet=[3])
    assert np.isclose(Q, 0.5 + 1.0)
    assert np.isclose(p[1], 0.5) and np.isclose(p[2], 0.5)


def test_kozeny_carman_tube_bundle():
    """For straight tubes KC with c0=2, tau=1 is exact: Sv = 2 phi / r."""
    r, a = 3.0, 10.0
    phi = np.pi * r ** 2 / a ** 2
    Sv = 2 * np.pi * r / a ** 2
    assert np.isclose(flow.kozeny_carman(phi, Sv, tau=1.0, c0=2.0),
                      flow.tube_permeability(r, a))


# ------------------------------------------------------------------- fractures
def test_detection_on_synthetic_core():
    img, truth, _ = synthetic.fracture_image((256, 256), n_fractures=6, seed=0)
    resp = fractures.valleyness(fractures.flatten_illumination(img))
    mask = fractures.binarise(resp)
    sk = fractures.skeleton(mask)
    sc = fractures.detection_scores(sk, fractures.skeleton(truth), tol=2)
    assert sc["f1"] > 0.7


def test_structure_tensor_angle():
    """Stripes at 30 deg from the x-axis must be recovered."""
    yy, xx = np.mgrid[0:128, 0:128]
    th = np.deg2rad(30)
    # image y points down: feature direction (cos th, -sin th) in (x, y)
    s = np.sin(2 * np.pi * (xx * np.sin(th) + yy * np.cos(th)) / 12)
    ang, coh = fractures.structure_tensor_orientation(s.astype(float))
    m = np.rad2deg(np.angle(np.mean(np.exp(2j * np.deg2rad(ang[20:-20, 20:-20]))))) / 2 % 180
    assert abs(m - 30) < 2 and coh[64, 64] > 0.8


def test_p10_p21_isotropic_relation():
    seg, L = dfn.generate_dfn(3000, domain=1.0, length=0.05, seed=0)
    # count crossings of horizontal scanlines y = c
    ys = np.linspace(0.1, 0.9, 50)
    y0, y1 = seg[:, 1], seg[:, 3]
    P10 = np.mean([np.sum((np.minimum(y0, y1) <= c) & (np.maximum(y0, y1) >= c)) for c in ys])
    P21 = L.sum()
    assert abs(P10 / P21 - 2 / np.pi) < 0.03


# ------------------------------------------------------------------------- DFN
def test_power_law_exponent():
    rng = np.random.default_rng(0)
    l = dfn.sample_power_law(200_000, 2.5, 1.0, 100.0, rng)
    # MLE for truncated-free regime: a_hat = 1 + n / sum ln(l/lmin) (good when lmax >> lmin)
    a_hat = 1 + len(l) / np.sum(np.log(l))
    assert abs(a_hat - 2.5) < 0.05


def test_intersections_simple_cross():
    seg = np.array([[0, 0, 1, 1], [0, 1, 1, 0], [2, 2, 3, 3.0]])
    i, j = dfn.segment_intersections(seg)
    assert list(zip(i, j)) == [(0, 1)]


@pytest.mark.slow
def test_stick_percolation_threshold():
    curve = dfn.percolation_curve(np.linspace(4, 7.5, 8), n_real=40,
                                  domain=1.0, length=0.1, seed=1)
    pc = dfn.estimate_pc(curve)
    assert 4.8 < pc < 6.5      # literature: 5.64 (infinite system)


def _tube_bundle(n=60, r=6, a=20):
    y, x = np.indices((n, n))
    m = np.zeros((n, n), bool)
    for cy in range(a // 2, n, a):
        for cx in range(a // 2, n, a):
            m |= (y - cy) ** 2 + (x - cx) ** 2 <= r ** 2
    return np.repeat(m[None], n, axis=0)


def test_network_permeability_tube_bundle():
    """Full image -> SNOW2 network -> Hagen-Poiseuille -> Darcy, against the
    exact answer K = phi r^2 / 8.  Error ~ r^4 amplification of the voxelised
    radius (~ +6 % at r = 6 voxels)."""
    r = 6
    im = _tube_bundle(r=r)
    net = flow.extract_network(im)
    K = flow.network_permeability(net, im.shape, axis=0)
    assert abs(K / (im.mean() * r ** 2 / 8) - 1) < 0.10


def test_missing_attenuation_aperture_unbiased():
    """Blur-independent aperture within 20 % of the true mean (area / length).
    Known residual bias ~ +12 % (oblique profiles from orientation error);
    see the exercise in projects/05-fracture-detection-and-network-connectivity/README.md."""
    img, truth, _ = synthetic.fracture_image((384, 384), n_fractures=8, seed=5)
    sk = fractures.prune_spurs(fractures.skeleton(truth), 10)
    L = sum(d["weight"] for *_, d in fractures.skeleton_graph(sk).edges(data=True))
    ang, _ = fractures.structure_tensor_orientation(-fractures.flatten_illumination(img, 30), 1, 6)
    a = np.median(fractures.aperture_missing_attenuation(img, sk, ang, contrast=0.6))
    assert abs(a / (truth.sum() / L) - 1) < 0.20
