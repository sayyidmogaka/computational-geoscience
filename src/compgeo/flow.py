"""Permeability: pore-network model written from scratch + empirical models.

Pipeline
--------
1. Extract a pore network from the image (PoreSpy SNOW2: watershed pores,
   throats on the watershed boundaries).
2. Give every throat a hydraulic conductance g from Hagen–Poiseuille,
        g = pi r^4 / (8 mu L)            (flow in a cylinder),
   using a pore–throat–pore "conduit" (three resistors in series).
3. Mass conservation at every pore i:  sum_j g_ij (p_i - p_j) = 0
   -> sparse linear system  A p = b  (a graph Laplacian).
4. Impose p = 1 at inlet pores and p = 0 at outlet pores, solve,
   compute total flow Q, then Darcy:  K = Q mu L / (A dP).

Units: if the voxel size is 1 the permeability is in voxel^2.  Multiply by
(voxel size in m)^2 for m^2; 1 darcy = 9.869233e-13 m^2.
"""
from __future__ import annotations

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

DARCY = 9.869233e-13  # m^2


def extract_network(pore, voxel_size=1.0):
    import porespy as ps
    snow = ps.networks.snow2(pore.astype(int), voxel_size=voxel_size,
                             boundary_width=3)
    return snow.network


def conduit_conductance(net, mu=1.0):
    """Hagen–Poiseuille conductance of each pore-throat-pore conduit."""
    c = net["throat.conns"]
    rp = net["pore.inscribed_diameter"] / 2
    rt = net["throat.inscribed_diameter"] / 2
    xyz = net["pore.coords"]
    Lct = np.linalg.norm(xyz[c[:, 0]] - xyz[c[:, 1]], axis=1)
    r1, r2 = rp[c[:, 0]], rp[c[:, 1]]
    L1, L2 = 0.5 * r1, 0.5 * r2                     # half of each pore body used
    # Boundary pores are artificial (thin slabs added by SNOW2 so the inlet and
    # outlet can be labelled). They must add no resistance -- otherwise their
    # small inscribed size chokes the whole network (found in the tube test).
    b = net.get("pore.boundary", np.zeros(len(rp), bool))
    L1 = np.where(b[c[:, 0]], 0.0, L1)
    L2 = np.where(b[c[:, 1]], 0.0, L2)
    Lt = np.maximum(Lct - L1 - L2, 1e-3 * Lct)       # remaining length = throat
    hp = lambda r, L: np.pi * np.maximum(r, 1e-6) ** 4 / (8 * mu * L)
    res = Lt / hp(rt, 1.0)
    res = res + np.where(L1 > 0, L1 / hp(r1, 1.0), 0) + np.where(L2 > 0, L2 / hp(r2, 1.0), 0)
    return 1.0 / res


def solve_pressure(n_pores, conns, g, inlet, outlet, p_in=1.0, p_out=0.0):
    """Solve the network Laplacian with Dirichlet BCs.  Returns p, Q_in."""
    i, j = conns[:, 0], conns[:, 1]
    A = sparse.coo_matrix(
        (np.r_[-g, -g, g, g], (np.r_[i, j, i, j], np.r_[j, i, i, j])),
        shape=(n_pores, n_pores)).tocsr()
    b = np.zeros(n_pores)
    fixed = np.zeros(n_pores, bool)
    fixed[inlet] = True
    fixed[outlet] = True
    pf = np.zeros(n_pores)
    pf[inlet], pf[outlet] = p_in, p_out
    free = ~fixed
    # move known pressures to the right-hand side
    rhs = b[free] - A[free][:, fixed] @ pf[fixed]
    p = pf.copy()
    Aff = A[free][:, free]
    # isolated free clusters make Aff singular: regularise with a tiny diagonal
    Aff = Aff + sparse.eye(Aff.shape[0]) * 1e-14 * (abs(Aff).max() or 1)
    p[free] = spsolve(Aff.tocsc(), rhs)
    flux = g * (p[i] - p[j])                        # flow i -> j
    Q = 0.0
    inl = np.zeros(n_pores, bool)
    inl[inlet] = True
    Q += flux[inl[i] & ~inl[j]].sum() - flux[inl[j] & ~inl[i]].sum()
    return p, Q


def network_permeability(net, shape, axis=0, mu=1.0, voxel_size=1.0, size="inscribed"):
    """size = "inscribed" (largest sphere: conservative, lower bound) or
    "equivalent" (circle of equal area: ~2x higher on blob media).
    The spread between the two is a model uncertainty, not noise."""
    if size == "equivalent":
        net = dict(net)
        net["throat.inscribed_diameter"] = net["throat.equivalent_diameter"]
        net["pore.inscribed_diameter"] = net["pore.equivalent_diameter"]
    names = "xyz"
    inlet = np.where(net[f"pore.{names[axis]}min"])[0]
    outlet = np.where(net[f"pore.{names[axis]}max"])[0]
    g = conduit_conductance(net, mu)
    _, Q = solve_pressure(len(net["pore.coords"]), net["throat.conns"], g,
                          inlet, outlet)
    # pressure is applied between the boundary-pore planes, so use their distance
    xyz = net["pore.coords"][:, axis]
    L = xyz[outlet].mean() - xyz[inlet].mean()
    A = np.prod([s for k, s in enumerate(shape) if k != axis]) * voxel_size ** 2
    return Q * mu * L / (A * 1.0)


def kozeny_carman(phi, Sv, tau=None, c0=2.0):
    """Kozeny–Carman permeability [length^2, same units as 1/Sv].

    K = phi^3 / (c0 * tau^2 * Sv^2)  with Sv per bulk volume.
    With tau^2 * c0 = 5 (Carman's empirical constant) when tau is unknown.
    """
    if tau is None:
        return phi ** 3 / (5.0 * Sv ** 2)
    return phi ** 3 / (c0 * tau ** 2 * Sv ** 2)


def tube_permeability(radius, spacing):
    """Analytic K of parallel cylinders of radius r on a square lattice of
    spacing a:  K = phi r^2 / 8,  phi = pi r^2 / a^2.  Used to test the solver."""
    phi = np.pi * radius ** 2 / spacing ** 2
    return phi * radius ** 2 / 8
