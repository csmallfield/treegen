"""Pipe model radii: r_parent^n = sum r_child^n (plus shed history), flare and junction swell."""
from __future__ import annotations

import numpy as np

from .age import AgeState
from .skeleton import Branches, NodeGraph

WOOD_DENSITY = 750.0  # kg/m^3


def ring_radius(ring, R):
    """Radius of wood that has carried `ring` tip-years (bud model; a one-season shoot is 1).

    With radii.ring_area = 0, the pipe model: tip_radius * ring^(1/pipe_exponent). With
    ring_area > 0, Pressler's law with primary growth: the shoot's own cross-section
    (tip_radius) plus ring_area m^2 of wood for every further tip-year it carried, so
    each year's ring area follows the foliage above it, and twig and trunk thickness
    are no longer tied by one exponent.
    """
    ring = np.maximum(ring, 1.0)
    if R.get("ring_area", 0.0) > 0:
        return np.sqrt(R["tip_radius"] ** 2 + R["ring_area"] * (ring - 1.0) / np.pi)
    return R["tip_radius"] * np.power(ring, 1.0 / R["pipe_exponent"])


def ring_for_radius(r, R):
    """Inverse of ring_radius: tip-years that make wood of radius r."""
    if R.get("ring_area", 0.0) > 0:
        return 1.0 + np.pi * max(r * r - R["tip_radius"] ** 2, 0.0) / R["ring_area"]
    return (r / R["tip_radius"]) ** R["pipe_exponent"]


def pipe_radii(ng: NodeGraph, params: dict) -> np.ndarray:
    R = params["radii"]
    n_exp, rt = R["pipe_exponent"], R["tip_radius"]
    if ng.ring_area is not None:
        # annual rings (Pressler's law): wood grows with the sum over the years of the tips each
        # node carried, so a one-season tip has tip_radius and long-lived wood the most. The
        # pipe exponent applies as for the plain pipe model (2 = area-preserving), or
        # radii.ring_area gives each tip-year a fixed ring area (see ring_radius)
        r = ring_radius(ng.ring_area, R)
        if R.get("buckling_safety", 0.0) > 0:
            r = _stem_buckling(ng, r, R["buckling_safety"])
        return r
    order_csr, starts, ends = ng.children()
    nkids = ends - starts
    tips = (nkids == 0).astype(np.float64)
    # shed limbs still thickened the trunk while they lived: keep their pipes
    units = ng.subtree_sum(tips + ng.shed_tips)
    return rt * np.power(np.maximum(units, 1.0), 1.0 / n_exp)


def _stem_buckling(ng: NodeGraph, r: np.ndarray, safety: float) -> np.ndarray:
    """Thicken the stem to its buckling limit: a column of height h stands under its own
    weight while its diameter is at least d = (safety * h / (0.792 (E / (rho g))^(1/3)))^1.5
    (Greenhill 1881; trees keep a margin above it, elastic similarity, McMahon 1973). The
    stem is followed from the root into the child reaching highest; each stem node gets at least
    the diameter for the stem above it. Foliage-driven wood (pipe or rings) alone makes a
    young tree, with few tips, far too slender."""
    from .refine import G, GREEN_OAK_E
    order_csr, starts, ends = ng.children()
    reach = ng.pos[:, 1].copy()                  # highest point above each node
    for lvl in reversed(ng.levels()[1:]):
        np.maximum.at(reach, ng.parent[lvl], reach[lvl])
    path = [0]
    k = 0
    while ends[k] > starts[k]:
        kids = order_csr[starts[k]:ends[k]]
        k = int(kids[np.argmax(reach[kids])])
        path.append(k)
    path = np.array(path)
    top = float(ng.pos[path, 1].max())
    h = np.maximum(top - ng.pos[path, 1], 0.0)
    c = 0.792 * (GREEN_OAK_E / (WOOD_DENSITY * G)) ** (1.0 / 3.0)
    d = (safety * h / c) ** 1.5
    r = r.copy()
    r[path] = np.maximum(r[path], d / 2.0)
    return r


def shape_radii(ng: NodeGraph, br: Branches, r: np.ndarray, params: dict, st: AgeState) -> np.ndarray:
    R = params["radii"]
    r = r.copy()
    rmax = r.max()
    # age: thicken the trunk relative to height as the tree ages, fading out toward twigs
    m = st.trunk_radius_mult
    r *= 1.0 + (m - 1.0) * 0.5 * (r / rmax)
    # user trunk thickness: exact at the thickest point, fading with radius toward the twigs
    r *= 1.0 + (R["trunk_thickness"] - 1.0) * (r / r.max())

    # junction swell at bifurcations, feathered one node each way
    _, starts, ends = ng.children()
    fork = (ends - starts) >= 2
    swell = np.ones(ng.n)
    swell[fork] = R["junction_swell"]
    feather = 1 + 0.5 * (R["junction_swell"] - 1)
    nb = np.ones(ng.n)
    kids_of_fork = np.flatnonzero(fork[ng.parent[1:]]) + 1
    nb[kids_of_fork] = feather
    fork_nodes = np.flatnonzero(fork)
    nb[ng.parent[fork_nodes[fork_nodes > 0]]] = feather
    r *= np.maximum(swell, nb)

    # trunk flare on the root curve
    height = max(ng.pos[:, 1].max(), 1e-3)
    fl = R["trunk_flare"]
    h = fl["height"] * height
    root_nodes = br.nodes[br.offsets[0]:br.offsets[1]]
    y = ng.pos[root_nodes, 1]
    f = np.where(y < h, 1 + fl["amount"] * (1 - np.clip(y / max(h, 1e-6), 0, 1)) ** 2, 1.0)
    r[root_nodes] *= f
    return r


def downstream_mass(ng: NodeGraph, r: np.ndarray) -> np.ndarray:
    seg = np.zeros(ng.n)
    seg[1:] = np.linalg.norm(ng.pos[1:] - ng.pos[ng.parent[1:]], axis=1)
    mass = np.pi * r * r * seg * WOOD_DENSITY
    return ng.subtree_sum(mass)
