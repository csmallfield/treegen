"""Bud-based growth: self-organising tree development after Palubicki et al. 2009.

One step is one growing season. Every node carries a lateral bud and every
axis ends in a terminal bud. Each season:

    1. light      exposure Q and the best light direction V at every bud
    2. gather     Q summed from the tips down to the root (basipetal)
    3. allocate   resource v = alpha * Q_root shared back out (acropetal); at each
                  node the main axis and the lateral compete as
                  lambda * Q_main : (1 - lambda) * Q_lateral   (extended Borchert-Honda)
    4. bud fate   a bud with resource v grows floor(v) internodes of length
                  shoot_length * v / floor(v); below 1 it stays dormant
    5. direction  each internode = default orientation + xi * V + eta * G

G is the shoot's gravitropic set point (Digby and Firn 1995): straight up for the
main stem (orthotropic), and for every other axis a direction lateral_angle from
vertical in the shoot's own azimuth (plagiotropic). Oak side shoots grow out at an
angle of their own rather than toward vertical; that, plus the sag of their weight,
is what spreads the crown. With lateral_angle = 0 every shoot is pulled straight up.

Hydraulic limitation (Ryan and Yoder 1997; Koch et al. 2004): supplying water to a
leaf gets harder with its height (gravity) and with the length of wood the water
travels from the roots (friction), and leaf productivity falls roughly linearly
toward zero at the limit. A bud's light counts for
(1 - height / max_height) of itself, so height growth slows and stops near it; and
the whole tree's resource is scaled by the light-weighted mean of
(1 - path / max_path) over its buds, so a large tree grows more slowly overall.
Distance scales the budget rather than each bud's share because sharing by it
moved growth to the base of the tree. Either limit 0 = off.

Growth-time droop: each season every live segment bends elastically under the
weight of the wood beyond it (moment = mass * g * horizontal lever, stiffness =
E * pi r^4 / 4 with r from the annual rings), and wood_set of that bend is fixed
into the wood, as a new ring forms on a limb that is already sagging. Bends
accumulate over the years and carry everything beyond them; thick old limbs,
being stiff, stop sagging. 0 = off.

Reaction wood (after Almeras et al.): trees push back against sag. Each segment
remembers the direction it grew in, and each season bends back toward it by
reaction_wood * (this season's ring / all its rings) per metre of wood, like the
sag it answers: thin, fast-growing shoots straighten quickly, thick old limbs
only slowly, so limbs settle into arches instead of collapsing. 0 = off.

Maintenance respiration (carbon balance): living wood costs resource every
season. By the pipe model every live tip is fed by sapwood running all the way to
the root, so the cost is respiration * (sum over live tips of their path length),
taken from the root's resource before it is shared out. A big tree's costs catch
up with its production and its growth levels off. 0 = off.

Acrotony (an architectural trait of the species, like phyllotaxis): with
lateral_buds = k > 0, only the last k nodes of each season's shoot carry a lateral
bud, so branching clusters at the end of each year's growth and the rest of the
shoot stays bare. Oaks are strongly acrotonic. k = 0 puts a bud on every node.

Bud viability: a lateral bud that has not broken within bud_life years goes
latent and is dropped (terminal buds live as long as their axis). In oak most
buds low on a shoot never break, and old wood rarely sprouts again; without this
every 10 cm of old limb keeps a bud that can grow into a branch decades later
when the crown opens. 0 = buds wait forever, as in the paper.

Axis categories (physiological age; Barthelemy and Caraglio 2007, the AMAP and
GreenLab models): with any axis_ setting given, every axis is trunk (0), branch (1)
or twig (2), and a lateral bud starts an axis one category below the axis it sits
on. Each category has its own sink strength in the resource sharing (multiplying
its Borchert-Honda weight), its own most internodes a season (1 makes twigs short
shoots, as birch spurs), and its own set point. Reiteration: if no trunk bud is
left, the axis carrying most of the tree's tips becomes trunk from there on.

Between gathering and allocating, a branch whose gathered light per internode is
below shed_threshold is shed with its buds (Takenaka 1994, as in the paper): it
costs the tree more than it earns. Apical control lambda moves from its young to
its old value over the tree's life, which is how the paper takes a tree from a
leader-dominated youth to a spreading old crown.

Nothing here knows about an envelope or about attractor points: where a branch
starts, how long it runs and where the crown ends all come out of the light and
the resource budget. See docs/BUD_BACKEND_DESIGN.md for the model, the check
against the paper and the places treegen departs from it (the light model above
all: the existing occlusion field stands in for the paper's shadow propagation).

"""
from __future__ import annotations

import math

import numpy as np

from ..schema import Scene
from .radii import ring_for_radius
from .age import age_state
from .growth import ALIVE, SHED, GrowthResult
from .light import LightField, neighbour_bounds
from .util import UP, depth_levels, hash01, normalize

MAX_LIVE = 1_500_000         # a runaway budget is a calibration error, not a tree (a 200-year oak: ~0.7 M)
MAX_GRID = 128               # light grid cells along the longest axis
MIN_CELL = 0.4               # m; light cells no finer than this (the paper: about one internode)


class _Grow:
    """Struct of growable arrays; `fields` maps name -> (dtype, trailing shape, fill)."""

    def __init__(self, fields: dict, cap: int = 4096):
        self.n = 0
        self._fields = fields
        for k, (dt, shape, fill) in fields.items():
            setattr(self, k, np.full((cap,) + shape, fill, dt))

    def reserve(self, m: int) -> slice:
        need = self.n + m
        cap = len(getattr(self, next(iter(self._fields))))
        if need > cap:
            new = max(need, cap * 2)
            for k, (dt, shape, fill) in self._fields.items():
                a = np.full((new,) + shape, fill, dt)
                a[: self.n] = getattr(self, k)[: self.n]
                setattr(self, k, a)
        s = slice(self.n, need)
        for k, (dt, shape, fill) in self._fields.items():   # rows may be reused after keep()
            getattr(self, k)[s] = fill
        self.n = need
        return s

    def keep(self, mask: np.ndarray):
        """Drop the rows where mask is False."""
        m = int(mask.sum())
        for k in self._fields:
            a = getattr(self, k)
            a[:m] = a[: self.n][mask]
        self.n = m


def _basis(d: np.ndarray):
    """Two unit vectors perpendicular to each direction in d (N, 3)."""
    ref = np.where(np.abs(d[:, 1:2]) > 0.95, np.array([1.0, 0.0, 0.0]), UP)
    u = normalize(np.cross(d, ref))
    return u, np.cross(d, u)


def _lateral_dir(d, phi, angle):
    """A lateral bud's direction: the internode direction d tipped out by `angle`, at azimuth phi."""
    u, w = _basis(d)
    return normalize(math.cos(angle) * d + math.sin(angle) * (np.cos(phi)[:, None] * u + np.sin(phi)[:, None] * w))


def _field(params, scene, pos, leafy, hscale, cell):
    """Occlusion field around the tree as it stands, cells about one internode across."""
    L = params["light"]
    lo, hi = pos.min(0), pos.max(0)
    margin = max(3.0, 0.25 * float((hi - lo).max()))
    lo, hi = lo - margin, hi + margin
    lo[1] = 0.0
    if scene.neighbours:                       # as much of the stand as can shade the tree
        nlo, nhi = neighbour_bounds(scene.neighbours, hscale)
        reach = 10.0 + 2.0 * margin
        lo = np.maximum(np.minimum(lo, nlo), lo - reach)
        hi = np.minimum(np.maximum(hi, nhi), hi + reach)
        lo[1] = 0.0
    ext = float((hi - lo).max())
    res = int(min(MAX_GRID, max(8, math.ceil(ext / cell))))
    # optical depth of leaves: half their area is what a ray meets, per cubic metre of cell
    return LightField.build(lo, hi, res, scene.neighbours, pos[leafy], 0.5 * params["buds"]["leaf_area"],
                            L["ray_count"], L["sky_bias"], hscale)


def _sky(name):
    """Sky directions for the shadow model: (unit vector, y up; weight; spread), weights summing to 1.

    'zenith' is the paper: all light from straight up, its penumbra a 45 deg cone
    (spread 1, the half-width growing a cell per cell travelled), which is how the
    paper stands in for light from the whole sky. 'overcast' is the CIE standard
    overcast sky, radiance (1 + 2 sin e) / 3 at elevation e, so the zenith is three times
    as bright as the horizon. The sky is split into a cap above 60 deg (one direction
    at the zenith) and two rings, 30-60 deg and 0-30 deg (six directions each, at 45 and
    15 deg, the lower ring turned half a step). Each direction carries what its patch
    delivers to a level leaf: radiance x cos(zenith angle) x solid angle. Since the
    directions now cover the sky themselves, each penumbra spreads only as wide as its
    own patch: spread is tan of the half-angle of a cone with the patch's solid angle
    (30 deg for the cap, 20 and 24 deg for the rings).
    """
    if name == "zenith":
        return [((0.0, 1.0, 0.0), 1.0, 1.0)]
    if name != "overcast":
        raise ValueError(f"unknown shadow sky {name!r}")

    def patch(e0, e1, n=4000):                     # integral of L(e) sin(e) cos(e) de over the band
        e = np.linspace(math.radians(e0), math.radians(e1), n)
        return float(np.trapezoid((1 + 2 * np.sin(e)) / 3 * np.sin(e) * np.cos(e), e))

    def spread(e0, e1, n):                          # tan of the cone half-angle with that solid angle
        omega = 2 * math.pi * (math.sin(math.radians(e1)) - math.sin(math.radians(e0))) / n
        return math.tan(math.acos(1.0 - omega / (2 * math.pi)))

    dirs = [((0.0, 1.0, 0.0), patch(60, 90), spread(60, 90, 1))]
    for elev, (e0, e1), turn in ((45.0, (30, 60), 0.0), (15.0, (0, 30), 0.5)):
        w, sp = patch(e0, e1) / 6, spread(e0, e1, 6)
        e = math.radians(elev)
        for k in range(6):
            az = 2 * math.pi * (k + turn) / 6
            dirs.append(((math.cos(e) * math.cos(az), math.sin(e), math.cos(e) * math.sin(az)), w, sp))
    total = sum(w for _, w, _ in dirs)
    return [(d, w / total, sp) for d, w, sp in dirs]


class _Shadow:
    """The paper's shadow propagation (Palubicki et al. 2009, section 4.1), cast from the sky.

    Space is a grid of cells. With the paper's light from straight up, a bud in cell
    (I, J, K) adds a * b**-q of shadow to the cells (I +- p, J - q, K +- p) for
    q = 0..q_max and p = 0..q: a square pyramid of penumbra below it. With a sky of
    several directions, each direction casts its own pyramid, sheared away from that
    part of the sky: t cells along the ray (q layers down, t = q / sin(elevation), up to
    q_max), centred t * the ray's horizontal step off the bud, half-width t * spread
    (see _sky; a fractional width blends the two box sizes either side), fading as
    b**-t, weighted by that direction's share of the sky. A bud at the crown's edge then
    sees open sky beside it. Exposure is max(C - s + a, 0) with C = 1, the + a
    cancelling a bud's own shadow, and its best direction of growth is down the shadow
    gradient. The pyramids are summed with box sums over each layer, shared by every
    direction, so the cost is proportional to the grid, not to buds times pyramid size.

    scale (m) is the size a, b and q_max are measured in: the shadow fades as b per scale
    travelled, reaches q_max scales, and every box is a scale wider than its cone, the
    footprint of one bud's foliage. In the paper scale and cell are one (the cell is an
    internode), and scale = 0 keeps that. With scale fixed, the cell is only the grid's
    resolution: a bud's shadow covers the same metres whatever the cell, so a finer grid
    no longer spreads the same buds over more cells that each shade less.
    """

    def __init__(self, bud_pos, cell, a, b, q_max, sky="zenith", scale=0.0, ground=False):
        self.cell, self.a = cell, a
        r = scale / cell if scale > 0 else 1.0          # cells per scale
        self.step = max(1, int(round(r)))               # gradient stencil: one scale either side
        reach = q_max * r                               # cells along a ray the shadow reaches
        lo = bud_pos.min(0) - (math.ceil(reach) + 2) * cell
        hi = bud_pos.max(0) + (math.ceil(reach) + 2) * cell
        lo[1] = min(lo[1], 0.0)
        self.origin = lo
        shape = np.maximum(np.ceil((hi - lo) / cell).astype(int), 1)
        idx = self._index(bud_pos, shape)
        count = np.zeros(shape, np.float64)
        np.add.at(count, (idx[:, 0], idx[:, 1], idx[:, 2]), 1.0)
        nx, ny, nz = shape
        # integral image over x and z of every layer, padded with its edge values by q_max on
        # both sides, so a (2h+1)^2 box sum clipped at the grid edge is four slices
        integ = np.zeros((nx + 1, ny, nz + 1))
        integ[1:, :, 1:] = count.cumsum(0).cumsum(2)
        foot = max(r - 1.0, 0.0) / 2                    # half-width a scale-wide footprint adds, in cells
        P = int(math.ceil(reach + foot - 1e-9))         # widest box half-width
        padded = np.pad(integ, ((P, P), (0, 0), (P, P)), mode="edge")
        boxes = {}

        def box(h):
            if h not in boxes:
                i1, i0 = slice(P + h + 1, P + h + 1 + nx), slice(P - h, P - h + nx)
                k1, k0 = slice(P + h + 1, P + h + 1 + nz), slice(P - h, P - h + nz)
                boxes[h] = padded[i1, :, k1] - padded[i0, :, k1] - padded[i1, :, k0] + padded[i0, :, k0]
            return boxes[h]

        def blend(hw):                                  # a fractional half-width blends two box sizes
            h = int(math.floor(hw + 1e-9))
            frac = hw - h
            return box(h) if frac < 1e-6 else (1.0 - frac) * box(h) + frac * box(min(h + 1, P))

        s = a * blend(min(foot, P))                     # every bud's own footprint, from every direction
        for (ux, uy, uz), w, spread in _sky(sky):
            for q in range(1, ny):
                t = q / uy                              # cells along the ray to the layer q below
                if t > reach + 1e-9:
                    break
                pen = blend(min(t * spread + foot, float(P)))
                dx, dz = int(round(t * ux)), int(round(t * uz))
                # cast onto the layer q below, displaced away from this part of the sky:
                # s[x, y, z] gets the box around the cell (x + dx, y + q, z + dz)
                xs, xd = slice(max(0, -dx), min(nx, nx - dx)), slice(max(0, dx), min(nx, nx + dx))
                zs, zd = slice(max(0, -dz), min(nz, nz - dz)), slice(max(0, dz), min(nz, nz + dz))
                if xs.start >= xs.stop or zs.start >= zs.stop:
                    break
                s[xs, : ny - q, zs] += w * a * b ** (-t / r) * pen[xd, q:, zd]
        if ground:                                      # the ground: every cell centred below it is fully shaded
            below = lo[1] + (np.arange(ny) + 0.5) * cell < 0.0
            s[:, below, :] += 2.0 + a
        self.s, self.shape = s, shape

    def _index(self, pts, shape=None):
        shape = self.shape if shape is None else shape
        i = np.floor((pts - self.origin) / self.cell).astype(np.int64)
        return np.clip(i, 0, np.asarray(shape) - 1)

    def sample(self, pts):
        """(exposure, direction) at pts: max(1 - s + a, 0) and the downhill shadow gradient."""
        i = self._index(pts)
        s = self.s
        q = np.clip(1.0 - s[i[:, 0], i[:, 1], i[:, 2]] + self.a, 0.0, 1.0)
        g = np.zeros((len(pts), 3))
        k = self.step
        for ax in range(3):
            up, dn = i.copy(), i.copy()
            up[:, ax] = np.minimum(up[:, ax] + k, self.shape[ax] - 1)
            dn[:, ax] = np.maximum(dn[:, ax] - k, 0)
            g[:, ax] = s[up[:, 0], up[:, 1], up[:, 2]] - s[dn[:, 0], dn[:, 1], dn[:, 2]]
        v = -g
        n = np.linalg.norm(v, axis=1)
        v = np.where(n[:, None] > 1e-9, v / np.maximum(n, 1e-9)[:, None], UP)
        return q, v


def _light(params, scene, pos, leafy, bud_nodes, hscale, model):
    """(exposure, direction) at the nodes bud_nodes: the paper's shadows, or the occlusion field.

    With shadow propagation, neighbour proxies still shade through the occlusion field
    (proxies only, no foliage), multiplied in, so stands keep working.
    """
    B = params["buds"]
    pts = pos[bud_nodes]
    if model == "shadow":
        sh = _Shadow(pts, B["shadow_cell"], B["shadow_a"], B["shadow_b"], int(B["shadow_depth"]),
                     B["shadow_sky"], B["shadow_scale"], B["ground"] == "opaque")
        q, v = sh.sample(pts)
        if scene.neighbours:
            nb = _field(params, scene, pos, np.zeros(len(pos), bool), hscale, max(MIN_CELL, B["shoot_length"] * 1.5))
            qn, vn = _sample_by_cell(nb, pts)
            q = q * qn
            v = normalize(v + vn * (1.0 - qn)[:, None])
        return q, v, sh.shape
    field_ = _field(params, scene, pos, leafy, hscale, max(MIN_CELL, B["shoot_length"] * 1.5))
    q, v = _sample_by_cell(field_, pts)
    return q, v, field_.density.shape


def _rotate_to(v, target, angle):
    """Rotate each row of v toward the matching row of target by angle, never past it."""
    ln = np.linalg.norm(v, axis=1, keepdims=True)
    u = v / np.maximum(ln, 1e-12)
    t = target / np.maximum(np.linalg.norm(target, axis=1, keepdims=True), 1e-12)
    cos_to = np.clip((u * t).sum(1), -1.0, 1.0)
    a = np.minimum(angle, np.arccos(cos_to))
    axis = np.cross(u, t)
    an = np.linalg.norm(axis, axis=1, keepdims=True)
    ok = an[:, 0] > 1e-8
    axis = axis / np.maximum(an, 1e-12)
    ca, sa = np.cos(a)[:, None], np.sin(a)[:, None]
    rot = u * ca + np.cross(axis, u) * sa + axis * (axis * u).sum(1, keepdims=True) * (1 - ca)
    return np.where(ok[:, None], rot, u) * ln


def _sag(nodes, params, wood_set, reaction=0.0, ring_gain=None, max_step=0.15, added=False, upright=False,
         axes=True):
    """One season of growth-time droop on the live wood, then reaction-wood correction.

    Each segment bends by wood_set times the elastic bend its bending moment would give
    it (curvature M / EI over its length). With added=False the whole moment bends it
    again every season, so a constant load keeps bending a limb year after year. With
    added=True only the moment added since last season does (Fournier et al. 1991:
    each year's ring forms on the bent limb and locks the earlier shape in), so
    wood_set = 1 is the elastic deflection under each year's new load.
    """
    from .radii import WOOD_DENSITY, ring_radius
    from .refine import DOWN, G, GREEN_OAK_E, _rotate_toward

    N = nodes.n
    if N < 3:
        return
    R = params["radii"]
    par = nodes.parent[:N]
    pos = nodes.pos[:N]
    live = nodes.state[:N] == ALIVE
    r = ring_radius(nodes.ring[:N], R)
    v = np.zeros_like(pos)
    v[1:] = pos[1:] - pos[par[1:]]
    seg = np.linalg.norm(v, axis=1)
    m = np.where(live, np.pi * r * r * seg * WOOD_DENSITY, 0.0)
    levels = depth_levels(nodes.depth[:N])
    M = m.copy()
    mp = m[:, None] * pos
    for lvl in reversed(levels[1:]):
        np.add.at(M, par[lvl], M[lvl])
        np.add.at(mp, par[lvl], mp[lvl])
    com = mp / np.maximum(M[:, None], 1e-12)
    base = np.zeros_like(pos)
    base[1:] = pos[par[1:]]
    lever = np.hypot(com[:, 0] - base[:, 0], com[:, 2] - base[:, 2])
    inertia = np.pi * r ** 4 / 4.0
    if added:
        moment = M * G * lever
        load = np.maximum(moment - nodes.moment[:N], 0.0)     # a load taken off does not unbend set wood
        nodes.moment[:N] = moment
        theta = wood_set * load / (GREEN_OAK_E * inertia) * seg
    else:
        theta = wood_set * M * G * lever / (GREEN_OAK_E * inertia) * seg
    theta[0] = 0.0
    if upright:                                   # posture control: the trunk's reaction wood holds it
        trunk = (nodes.cat[:N] == 0) if axes else nodes.stem[:N]    # upright (Moulia and Almeras)
        theta = np.where(trunk, 0.0, theta)
    theta = np.where(live, np.minimum(theta, max_step), 0.0)
    acc = theta.copy()
    for lvl in levels[1:]:
        acc[lvl] += acc[par[lvl]]
    v2 = _rotate_toward(v, DOWN, np.minimum(acc, 1.5)) if acc.max() > 1e-6 else v
    if reaction > 0 and ring_gain is not None:
        # reaction wood: back toward the direction each segment grew in, at a rate set by how
        # much new wood it laid down this season relative to all it has. Per metre of wood,
        # like the sag it answers, so internode length does not change the balance
        rel = ring_gain[:N] / np.maximum(nodes.ring[:N], 1.0)
        back = np.where(live, np.minimum(reaction * rel * seg, max_step), 0.0)
        back[0] = 0.0
        v2 = _rotate_to(v2, nodes.dir0[:N], back)
    p = pos.copy()
    for lvl in levels[1:]:
        p[lvl] = p[par[lvl]] + v2[lvl]
    nodes.pos[:N] = p


def _sample_by_cell(field_, pts):
    """Exposure and light direction at pts, sampled once per occupied grid cell.

    Light sampling is nearly all of the model's cost, buds crowd into the same cells,
    and the field cannot tell points inside one cell apart anyway.
    """
    idx = np.floor((pts - field_.origin) / field_.voxel).astype(np.int64)
    idx = np.clip(idx, 0, field_.shape - 1)
    key = (idx[:, 0] * field_.shape[1] + idx[:, 1]) * field_.shape[2] + idx[:, 2]
    cells, inverse = np.unique(key, return_inverse=True)
    first = np.zeros(len(cells), np.int64)
    first[inverse] = np.arange(len(pts))
    centre = field_.origin + (idx[first] + 0.5) * field_.voxel
    q, v = field_.sample(centre)
    return q[inverse], v[inverse]


def _set_point(direction, on_stem, angle, phi):
    """Each shoot's gravitropic set point: up on the main stem, else angle from vertical
    in the shoot's own azimuth (phi where the shoot points straight up)."""
    ang = np.where(on_stem, 0.0, angle)
    return _set_point_at(direction, ang, phi)


def _set_point_at(direction, ang, phi):
    """Set point ang (radians, per shoot) from vertical in the shoot's own azimuth; 0 = up."""
    out = np.tile(UP, (len(direction), 1))
    if not np.any(ang > 0):
        return out
    h = direction.copy()
    h[:, 1] = 0.0
    hn = np.linalg.norm(h, axis=1)
    flat = hn < 1e-6
    h[flat] = np.stack([np.cos(phi[flat]), np.zeros(flat.sum()), np.sin(phi[flat])], axis=1)
    h /= np.maximum(np.linalg.norm(h, axis=1, keepdims=True), 1e-12)
    side = np.sin(ang)[:, None] * h + np.cos(ang)[:, None] * UP
    return np.where((ang > 0)[:, None], side, out)


def _erfinv(y):
    """Inverse error function (Giles 2010, single precision), for normal draws from hashes."""
    w = -np.log((1.0 - y) * (1.0 + y))
    lo = w < 5.0
    wl, wh = w - 2.5, np.sqrt(np.maximum(w, 5.0)) - 3.0
    pl = 2.81022636e-08
    for c in (3.43273939e-07, -3.5233877e-06, -4.39150654e-06, 0.00021858087, -0.00125372503,
              -0.00417768164, 0.246640727, 1.50140941):
        pl = c + pl * wl
    ph = -0.000200214257
    for c in (0.000100950558, 0.00134934322, -0.00367342844, 0.00573950773, -0.0076224613,
              0.00943887047, 1.00167406, 2.83297682):
        ph = c + ph * wh
    return np.where(lo, pl, ph) * y


def _share_by_demand(v0, par, levels, a_node, bnode, a_bud, dem, rounds=4):
    """Borchert-Honda sharing limited by demand: each fork shares its resource among its
    child nodes and buds by weight, but no sink takes more than it can use (a bud its
    demand in internodes, a node the demand of everything above it); what a full sink
    leaves is shared again among the others at that fork. Returns (v per node, v per bud)."""
    N, M = len(par), len(bnode)
    D = np.zeros(N)
    np.add.at(D, bnode, dem)
    for lvl in reversed(levels[1:]):
        np.add.at(D, par[lvl], D[lvl])
    level_of = np.empty(N, np.int64)
    for k, lvl in enumerate(levels):
        level_of[lvl] = k
    order = np.argsort(level_of[bnode], kind="stable")
    cut = np.searchsorted(level_of[bnode][order], np.arange(len(levels) + 1))
    v, vb = np.zeros(N), np.zeros(M)
    v[0] = min(v0, D[0])
    for k, lvl in enumerate(levels):
        kids = levels[k + 1] if k + 1 < len(levels) else lvl[:0]
        bs = order[cut[k]:cut[k + 1]]
        P = np.concatenate([par[kids], bnode[bs]])
        if len(P) == 0:
            continue
        a = np.concatenate([a_node[kids], a_bud[bs]])
        d = np.concatenate([D[kids], dem[bs]])
        up, inv = np.unique(P, return_inverse=True)
        rem = v[up].copy()
        got = np.zeros(len(P))
        for _ in range(rounds):
            open_ = got < d - 1e-9
            A = np.bincount(inv, np.where(open_, a, 0.0), len(up))
            share = np.where(open_, rem[inv] * a / np.maximum(A[inv], 1e-12), 0.0)
            take = np.minimum(share, d - got)
            got += take
            rem -= np.bincount(inv, take, len(up))
            if rem.max(initial=0.0) < 1e-9:
                break
        v[kids] = got[:len(kids)]
        vb[bs] = got[len(kids):]
    return v, vb


def _reiterate(nodes, N, levels, carried, live):
    """No trunk bud is left: the axis that carries most of the tree's tips becomes trunk.

    Follows the path from the root into the child carrying more than half the live tips;
    that path, and the axis it ends on from there to its tip, are promoted (category 0,
    orthotropic), so its terminal bud grows on as the leader and its new laterals as
    branches, and no branch-category wood is left below the new trunk to be shed."""
    par = nodes.parent[:N]
    crown = live & (carried > 0.5 * carried[0])
    if not crown[1:].any():
        return
    deep = np.flatnonzero(crown)[np.argmax(nodes.depth[:N][crown])]
    main_ = nodes.main[:N]
    axis = np.arange(N)
    for lvl in levels[1:]:
        axis[lvl] = np.where(main_[lvl], axis[par[lvl]], lvl)
    on = live & (axis == axis[deep]) & (nodes.path[:N] >= nodes.path[deep])
    on |= crown                                   # and the path to it from the root
    nodes.cat[:N][on] = 0
    nodes.stem[:N][on] = True


def _below(base, par, levels):
    """base and everything carried by it."""
    mark = base.copy()
    for lvl in levels[1:]:
        mark[lvl] |= mark[par[lvl]]
    return mark


def _shed(nodes, N, levels, Q, threshold, year, max_ring=np.inf, sites=None, trunk_cat=False, bare=False):
    """Mark branches whose light per internode is below threshold; returns the shed mask or None.

    A branch is a lateral axis with everything it carries. Its size is its internode
    count. Branch autonomy (Sprugel et al. 1991): the decision is made by small units,
    so only branches whose base is thinner than max_ring (in ring units) are judged on
    their light; thicker wood goes only once it carries no live buds at all. Judging
    big limbs as a whole fails, because a limb carries far more wood per leaf than a
    twig and so always looks poorer than the shaded twigs it should outlive.
    The main stem is judged like a branch above the point where it carries less than
    half the tips that survive the season: a leader that has lost the race to the limbs
    below it dies back, as an old oak's does, and the crown goes on as spreading limbs.
    Below that point it is never shed. A lateral that carries more than half the tree's
    tips has taken over from a lost leader (reiteration) and is judged as stem, not as a
    branch: otherwise one bad year sheds the whole crown of a sapling that forked low.
    The tips a shed branch carried are remembered on the node it left, so the wood below
    keeps the thickness it grew to support.
    """
    par = nodes.parent[:N]
    live = nodes.state[:N] == ALIVE
    size = live.astype(np.float64)
    kids = np.zeros(N, np.int64)
    np.add.at(kids, par[1:][live[1:]], 1)
    tips = (live & (kids == 0)).astype(np.float64)
    for lvl in reversed(levels[1:]):
        np.add.at(size, par[lvl], size[lvl])
        np.add.at(tips, par[lvl], tips[lvl])
    small = nodes.ring[:N] < max_ring
    per = size if sites is None else sites                         # internodes, or leaf sites
    starved = live & np.where(small, Q < threshold * per, Q <= 0.0)
    if bare:                                                        # wood with no leaves or buds left
        starved |= live & (Q <= 0.0)                                # at all is starved too
    if trunk_cat:                                                   # axis categories: the trunk is not
        starved &= (nodes.cat[:N] != 0) | (Q <= 0.0)               # a branch; it goes only if it gets no light
    crown = tips > 0.5 * tips[0]                                    # one path from the root
    base = starved & ~nodes.main[:N] & ~crown
    base[0] = False
    mark = _below(base, par, levels)
    # the stem, judged against the limbs that survive this season: it dies back only where
    # it carries less than half of what they carry, so a leader is lost to thriving limbs,
    # never in a bad year when the whole crown is short of light
    trunk = nodes.main[:N] | crown
    for lvl in levels[1:]:
        trunk[lvl] &= trunk[par[lvl]]
    kept = (live & ~mark & (kids == 0)).astype(np.float64)
    for lvl in reversed(levels[1:]):
        np.add.at(kept, par[lvl], kept[lvl])
    stem_kept = kept[1] if N > 1 else kept[0]
    lost = starved & trunk & (kept < 0.5 * stem_kept) & ~mark
    lost[:2] = False
    if lost.any():
        base |= lost
        mark = _below(base, par, levels)
    if not base.any():
        return None
    mark &= live
    top = np.flatnonzero(base & ~mark[np.maximum(par, 0)])          # outermost shed branches only
    np.add.at(nodes.shed_tips, par[top], tips[top])
    nodes.state[:N][mark] = SHED
    nodes.shed_year[:N][mark] = year
    return mark


_ARCHIVED = ("uid", "pos", "birth", "depth", "state", "shed_year", "shed_tips", "ring")
KEEP_SHED_YEARS = 10         # shed wood that lived this long is kept for the shed overlay and age scrub


def _archive_shed(nodes, buds, archive):
    """Move shed wood out of the working arrays; it is only needed again at the end.

    Every season walks the working arrays several times, and shed wood soon
    outnumbers live wood many times over (2.5 million to 0.3 million by 120 years).
    A shed branch takes its whole subtree, so no live node or bud refers to it.
    Only wood that lived KEEP_SHED_YEARS is kept in the output: half of all shed
    wood is twig turnover of two years or less, its rings are already counted in
    the wood below, and keeping it made a 200-year tree a 580 MB cache file. A
    branch's base is never younger than what it carried, so what is kept stays a
    connected tree.
    """
    N, M = nodes.n, buds.n
    gone = nodes.state[:N] == SHED
    if not gone.any():
        return
    par = nodes.parent[:N]
    puid = np.where(par >= 0, nodes.uid[np.maximum(par, 0)], -1)
    lived = gone & (nodes.shed_year[:N] - nodes.birth[:N] >= KEEP_SHED_YEARS)
    if lived.any():
        rec = {k: getattr(nodes, k)[:N][lived].copy() for k in _ARCHIVED}
        rec["parent_uid"] = puid[lived]
        archive.append(rec)
    remap = np.full(N, -1, np.int64)
    remap[~gone] = np.arange(int((~gone).sum()))
    nodes.keep(~gone)
    n = nodes.n
    nodes.parent[:n] = np.where(nodes.parent[:n] >= 0, remap[np.maximum(nodes.parent[:n], 0)], -1)
    buds.node[:M] = remap[buds.node[:M]]


def _assemble(nodes, archive):
    """Live and archived nodes as one tree, in creation order (parents before children)."""
    n = nodes.n
    par = nodes.parent[:n]
    live = {k: getattr(nodes, k)[:n] for k in _ARCHIVED}
    live["parent_uid"] = np.where(par >= 0, nodes.uid[np.maximum(par, 0)], -1)
    parts = [live] + archive
    cat = {k: np.concatenate([p[k] for p in parts]) for k in live}
    order = np.argsort(cat["uid"], kind="stable")
    cat = {k: v[order] for k, v in cat.items()}
    index = np.full(int(cat["uid"].max()) + 1, -1, np.int64)
    index[cat["uid"]] = np.arange(len(order))
    cat["parent"] = np.where(cat["parent_uid"] >= 0, index[np.maximum(cat["parent_uid"], 0)], -1)
    return cat


def grow_buds(params: dict, scene: Scene, seed: int, age: float, progress=None, inspect=None) -> GrowthResult:
    """Grow a tree season by season. inspect, if given, is called once a season after the
    resource is shared out, with a dict of that season's working state (for diagnostics:
    scripts/bud_trace.py); it must not change anything."""
    B = params["buds"]
    alpha = B["resource_per_light"]
    lam_young, lam_old = B["apical_control"], B["apical_control_old"]
    lam_seed, seed_years = B["apical_control_seedling"], B["seedling_years"]
    dominance = B["apical_dominance"]
    leaf_shoots = B["leaves"] == "shoots"
    max_shoot = int(B["max_shoot"])
    shed_exposure = B["shed_measure"] == "exposure"
    # axis categories by physiological age: 0 trunk, 1 branch, 2 twig (a lateral starts one down)
    axes = bool(B["axis_sink"] or B["axis_max_shoot"] or B["axis_angle"])
    if axes:
        def per_cat(name, fill):
            v = list(B[name]) or [fill] * 3
            if len(v) != 3:
                raise ValueError(f"buds.{name} needs three values (trunk, branch, twig), got {v}")
            return np.array(v, float)
        sink = per_cat("axis_sink", 1.0)
        cap_cat = per_cat("axis_max_shoot", float(max_shoot)).astype(np.int64)
        ang_cat = np.radians(per_cat("axis_angle", B["lateral_angle"]))
        ang_cat[0] = 0.0 if not B["axis_angle"] else ang_cat[0]
        eta_cat = per_cat("axis_tropism", B["tropism"])
        hlim_cat = per_cat("axis_height_limit", 1.0)
    branch_years = int(B["axis_branch_years"])
    twig_years = int(B["axis_twig_years"])
    vig_spread = B["axis_vigour_spread"]
    juvenile = float(B["axis_juvenile_years"])
    juv_floor = float(B["axis_juvenile_floor"])
    juv_span = B["axis_juvenile_effect"] in ("span", "life")
    juv_life = B["axis_juvenile_effect"] == "life"
    light_growth = bool(B["axis_light_growth"])
    wander = math.radians(B["shoot_wander"])
    kink = math.radians(B["shoot_kink"])
    kink_alt = bool(B["shoot_kink_alternate"])
    angle_rate = math.radians(B["axis_angle_rate"])
    twig_break = float(B["axis_twig_break"])
    reiterate = float(B["axis_reiteration"])
    by_demand = B["allocation"] == "demand"
    upright = bool(B["axis_upright_trunk"])
    old_shoot = int(B["axis_old_max_shoot"])
    acro_cat = np.array(B["axis_lateral_buds"] or [int(B["lateral_buds"])] * 3, np.int64)
    if len(acro_cat) != 3:
        raise ValueError("buds.axis_lateral_buds needs three values (trunk, branch, twig)")
    branch_break = B["axis_branch_break"]
    shed_thr, max_age = B["shed_threshold"], params["meta"]["max_age"]
    shed_young = shed_thr
    shed_old = B["shed_threshold_old"] if B["shed_threshold_old"] > 0 else shed_thr
    shoot, xi, eta = B["shoot_length"], B["light_weight"], B["tropism"]
    angle, phyllo = math.radians(B["branching_angle"]), math.radians(B["phyllotaxis"])
    acro = int(B["lateral_buds"])
    bud_life = B["bud_life"]
    wood_set, reaction, resp = B["wood_set"], B["reaction_wood"], B["respiration"]
    droop_added = B["droop_load"] == "added"
    gsa = math.radians(B["lateral_angle"])
    h_max, p_max = B["max_height"], B["max_path"]
    max_ring = np.inf                         # the shed diameter limit, in ring units (tip-years)
    if B["shed_max_diameter"] > 0:
        R_ = params["radii"]
        max_ring = ring_for_radius(B["shed_max_diameter"] / 2, R_)
    seasons = int(math.floor(age))

    nodes = _Grow({
        "pos": (np.float64, (3,), 0.0), "parent": (np.int64, (), -1), "birth": (np.float32, (), 0.0),
        "depth": (np.int32, (), 0), "main": (bool, (), True),      # main: continues its parent's axis
        "phi": (np.float64, (), 0.0),                               # phyllotactic azimuth along the axis
        "state": (np.int8, (), ALIVE), "shed_year": (np.float32, (), -1.0), "shed_tips": (np.float32, (), 0.0),
        "ring": (np.float64, (), 0.0),                              # wood cross-section, tip-years
        "uid": (np.int64, (), 0),                                   # creation order, never changes
        "path": (np.float64, (), 0.0),                              # m of wood from the root
        "dir0": (np.float64, (3,), 0.0),                            # direction it grew in (set point)
        "stem": (bool, (), False),                                  # on the main stem (orthotropic)
        "cat": (np.int8, (), 0),                                    # axis category: 0 trunk, 1 branch, 2 twig
        "axis_birth": (np.float32, (), 0.0),                        # season this node's axis began
        "vigour": (np.float64, (), 1.0),                            # its axis's drawn vigour (axis_vigour_spread)
        "span": (np.float64, (), 1.0),                              # its axis's growing years, x the category's
        "life_end": (np.float64, (), np.inf),                       # season its limb stops growing altogether
        "moment": (np.float64, (), 0.0),                            # last season's bending moment, N m
    })
    archive: list = []                                              # shed wood, see _archive_shed
    next_uid = 1
    buds = _Grow({
        "node": (np.int64, (), 0), "dir": (np.float64, (3,), 0.0), "terminal": (bool, (), False),
        "birth": (np.float32, (), 0.0),
    }, cap=4096)

    nodes.reserve(1)                                                # the seedling: one node, one bud
    nodes.stem[0] = True
    s = buds.reserve(1)
    buds.dir[s], buds.terminal[s], buds.birth[s] = UP, True, -1.0
    stats = {"seasons": seasons, "shoots": 0, "shed_nodes": 0, "grid": [0, 0, 0]}
    model = B["light_model"]
    lit = False

    def end_season(year, carried):
        """Droop and reaction wood for the season's growth, then shed wood to the archive."""
        if wood_set > 0 or reaction > 0:
            gain = np.zeros(nodes.n)
            gain[: len(carried)] = carried
            _sag(nodes, params, wood_set, reaction, gain, added=droop_added, upright=upright, axes=axes)
        _archive_shed(nodes, buds, archive)
        if progress:
            progress(year / max(seasons, 1), f"year {year}: {nodes.n} nodes, {buds.n} buds")

    for year in range(1, seasons + 1):
        if bud_life > 0:                          # lateral buds that never broke go latent
            M = buds.n
            buds.keep(buds.terminal[:M] | (year - buds.birth[:M] <= bud_life))
        if juv_life and buds.n:                   # a juvenile limb whose life is over loses its buds
            buds.keep(nodes.life_end[: nodes.n][buds.node[: buds.n]] > year)
        if buds.n == 0:                           # nothing left to grow from: the tree has died
            break
        N, M = nodes.n, buds.n
        pos, par = nodes.pos[:N], nodes.parent[:N]
        bnode = buds.node[:M]
        hscale = age_state(params, float(year)).height_mult
        lam = lam_young + (lam_old - lam_young) * min(year / max_age, 1.0)
        shed_thr = shed_young + (shed_old - shed_young) * min(year / max_age, 1.0)
        if lam_seed > 0:                          # juvenile apical control, decaying with age
            lam += (lam_seed - lam) * math.exp(-(year - 1) / seed_years)
        live = nodes.state[:N] == ALIVE

        # ---- 1. light: leaves sit on last season's shoots and at the axis ends ----------------
        leafy = np.zeros(N, bool)
        leafy[nodes.birth[:N] >= year - 1] = True
        leafy[bnode[buds.terminal[:M]]] = True
        leafy &= live
        with_bud = np.unique(bnode)
        # leaves = "shoots": every node of last season's shoots carries a leaf, budded or not,
        # and the leaves cast the shadows and gather the light; else only the buds do
        lit_nodes = np.union1d(with_bud, np.flatnonzero(leafy)) if leaf_shoots else with_bud
        q_s, v_s, grid = _light(params, scene, pos, leafy, lit_nodes, hscale, model)
        lit = True
        q_node = np.zeros(N)
        q_node[lit_nodes] = q_s
        vdir = np.tile(UP, (N, 1))
        vdir[lit_nodes] = v_s
        qb = q_node[bnode]
        own = np.zeros(N, bool)                   # a leaf with no bud: its light is the node's own
        if leaf_shoots:
            own[lit_nodes] = True
            own[with_bud] = False

        # ---- 2. gather light, tips to root ------------------------------------------------------
        levels = depth_levels(nodes.depth[:N])

        def gather(q_at, bn, qb_):
            Q_ = np.where(own, q_at, 0.0)
            np.add.at(Q_, bn, qb_)
            for lvl in reversed(levels[1:]):
                np.add.at(Q_, par[lvl], Q_[lvl])
            return Q_
        Q = gather(q_node, bnode, qb)

        # ---- shed branches that gather too little light for their size --------------------------
        if shed_thr > 0:
            sites = None
            if shed_exposure:                     # judged by its leaves' mean exposure
                sites = own.astype(np.float64)
                np.add.at(sites, bnode, 1.0)
                for lvl in reversed(levels[1:]):
                    np.add.at(sites, par[lvl], sites[lvl])
            shed = _shed(nodes, N, levels, Q, shed_thr, year, max_ring, sites, axes, bare=juv_life)
            if shed is not None:
                stats["shed_nodes"] += int(shed.sum())
                buds.keep(~shed[bnode])
                M = buds.n
                bnode, qb = buds.node[:M], q_node[buds.node[:M]]
                own &= ~shed
                Q = gather(q_node, bnode, qb)                      # gather again without them

        # ---- annual ring: each node adds wood in proportion to the tips it carries this season --
        live = nodes.state[:N] == ALIVE
        kids = np.zeros(N, np.int64)
        np.add.at(kids, par[1:][live[1:]], 1)
        carried = (live & (kids == 0)).astype(np.float64)
        for lvl in reversed(levels[1:]):
            lvl = lvl[live[lvl]]
            np.add.at(carried, par[lvl], carried[lvl])
        nodes.ring[:N] += carried
        if axes and not np.any(nodes.cat[:N][bnode[buds.terminal[:M]]] == 0):
            _reiterate(nodes, N, levels, carried, live)
        upkeep = 0.0
        if resp > 0:                               # sapwood from every live tip to the root
            tip = live & (kids == 0)
            upkeep = resp * float(nodes.path[:N][tip].sum())

        # ---- hydraulic limitation: high leaves turn their light into less resource -------------
        # (shedding above used the light itself; only the resource budget pays for height)
        budget = 1.0
        if p_max > 0:
            # distance cuts the whole tree's budget (a large tree grows more slowly) but is
            # not used to share it out: sharing by it shifted growth to the base of the tree
            f_path = np.clip(1.0 - nodes.path[:N][bnode] / p_max, 0.0, 1.0)
            budget = float((qb * f_path).sum() / max(qb.sum(), 1e-12))
        if h_max > 0 and not axes:                # (with axis categories, height shortens shoots instead)
            q_node = q_node * np.clip(1.0 - pos[:, 1] / h_max, 0.0, 1.0)
            qb = q_node[bnode]
            Q = gather(q_node, bnode, qb)

        # ---- 3. allocate resource, root to tips (extended Borchert-Honda) -----------------------
        w_node = np.where(nodes.main[:N], lam, 1.0 - lam)
        w_bud = np.where(buds.terminal[:M], lam, 1.0 - lam)
        if axes:                                  # sink strength by category (GreenLab)
            bcat = np.minimum(nodes.cat[:N][bnode] + (~buds.terminal[:M]), 2)
            old_tip = np.zeros(M, bool)
            if branch_years > 0:                  # an old branch's own tip grows on as a twig
                old_tip = buds.terminal[:M] & (nodes.cat[:N][bnode] == 1) &                     (year - nodes.axis_birth[:N][bnode] >= branch_years * nodes.span[:N][bnode])
                bcat = np.where(old_tip, 2, bcat)
            w_node = w_node * sink[nodes.cat[:N]] * nodes.vigour[:N]
            w_bud = w_bud * sink[bcat] * np.where(buds.terminal[:M], nodes.vigour[:N][bnode], 1.0)
            done = np.zeros(M, bool)
            if twig_years > 0:                    # determinate twigs: the tip stops and stays a spur,
                age_ax = year - nodes.axis_birth[:N][bnode]          # which draws no resource
                c_ax = nodes.cat[:N][bnode]
                done = buds.terminal[:M] & np.where(
                    c_ax == 2, age_ax >= twig_years * nodes.span[:N][bnode],
                    (c_ax == 1) & (branch_years > 0) &
                    (age_ax >= (branch_years + twig_years) * nodes.span[:N][bnode]))
                w_bud = np.where(done, 0.0, w_bud)
            if juv_life:                          # a juvenile limb's whole life is over: none of its
                done = done | (nodes.life_end[:N][bnode] <= year)   # buds grow, and it is shed
                w_bud = np.where(done, 0.0, w_bud)
        # most internodes each bud can grow this season (its demand)
        cap = cap_cat[bcat] if axes else np.full(M, max_shoot)
        if axes and old_shoot >= 0 and branch_years > 0:     # an old limb's tip extends slowly
            cap = np.where(old_tip, old_shoot, cap)
        if axes and (twig_years > 0 or juv_life):  # a stopped twig tip grows no more
            cap = np.where(done, 0, cap)
        if axes and light_growth:                 # a limb's shoot grows with its tip's light (LIGNUM)
            cap = np.where(bcat > 0, cap * np.clip(qb, 0.0, 1.0), cap)
        # hydraulic limit: shoots grow less with height, so the leader follows
        # h = H (1 - exp(-c t / H)) at most (Ryan and Yoder 1997); axis_height_limit scales it
        # by category, so the leader can slow while the upper limbs still grow
        h_f = np.clip(1.0 - hlim_cat[bcat] * pos[bnode, 1] / h_max, 0.0, 1.0) if axes and h_max > 0 else 1.0
        v0 = max(alpha * Q[0] * budget - upkeep, 0.0)
        if by_demand:                             # a sink takes no more than it can use; the rest
            dem = np.where(buds.birth[:M] < year, cap * h_f, 0.0)     # goes to its neighbours
            v, vb = _share_by_demand(v0, par, levels, w_node * Q, bnode, w_bud * qb, dem)
        else:
            denom = np.zeros(N)
            np.add.at(denom, par[1:], (w_node * Q)[1:])
            np.add.at(denom, bnode, w_bud * qb)
            denom = np.maximum(denom, 1e-12)
            v = np.zeros(N)
            v[0] = v0
            for lvl in levels[1:]:
                p = par[lvl]
                v[lvl] = v[p] * w_node[lvl] * Q[lvl] / denom[p]
            vb = v[bnode] * w_bud * qb / denom[bnode]
        if inspect is not None:
            inspect({"year": year, "N": N, "nodes": nodes, "levels": levels, "light": Q, "resource": v,
                     "bud_node": bnode, "bud_resource": vb, "terminal": buds.terminal[:M], "lam": lam,
                     "shed_threshold": shed_thr, "upkeep": upkeep, "cap": cap})

        # ---- 4. bud fate: floor(v) internodes; prolepsis keeps this season's buds waiting -------
        if by_demand:
            grow = np.minimum(vb, cap * h_f)      # vb is already within the demand
        else:
            grow = np.minimum(vb, cap) * h_f      # internodes' worth of shoot this season
        if by_demand or (axes and h_max > 0):
            # fewer internodes, not shorter ones: an internode stays about one light cell long,
            # as the shadows assume. A fraction of an internode grows as a whole one that often
            # (seeded), never as a short one: short internodes pile leaves into one cell and darken it
            whole = np.floor(grow)
            extra = hash01(nodes.uid[bnode] * 7919 + year, seed, 31) < grow - whole
            ok = (cap > 0) if by_demand else (vb >= 1) & (cap > 0)
            count = np.where(ok, whole + extra, 0).astype(np.int64)
            grow = count.astype(np.float64)
        else:
            count = np.minimum(np.floor(vb).astype(np.int64), cap)
        if dominance > 0:                         # juvenile apical dominance: laterals near their axis tip wait
            reach = dominance * math.exp(-(year - 1) / seed_years)
            if reach > 0.01:
                main_, path_ = nodes.main[:N], nodes.path[:N]
                axis = np.arange(N)
                for lvl in levels[1:]:
                    axis[lvl] = np.where(main_[lvl], axis[par[lvl]], lvl)
                apex = np.zeros(N)
                np.maximum.at(apex, axis[live], path_[live])
                near = apex[axis[bnode]] - path_[bnode] < reach
                count[near & ~buds.terminal[:M]] = 0
        go = np.flatnonzero((count >= 1) & (buds.birth[:M] < year))
        if len(go) == 0:                          # nothing breaks this year; the season still ends
            end_season(year, carried)
            continue
        if int((nodes.state[:N] == ALIVE).sum()) + int(count[go].sum()) > MAX_LIVE:
            raise RuntimeError(f"bud model passed {MAX_LIVE} live nodes at year {year}: "
                               "lower buds.resource_per_light or raise buds.shoot_length")
        count_g = count[go]
        length = shoot * grow[go] / count_g       # a shoot is at most cap internodes long
        cur = bnode[go].copy()
        cur_dir = buds.dir[:M][go].copy()
        if wander > 0:                            # each season's shoot sets off a little askew (seeded)
            key = nodes.uid[cur] * 7919 + year
            ang = wander * np.sqrt(-2.0 * np.log(np.clip(hash01(key, seed, 43), 1e-9, 1.0)))   # Rayleigh
            phi_w = 2 * math.pi * hash01(key, seed, 47)
            e1, e2 = _basis(cur_dir)
            side = np.cos(phi_w)[:, None] * e1 + np.sin(phi_w)[:, None] * e2
            turned = normalize(np.cos(ang)[:, None] * cur_dir + np.sin(ang)[:, None] * side)
            limb = (bcat[go] > 0) if axes else ~(nodes.stem[cur] & buds.terminal[:M][go])   # the trunk keeps straight
            cur_dir = np.where(limb[:, None], turned, cur_dir)
        course = cur_dir.copy()                   # where the axis is going, without this season's kink
        if kink > 0:                              # this season's shoot sets off askew; the next one
            key = nodes.uid[cur] * 7919 + year    # sets off from the course again (no drift)
            ang = kink * np.sqrt(-2.0 * np.log(np.clip(hash01(key, seed, 59), 1e-9, 1.0)))   # Rayleigh
            if kink_alt:                          # alternate sides, in the plane of the axis's azimuth
                phi_k = nodes.phi[cur] + math.pi * (year % 2)
            else:
                phi_k = 2 * math.pi * hash01(key, seed, 61)
            e1, e2 = _basis(cur_dir)
            side = np.cos(phi_k)[:, None] * e1 + np.sin(phi_k)[:, None] * e2
            turned = normalize(np.cos(ang)[:, None] * cur_dir + np.sin(ang)[:, None] * side)
            limb = (bcat[go] > 0) if axes else ~(nodes.stem[cur] & buds.terminal[:M][go])
            cur_dir = np.where(limb[:, None], turned, cur_dir)
        light = vdir[cur]
        lateral_start = ~buds.terminal[:M][go]
        stats["shoots"] += len(go)

        # ---- 5. extend every growing shoot one internode at a time ------------------------------
        for k in range(int(count_g.max())):
            act = np.flatnonzero(count_g > k)
            p = cur[act]
            starts_axis = lateral_start[act] & (k == 0)
            on_stem = nodes.stem[p] & ~starts_axis
            if axes:
                cat_s = np.where(starts_axis, np.minimum(nodes.cat[p] + 1, 2), nodes.cat[p])
                reit = np.zeros(len(act), bool)
                if reiterate > 0:                 # partial reiteration (Halle and Oldeman): a limb's
                    # lateral starts a limb of its own, not a twig, so limbs fork into big limbs
                    reit = starts_axis & (nodes.cat[p] == 1) & (hash01(next_uid + np.arange(len(act)), seed, 71) < reiterate)
                    cat_s = np.where(reit, 1, cat_s)
                on_stem = cat_s == 0
                ang_s = ang_cat[cat_s]
                if angle_rate > 0:                # the set point sinks as the axis ages (Digby and Firn 1995)
                    age_s = np.where(starts_axis, 0.0, year - nodes.axis_birth[p])
                    ang_s = np.where(cat_s > 0, np.minimum(ang_s + angle_rate * age_s, np.maximum(math.radians(150.0), ang_s)), ang_s)
                set_pt = _set_point_at(cur_dir[act], ang_s, nodes.phi[p])
            else:
                set_pt = _set_point(cur_dir[act], on_stem, gsa, nodes.phi[p])
            eta_s = eta_cat[cat_s][:, None] if axes else eta
            d = normalize(cur_dir[act] + xi * light[act] + eta_s * set_pt)
            if kink > 0:                          # the course steers as the shoot does, unkinked
                course[act] = normalize(course[act] + xi * light[act] + eta_s * set_pt)
            s = nodes.reserve(len(act))
            ids = np.arange(s.start, s.stop)
            uids = np.arange(next_uid, next_uid + len(act))
            next_uid += len(act)
            nodes.uid[s] = uids
            nodes.stem[s] = on_stem
            if axes:
                nodes.cat[s] = cat_s
                nodes.axis_birth[s] = np.where(starts_axis, year, nodes.axis_birth[p])
                if vig_spread > 0 or juvenile > 0:
                    drawn = np.ones(len(act))
                    ramp = np.ones(len(act))
                    if vig_spread > 0:            # each new axis draws its vigour (AMAP's stochastic fates)
                        u = np.clip(hash01(uids, seed, 37), 1e-6, 1 - 1e-6)
                        z = math.sqrt(2.0) * _erfinv(2.0 * u - 1.0)
                        drawn = np.exp(vig_spread * z - 0.5 * vig_spread ** 2)
                    if juvenile > 0:              # a young trunk bears weak limbs (sequential
                        # differentiation): the trunk's age when the node bearing the bud grew,
                        # so a bud on the low trunk that breaks late still makes a juvenile limb
                        born = nodes.birth[p] if juv_life else year     # (span and vigour: the season
                        trunk_age = np.maximum(born - nodes.axis_birth[p], 1.0)   # the limb starts)
                        ramp = np.where((cat_s == 1) & ~reit, juv_floor + (1.0 - juv_floor) *
                                        np.minimum(trunk_age / juvenile, 1.0), 1.0)
                        if not juv_span:          # weak limbs
                            drawn = drawn * ramp
                    if juv_span:                  # or short-lived ones: fewer growing years
                        # a new twig takes its parent's span: a short-lived limb's twigs are short-lived too
                        twig_span = nodes.span[p] if juv_life else 1.0
                        nodes.span[s] = np.where(starts_axis, np.where(cat_s == 2, twig_span,
                                                 np.where(reit, nodes.span[p], ramp)), nodes.span[p])
                    if juv_life:                  # and its twigs stop with it, after its growing years
                        end = year + (branch_years + twig_years) * ramp
                        nodes.life_end[s] = np.where(starts_axis & (cat_s == 1) & ~reit,
                                                     np.where(ramp < 1.0, end, np.inf), nodes.life_end[p])
                    nodes.vigour[s] = np.where(starts_axis & (cat_s > 0), drawn,
                                               np.where(starts_axis, 1.0, nodes.vigour[p]))
            elif juv_life and juvenile > 0:       # without axis categories: temporary branches
                # (Barthelemy and Caraglio 2007). A lateral of the main stem grown while the stem
                # was young lives a span that grows with the stem's age then, and is then shed,
                # twigs and all: the young tree's low limbs feed it, and the crown base rises
                stem_age = np.maximum(nodes.birth[p], 1.0)
                ramp = juv_floor + (1.0 - juv_floor) * np.minimum(stem_age / juvenile, 1.0)
                nodes.life_end[s] = np.where(starts_axis & nodes.stem[p],
                                             np.where(ramp < 1.0, year + juvenile * ramp, np.inf),
                                             nodes.life_end[p])
            nodes.pos[s] = nodes.pos[p] + d * length[act, None]
            nodes.path[s] = nodes.path[p] + length[act]
            nodes.dir0[s] = d
            nodes.parent[s] = p
            nodes.birth[s] = year
            nodes.depth[s] = nodes.depth[p] + 1
            nodes.main[s] = ~starts_axis
            # phyllotaxis runs along an axis; a new axis starts at its own (seeded) azimuth
            nodes.phi[s] = np.where(starts_axis, 2 * math.pi * hash01(uids, seed, 23), nodes.phi[p] + phyllo)
            # one lateral bud per new node, or (acrotony) only on the shoot's last nodes
            if axes and B["axis_lateral_buds"]:   # lateral buds per shoot by category
                a_s = acro_cat[cat_s]
                budded = (a_s == 0) | (count_g[act] - k <= a_s)
            else:
                budded = np.ones(len(act), bool) if acro == 0 else (count_g[act] - k <= acro)
            if axes and branch_break < 1.0:       # a trunk's lateral bud becomes a limb only so often
                budded &= ~on_stem | (hash01(uids, seed, 41) < branch_break)
            if axes and twig_break < 1.0:         # a twig's lateral bud forms only so often: long whips
                budded &= (cat_s != 2) | (hash01(uids, seed, 53) < twig_break)
            if budded.any():
                sb = buds.reserve(int(budded.sum()))
                buds.node[sb] = ids[budded]
                buds.dir[sb] = _lateral_dir(d[budded], nodes.phi[s][budded], angle)
                buds.terminal[sb] = False
                buds.birth[sb] = year
            cur[act], cur_dir[act] = ids, d
        # the bud that grew now sits at the end of its shoot as that axis's terminal bud
        buds.node[go], buds.dir[go], buds.terminal[go] = cur, (course if kink > 0 else cur_dir), True

        end_season(year, carried)

    live_bud_pos = nodes.pos[buds.node[: buds.n]].copy()
    term_bud_nodes = nodes.uid[buds.node[: buds.n][buds.terminal[: buds.n]]]
    tree = _assemble(nodes, archive)
    N = len(tree["uid"])
    pos = tree["pos"]
    if not lit or seasons == 0 or buds.n == 0:
        expo, ldir = np.ones(N, np.float32), np.tile(np.array([0, 1, 0], np.float32), (N, 1))
    else:
        leafy = tree["birth"] >= seasons - 1
        leafy[np.isin(tree["uid"], term_bud_nodes)] = True
        leafy &= tree["state"] == ALIVE
        hs = age_state(params, float(age)).height_mult
        if model == "shadow":                     # shadow from the live buds, read at every node
            sh = _Shadow(live_bud_pos, B["shadow_cell"], B["shadow_a"], B["shadow_b"],
                         int(B["shadow_depth"]), B["shadow_sky"], B["shadow_scale"], B["ground"] == "opaque")
            expo, ldir = sh.sample(pos)
            stats["grid"] = list(sh.shape)
        else:
            field_ = _field(params, scene, pos, leafy, hs, max(MIN_CELL, shoot * 1.5))
            expo, ldir = _sample_by_cell(field_, pos)
            stats["grid"] = list(field_.density.shape)
    stats.update(nodes=N, alive=int((tree["state"] == ALIVE).sum()), buds=int(buds.n))
    return GrowthResult(
        pos=pos, parent=tree["parent"], birth=tree["birth"], state=tree["state"], depth=tree["depth"],
        shed_year=tree["shed_year"], shed_tips=tree["shed_tips"],
        exposure=expo, light_dir=ldir, attractors=np.zeros((0, 3)), attractor_state=np.zeros(0, np.int8),
        age=float(age), stats=stats, ring_area=tree["ring"])
