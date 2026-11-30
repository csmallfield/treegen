import numpy as np
import pytest

from conftest import ROOT
from treegen.core.buds import grow_buds
from treegen.pipeline import Pipeline, assemble_skeleton
from treegen.schema import Scene, load_species


@pytest.fixture
def bud_oak():
    return load_species(ROOT / "species" / "quercus_buds.toml")


# The bud oak these tests were first written against (calib11 rank 2, vertical shadows).
# Tests that grow a tree near the edge of viability pin it, so a new calibration in the
# species file does not change what they check.
CALIB11 = {"shadow_sky": "zenith", "shadow_a": 0.0488, "shadow_b": 1.8072, "shadow_depth": 10,
           "shadow_cell": 0.3485, "shadow_scale": 0.0, "resource_per_light": 2.8844, "apical_control": 0.54,
           "apical_control_old": 0.4801, "shed_threshold": 0.2617, "max_path": 68.0488,
           "respiration": 0.0225, "wood_set": 0.1, "reaction_wood": 0.809, "bud_life": 5,
           "branching_angle": 40.8055, "light_weight": 0.1404, "tropism": -0.1149,
           "axis_juvenile_years": 0.0, "axis_juvenile_effect": "vigour",
           "shoot_kink": 0.0, "shoot_kink_alternate": False, "axis_upright_trunk": False}


def calib11(p, **buds):
    return {**p, "buds": {**p["buds"], **CALIB11, **buds}}


def plain(p, **buds):
    """The bud oak with the later additions off, so a test sees one mechanism at a time."""
    base = {"tropism": 0.1, "light_weight": 0.0, "bud_life": 0, "wood_set": 0.0, "reaction_wood": 0.0,
            "respiration": 0.0, "max_path": 0.0}
    return {**p, "buds": {**p["buds"], **base, **buds}}


def test_grows_a_tree_with_no_envelope_or_attractors(bud_oak):
    g = grow_buds(bud_oak, Scene(), 3, 20)
    assert len(g.pos) > 200 and len(g.attractors) == 0
    assert g.pos[:, 1].max() > 3.0                                  # it gained height
    assert np.all(g.parent[1:] >= 0) and np.all(g.parent[1:] < np.arange(1, len(g.parent)))
    sk = assemble_skeleton(g, bud_oak, 3)                           # and the rest of the pipeline takes it
    assert sk.curve_count > 10 and sk.dbh > 0


def test_deterministic_and_seeded(bud_oak):
    a, b, c = (grow_buds(bud_oak, Scene(), s, 15) for s in (7, 7, 8))
    assert np.array_equal(a.pos, b.pos)
    assert len(a.pos) != len(c.pos) or not np.allclose(a.pos, c.pos)


def test_young_tree_is_the_start_of_the_old_one(bud_oak):
    # without droop: wood that sags under later growth is the same wood in a new place
    rigid = {**bud_oak, "buds": {**bud_oak["buds"], "wood_set": 0.0, "reaction_wood": 0.0}}
    young, old = grow_buds(rigid, Scene(), 3, 10), grow_buds(rigid, Scene(), 3, 16)
    assert (old.birth > 10).any()                                    # it grew on (shedding can leave fewer nodes)
    # short-lived shed twigs are dropped from the output, so compare wood rather than arrays:
    # everything the old tree grew by year 10 is in the young tree, in the same place
    then = old.pos[old.birth <= 10]
    have = {tuple(p) for p in np.round(young.pos, 9)}
    assert len(then) > 20 and all(tuple(p) in have for p in np.round(then, 9))


def test_apical_control_trades_height_for_spread(bud_oak):
    def shape(lam):
        p = plain(bud_oak, apical_control=lam)
        g = grow_buds(p, Scene(), 3, 25)
        return g.pos[:, 1].max(), 2 * np.hypot(g.pos[:, 0], g.pos[:, 2]).max()
    (h_lo, w_lo), (h_hi, w_hi) = shape(0.46), shape(0.54)
    assert h_hi / w_hi > h_lo / w_lo                                # leaders favoured: taller, narrower


def test_pipeline_dispatches_on_growth_model(bud_oak):
    g, sk = Pipeline().skeleton(bud_oak, Scene(), 3, 12.0)
    assert len(g.attractors) == 0 and sk.height > 1.0


def test_shedding_removes_wood_and_keeps_the_tree_valid(bud_oak):
    from treegen.core.growth import SHED
    base = {**bud_oak["buds"], "axis_juvenile_years": 0.0}          # no temporary branches: light only
    off = {**bud_oak, "buds": {**base, "shed_threshold": 0.0, "shed_threshold_old": 0.0}}
    p = {**bud_oak, "buds": {**base, "shed_threshold": 0.4, "shed_threshold_old": 0.0}}
    kept, shed = grow_buds(off, Scene(), 3, 25), grow_buds(p, Scene(), 3, 25)
    # (shed wood that lived under KEEP_SHED_YEARS is counted but not kept in the output)
    assert kept.stats["shed_nodes"] == 0 and shed.stats["shed_nodes"] > 0
    assert shed.shed_tips.sum() > 0                                 # the wood below remembers them
    assert np.all(shed.shed_year[shed.state == SHED] - shed.birth[shed.state == SHED] >= 10)
    sk = assemble_skeleton(shed, p, 3)                              # shed wood is gone from the skeleton
    # (extraction also drops branch orders above max_order, hence <=)
    assert len(np.unique(sk.node)) <= (shed.state != SHED).sum()
    assert shed.state[0] != SHED                                    # never the main stem


def test_apical_control_changes_over_the_trees_life(bud_oak):
    def height(old):
        p = {**plain(bud_oak, apical_control=0.5, apical_control_old=old),
             "meta": {**bud_oak["meta"], "max_age": 30}}
        return grow_buds(p, Scene(), 3, 30).pos[:, 1].max()
    assert height(0.56) > height(0.44)                              # leaders favoured late: taller



def test_annual_rings_thicken_long_lived_wood_most(bud_oak):
    g = grow_buds(bud_oak, Scene(), 3, 25)
    assert g.ring_area is not None and g.ring_area[0] == g.ring_area.max()   # the root carried the most
    sk = assemble_skeleton(g, bud_oak, 3)
    assert sk.radius[0] > 10 * sk.radius[sk.offsets[1:] - 1].min()            # trunk base far above a twig


def test_hydraulic_limit_slows_height(bud_oak):
    free = {**bud_oak, "buds": {**bud_oak["buds"], "max_height": 0.0}}
    capped = {**bud_oak, "buds": {**bud_oak["buds"], "max_height": 8.0}}
    h_free = grow_buds(free, Scene(), 3, 30).pos[:, 1].max()
    h_cap = grow_buds(capped, Scene(), 3, 30).pos[:, 1].max()
    assert h_cap < h_free and h_cap < 9.0


def test_shadow_propagation_darkens_the_inside_of_a_crown(bud_oak):
    from treegen.core.buds import _Shadow
    # a dense block of buds: the cells below its middle get far less light than its top
    xs = np.linspace(-1, 1, 9)
    block = np.array([[x, y, z] for x in xs for z in xs for y in (2.0, 2.25, 2.5)])
    sh = _Shadow(block, 0.25, 0.1, 2.0, 6)
    q, v = sh.sample(np.array([[0.0, 2.5, 0.0], [0.0, 1.5, 0.0], [5.0, 2.0, 5.0]]))
    assert q[0] > q[1] and q[2] == pytest.approx(1.0)                # lit top, shaded below, open space
    assert v[1, 1] < 0 or abs(v[1, 1]) < 1.0                          # a direction, not NaN
    p = {**bud_oak, "buds": {**bud_oak["buds"], "light_model": "shadow", "shadow_a": 0.05}}
    g = grow_buds(p, Scene(), 3, 20)
    assert g.stats["alive"] > 50 and g.exposure.min() < 0.1 < g.exposure.max()


def test_overcast_sky_casts_slanting_shadows(bud_oak):
    from treegen.core.buds import _Shadow, _sky
    sky = _sky("overcast")
    assert len(sky) == 13 and sum(w for _, w, _ in sky) == pytest.approx(1.0)
    assert all(abs(np.linalg.norm(d) - 1.0) < 1e-9 and d[1] > 0 for d, _, _ in sky)
    # a dense crown 2 m across: straight below it, sideways light gets in; out to the side
    # and below, only slanting shadows reach
    xs = np.linspace(-1, 1, 9)
    block = np.array([[x, y, z] for x in xs for z in xs for y in (4.0, 4.25, 4.5)])
    under, beside = [0.0, 2.5, 0.0], [3.5, 2.5, 0.0]               # beside: past the vertical penumbra
    zen, ovc = (_Shadow(block, 0.25, 0.1, 1.5, 10, s) for s in ("zenith", "overcast"))
    pts = np.array([under, beside])
    assert ovc.sample(pts)[0][0] > zen.sample(pts)[0][0]              # less shade straight below
    shade = [sh.s[tuple(sh._index(pts)[1])] for sh in (zen, ovc)]
    assert shade[0] == 0.0 and shade[1] > 0.0                         # only slanting shade reaches the side
    g = grow_buds({**bud_oak, "buds": {**bud_oak["buds"], "shadow_sky": "overcast"}}, Scene(), 3, 20)
    assert g.stats["alive"] > 50
    # each direction spreads only over its own patch of sky, never the paper's 45 deg cone
    assert all(0.3 < sp < 0.6 for _, _, sp in sky) and _sky("zenith")[0][2] == 1.0


@pytest.mark.parametrize("sky", ["zenith", "overcast"])
def test_shadow_scale_makes_the_cell_only_a_resolution(sky):
    from treegen.core.buds import _Shadow
    rng = np.random.default_rng(0)
    d = rng.normal(size=(4000, 3))
    d /= np.linalg.norm(d, axis=1, keepdims=True)
    crown = d * 3 * rng.random((4000, 1)) ** (1 / 3) + [0, 6, 0]     # 4000 buds in a 3 m ball
    pts = np.vstack([np.stack([np.linspace(-4, 4, 41), np.full(41, 5.0), np.zeros(41)], 1),
                     np.stack([np.zeros(30), np.linspace(1, 9, 30), np.zeros(30)], 1)])

    def expo(cell, scale):
        return _Shadow(crown, cell, 0.05, 1.8, 8, sky, scale).sample(pts)[0]

    ref = expo(0.3, 0.0)
    assert np.array_equal(expo(0.3, 0.3), ref)                         # scale = cell is the paper
    assert np.abs(expo(0.15, 0.0) - ref).mean() > 0.3                  # without it, a finer grid is a brighter crown
    for cell in (0.15, 0.1):
        assert np.abs(expo(cell, 0.3) - ref).mean() < 0.05             # with it, the same crown


def test_upright_shoots_survive_under_the_sky(bud_oak):
    # With shadows straight down, shoots stacked in a column shade each other out, so an
    # oak with upward tropism is stunted (a few hundred tips); with light from the sky it
    # keeps growing (thousands)
    up = calib11(bud_oak, tropism=0.2)
    zen = grow_buds(up, Scene(), 3, 40)
    sky = grow_buds({**up, "buds": {**up["buds"], "shadow_sky": "overcast"}}, Scene(), 3, 40)
    assert zen.stats["alive"] < 500 < 2000 < sky.stats["alive"]


def test_a_lateral_that_took_over_the_crown_is_not_shed_as_a_branch(bud_oak):
    # This sapling loses its leader below 1 m and grows on as one lateral. Judged as a
    # branch, that lateral, the whole crown, was shed in its first bad year (year 18,
    # 323 nodes to 8). Carrying most of the tips, it is judged as stem and lives on.
    p = {**bud_oak, "buds": {**bud_oak["buds"], "tropism": 0.05, "light_weight": 0.1}}
    assert grow_buds(p, Scene(), 1, 20).stats["alive"] > 100


def test_growth_time_droop_bends_long_limbs_and_spares_the_trunk(bud_oak):
    from treegen.core.buds import _Grow, _sag
    # a vertical trunk of 10 nodes with a horizontal limb of 20 from its top
    n_trunk, n_limb = 10, 20
    nodes = _Grow({"pos": (np.float64, (3,), 0.0), "parent": (np.int64, (), -1), "depth": (np.int32, (), 0),
                   "state": (np.int8, (), 0), "ring": (np.float64, (), 0.0)})
    nodes.reserve(n_trunk + n_limb)
    for i in range(n_trunk):
        nodes.pos[i] = (0.0, 0.3 * i, 0.0)
        nodes.parent[i], nodes.depth[i], nodes.ring[i] = i - 1, i, 4000.0      # thick, stiff
    for j in range(n_limb):
        k = n_trunk + j
        nodes.pos[k] = (0.3 * (j + 1), 0.3 * (n_trunk - 1), 0.0)
        nodes.parent[k], nodes.depth[k], nodes.ring[k] = k - 1, k, 30.0       # a slender limb
    tip = nodes.n - 1
    tip_before, trunk_before = nodes.pos[tip].copy(), nodes.pos[:n_trunk].copy()
    _sag(nodes, bud_oak, wood_set=1.0)
    assert nodes.pos[tip, 1] < tip_before[1] - 0.01                         # the limb tip dropped
    assert np.allclose(nodes.pos[:n_trunk], trunk_before, atol=1e-3)       # the trunk barely moved


def test_droop_from_added_load_bends_a_constant_load_once(bud_oak):
    from treegen.core.buds import _Grow, _sag

    def limb():
        g = _Grow({"pos": (np.float64, (3,), 0.0), "parent": (np.int64, (), -1), "depth": (np.int32, (), 0),
                   "state": (np.int8, (), 0), "ring": (np.float64, (), 0.0), "moment": (np.float64, (), 0.0)})
        g.reserve(21)
        for k in range(21):                                         # a stiff base, then a horizontal limb
            g.pos[k] = (0.3 * k, 1.0, 0.0)
            g.parent[k], g.depth[k], g.ring[k] = k - 1, k, (40000.0 if k == 0 else 1000.0)
        return g

    def drops(added):
        g = limb()
        heights = [g.pos[20, 1]]
        for _ in range(3):                                          # three seasons, no growth
            _sag(g, bud_oak, wood_set=1.0, added=added)
            heights.append(g.pos[20, 1])
        return -np.diff(heights)

    total, added = drops(False), drops(True)
    assert total[0] > 0.01 and total[2] > 0.5 * total[0]            # the same load bends it every year
    assert added[0] > 0.01 and added[2] < 0.2 * added[0]             # set wood holds the shape


def test_respiration_levels_off_growth(bud_oak):
    # shedding off: with it on, the free tree's extra growth shades and sheds itself, and which
    # tree ends with more live nodes is down to the seed
    free = plain(bud_oak, respiration=0.0, shed_threshold=0.0)
    costly = plain(bud_oak, respiration=0.05, shed_threshold=0.0)
    a, b = grow_buds(free, Scene(), 3, 40), grow_buds(costly, Scene(), 3, 40)
    assert b.stats["alive"] < a.stats["alive"]                      # upkeep leaves less to grow with


def _late_side_shoots(g, life):
    """Side shoots that broke more than `life` years after the node carrying their bud.

    A shoot that breaks after a sibling already has must come from a lateral bud; a
    terminal bud may wait for years and is not limited by bud_life.
    """
    c = np.flatnonzero(g.parent >= 0)
    gap = g.birth[c] - g.birth[g.parent[c]]
    first = np.full(len(g.parent), np.inf)
    np.minimum.at(first, g.parent[c], g.birth[c])
    return int(((gap > life) & (g.birth[c] > first[g.parent[c]])).sum())


def test_buds_that_never_break_go_latent(bud_oak):
    # Not judged by tree size: dropping weak buds leaves more vigour for the rest, so
    # the live node count rises or falls with the seed.
    forever = {**bud_oak, "buds": {**bud_oak["buds"], "bud_life": 0}}
    short = {**bud_oak, "buds": {**bud_oak["buds"], "bud_life": 2}}
    a, b = grow_buds(forever, Scene(), 3, 40), grow_buds(short, Scene(), 3, 40)
    assert b.stats["alive"] > 50                                    # still a tree
    assert _late_side_shoots(a, 2) > 0                              # old buds do break without it
    assert _late_side_shoots(b, 2) == 0                             # old wood stops sprouting


def test_side_shoots_grow_toward_their_set_point(bud_oak):
    def lateral_rise(angle):
        g = grow_buds(plain(calib11(bud_oak), lateral_angle=angle, tropism=0.5), Scene(), 3, 15)
        d = g.pos[1:] - g.pos[g.parent[1:]]
        d /= np.maximum(np.linalg.norm(d, axis=1, keepdims=True), 1e-12)
        side = np.hypot(g.pos[1:, 0], g.pos[1:, 2]) > 0.3                # off the stem
        return d[side, 1].mean()
    assert lateral_rise(70.0) < lateral_rise(0.0)                   # plagiotropic shoots run flatter


def test_a_shoot_is_never_longer_than_max_shoot_internodes(bud_oak):
    # resource well past what the cap uses: internodes stay shoot_length long, not stretched
    p = plain(calib11(bud_oak), resource_per_light=8.0, max_shoot=3, lateral_buds=1)
    g = grow_buds(p, Scene(), 3, 8)
    seg = np.linalg.norm(g.pos[1:] - g.pos[g.parent[1:]], axis=1)
    assert seg.max() <= p["buds"]["shoot_length"] * 1.0001
    assert g.pos[:, 1].max() <= 8 * 3 * p["buds"]["shoot_length"] + 1e-6


def test_leaves_on_shoots_gather_light_the_buds_alone_miss(bud_oak):
    # with one lateral bud per shoot, most internodes have no bud; with leaves = "shoots"
    # their leaves still gather light
    def light(leaves):
        got = []
        p = plain(calib11(bud_oak), lateral_buds=1, leaves=leaves)
        grow_buds(p, Scene(), 3, 5, inspect=lambda s: got.append(s["light"][0]))
        return got
    buds, shoots = light("buds"), light("shoots")
    assert buds[0] == shoots[0]                                     # the seedling: one bud, no shoot yet
    assert shoots[-1] > 1.5 * buds[-1]


AXES = {"axis_max_shoot": [5, 3, 1], "axis_sink": [1.0, 0.3, 0.15], "axis_angle": [0, 55, 110],
        "leaves": "shoots", "apical_dominance": 0.0}


def test_axis_categories_step_down_from_trunk_to_twig(bud_oak):
    got = {}

    def look(s):
        N, n = s["N"], s["nodes"]
        got.update(cat=n.cat[:N].copy(), par=n.parent[:N].copy(), main=n.main[:N].copy())
    grow_buds(plain(calib11(bud_oak), **AXES), Scene(), 3, 12, inspect=look)
    cat, par, main = got["cat"], got["par"], got["main"]
    assert set(np.unique(cat)) == {0, 1, 2}
    i = np.arange(1, len(cat))
    assert np.all(cat[i][main[i]] == cat[par[i]][main[i]])          # an axis keeps its category
    lat = i[~main[i]]
    assert np.all(cat[lat] == np.minimum(cat[par[lat]] + 1, 2))     # a lateral starts one down


def test_determinate_twigs_stop_growing(bud_oak):
    def twig_length(years):
        g = grow_buds(plain(calib11(bud_oak), **AXES, axis_twig_years=years), Scene(), 3, 15)
        return len(g.pos)
    assert twig_length(2) < twig_length(0)                          # stopped twigs add no wood


def test_trunk_bud_break_spaces_out_the_limbs(bud_oak):
    def limbs(p_break):
        got = {}

        def look(s):
            N, n = s["N"], s["nodes"]
            got.update(n=int(((n.cat[:N] == 1) & ~n.main[:N]).sum()))
        grow_buds(plain(calib11(bud_oak), **AXES, axis_branch_break=p_break), Scene(), 3, 12, inspect=look)
        return got["n"]
    assert limbs(0.4) < limbs(1.0)                                  # fewer limbs leave the trunk


def test_limbs_arch_over_as_their_set_point_sinks(bud_oak):
    def limb_rise(rate):
        g = grow_buds(plain(calib11(bud_oak), **AXES, tropism=0.5, axis_angle_rate=rate), Scene(), 3, 15)
        d = g.pos[1:] - g.pos[g.parent[1:]]
        d /= np.maximum(np.linalg.norm(d, axis=1, keepdims=True), 1e-12)
        side = np.hypot(g.pos[1:, 0], g.pos[1:, 2]) > 0.5
        return d[side, 1].mean()
    assert limb_rise(6.0) < limb_rise(0.0)                          # older limb growth aims lower


def test_shoot_wander_bends_limbs_and_spares_the_trunk(bud_oak):
    got = {}

    def look(s):
        N, n = s["N"], s["nodes"]
        got.update(pos=n.pos[:N].copy(), cat=n.cat[:N].copy())
    p = plain(calib11(bud_oak), **AXES, shoot_wander=20.0)
    grow_buds(p, Scene(), 3, 10, inspect=look)
    trunk = got["cat"] == 0
    assert np.abs(got["pos"][trunk][:, [0, 2]]).max() < 0.05       # the trunk stays straight
    a = grow_buds(p, Scene(), 3, 10)
    b = grow_buds(plain(calib11(bud_oak), **AXES), Scene(), 3, 10)
    assert not (len(a.pos) == len(b.pos) and np.allclose(a.pos, b.pos))


def _cat_tree(p, seed=3, age=12):
    got = {}

    def look(s):
        N, n = s["N"], s["nodes"]
        got.update(pos=n.pos[:N].copy(), cat=n.cat[:N].copy(), par=n.parent[:N].copy(),
                   main=n.main[:N].copy())
    grow_buds(p, Scene(), seed, age, inspect=look)
    return got


def test_twig_tropism_makes_twigs_hang(bud_oak):
    def twig_aim(eta):
        t = _cat_tree(plain(calib11(bud_oak), **{**AXES, "axis_angle": [0, 55, 160]},
                            axis_tropism=[0.1, 0.1, eta]))
        i = np.flatnonzero(t["cat"][1:] == 2) + 1
        d = t["pos"][i] - t["pos"][t["par"][i]]
        return (d[:, 1] / np.maximum(np.linalg.norm(d, axis=1), 1e-12)).mean()
    assert twig_aim(2.0) < twig_aim(0.1) - 0.2                      # strongly drawn twigs point down


def test_share_by_demand_caps_sinks_and_passes_on_the_rest():
    from treegen.core.buds import _share_by_demand
    from treegen.core.util import depth_levels
    # root 0 with child node 1; bud 0 on the root, buds 1 and 2 on node 1
    par = np.array([0, 0])
    levels = depth_levels(np.array([0, 1]))
    a_node = np.array([1.0, 1.0])
    bnode = np.array([0, 1, 1])
    a_bud = np.array([1.0, 3.0, 1.0])
    dem = np.array([10.0, 1.0, 10.0])
    v, vb = _share_by_demand(6.0, par, levels, a_node, bnode, a_bud, dem)
    assert np.all(vb <= dem + 1e-9)
    assert vb[1] == pytest.approx(1.0)                              # the full bud is capped ...
    assert vb.sum() == pytest.approx(6.0)                           # ... and nothing is lost
    v, vb = _share_by_demand(100.0, par, levels, a_node, bnode, a_bud, dem)
    assert vb == pytest.approx(dem)                                 # more than all demand: each gets its own


def test_upright_trunk_resists_the_crown_sagging_it(bud_oak):
    def lean(upright):
        t = _cat_tree(plain(calib11(bud_oak), **AXES, wood_set=1.5, axis_upright_trunk=upright), age=15)
        trunk = t["cat"] == 0
        return np.hypot(t["pos"][trunk][:, 0], t["pos"][trunk][:, 2]).max()
    assert lean(True) < 0.05                                        # the trunk stays plumb
    assert lean(True) <= lean(False)


def test_twig_break_leaves_twigs_less_branched(bud_oak):
    def twig_laterals(chance):
        t = _cat_tree(plain(calib11(bud_oak), **AXES, axis_twig_break=chance), age=12)
        i = np.arange(1, len(t["cat"]))
        lat = i[~t["main"][i]]
        return int((t["cat"][t["par"][lat]] == 2).sum()) / max(int((t["cat"] == 2).sum()), 1)
    assert twig_laterals(0.2) < twig_laterals(1.0)


def test_buckling_safety_thickens_a_slender_stem(bud_oak):
    from treegen.pipeline import assemble_skeleton
    p = plain(calib11(bud_oak), **AXES)
    g = grow_buds(p, Scene(), 3, 15)

    def dbh(safety):
        q = {**p, "radii": {**p["radii"], "ring_area": 2e-7, "buckling_safety": safety}}
        return assemble_skeleton(g, q, 3).dbh
    h = float(g.pos[:, 1].max())
    need = (2.0 * (h - 1.3) / (0.792 * (8.0e9 / (750.0 * 9.81)) ** (1 / 3))) ** 1.5   # at breast height
    assert dbh(0.0) < need                                          # foliage alone: too slender
    assert dbh(2.0) >= 0.8 * need                                    # held to the buckling margin


def _limb_shape(t):
    """Mean turn between successive limb internodes (deg) and mean limb chord / path."""
    pos, par, main, cat = t["pos"], t["par"], t["main"], t["cat"]
    n = len(cat)
    axis = np.arange(n)
    for i in range(1, n):                                  # parents come before children
        if main[i]:
            axis[i] = axis[par[i]]
    v = np.zeros_like(pos)
    v[1:] = pos[1:] - pos[par[1:]]
    seg = np.linalg.norm(v, axis=1)
    turns, ratios = [], []
    for a in np.unique(axis[cat == 1]):
        idx = np.flatnonzero(axis == a)
        if len(idx) < 6:
            continue
        u = v[idx] / np.maximum(seg[idx, None], 1e-12)
        turns.extend(np.degrees(np.arccos(np.clip((u[1:] * u[:-1]).sum(1), -1, 1))))
        chord = np.linalg.norm(pos[idx[-1]] - pos[par[idx[0]]])
        ratios.append(chord / seg[idx].sum())
    return float(np.mean(turns)), float(np.mean(ratios))


def test_shoot_kink_bends_limbs_without_drift(bud_oak):
    base = plain(calib11(bud_oak), **AXES)
    turn0, _ = _limb_shape(_cat_tree(base, age=15))
    turn_k, straight_k = _limb_shape(_cat_tree({**base, "buds": {**base["buds"], "shoot_kink": 25.0}}, age=15))
    _, straight_w = _limb_shape(_cat_tree({**base, "buds": {**base["buds"], "shoot_wander": 25.0}}, age=15))
    assert turn_k > turn0 + 1.0                  # angular kinks along the limbs
    assert straight_k > straight_w               # but the limb keeps its course: wander drifts


def test_axis_height_limit_spares_upper_limbs(bud_oak):
    def upper_limb_length(limit):
        p = plain(calib11(bud_oak), **AXES, max_height=8.0, axis_height_limit=limit)
        t = _cat_tree(p, age=20)
        pos, par, cat = t["pos"], t["par"], t["cat"]
        i = np.arange(1, len(cat))
        up = i[(cat[i] > 0) & (pos[i, 1] > 0.5 * pos[:, 1].max())]
        return float(np.linalg.norm(pos[up] - pos[par[up]], axis=1).sum())
    assert upper_limb_length([1.0, 0.0, 0.0]) > 1.2 * upper_limb_length([1.0, 1.0, 1.0])


def test_axis_juvenile_years_weakens_low_limbs(bud_oak):
    def low_limb_length(juvenile):
        p = plain(calib11(bud_oak), **AXES, axis_juvenile_years=juvenile)
        t = _cat_tree(p, age=20)
        pos, par, cat = t["pos"], t["par"], t["cat"]
        i = np.arange(1, len(cat))
        low = i[(cat[i] > 0) & (pos[i, 1] < 0.3 * pos[:, 1].max())]
        return float(np.linalg.norm(pos[low] - pos[par[low]], axis=1).sum())
    assert low_limb_length(15.0) < 0.7 * low_limb_length(0.0)


def test_axis_juvenile_span_keeps_low_limbs_short(bud_oak):
    def low_limbs(**kw):
        p = plain(calib11(bud_oak), **AXES, axis_branch_years=6, axis_twig_years=6, **kw)
        t = _cat_tree(p, age=20)
        pos, par, cat = t["pos"], t["par"], t["cat"]
        i = np.arange(1, len(cat))
        low = i[(cat[i] > 0) & (pos[i, 1] < 0.3 * pos[:, 1].max())]
        return len(low), float(np.linalg.norm(pos[low] - pos[par[low]], axis=1).sum())
    n0, len0 = low_limbs()
    n_s, len_s = low_limbs(axis_juvenile_years=30.0, axis_juvenile_effect="span")
    assert n_s > 0                               # the low limbs are still there
    assert len_s < 0.7 * len0                    # but shorter


def test_axis_juvenile_life_sheds_low_limbs_whole(bud_oak):
    def low_wood(effect):
        p = plain(calib11(bud_oak), **AXES, axis_branch_years=6, axis_twig_years=6, shed_threshold=0.1,
                  shed_measure="exposure", axis_juvenile_years=15.0, axis_juvenile_effect=effect)
        t = _cat_tree(p, age=25)
        pos, par, cat = t["pos"], t["par"], t["cat"]
        i = np.arange(1, len(cat))
        low = i[(cat[i] > 0) & (pos[i, 1] < 0.3 * pos[:, 1].max())]
        return float(np.linalg.norm(pos[low] - pos[par[low]], axis=1).sum())
    # span stops only the young limbs' tips, and their twigs grow on into bushes;
    # life stops the whole limb, which is then shed
    assert low_wood("life") < 0.5 * low_wood("span")


def test_axis_reiteration_lets_limbs_bear_limbs(bud_oak):
    def limb_wood(**kw):
        p = plain(calib11(bud_oak), **AXES, **kw)
        t = _cat_tree(p, age=15)
        return int((t["cat"] == 1).sum())
    # a limb's laterals are twigs; with reiteration some are limbs, so there is more limb wood
    assert limb_wood(axis_reiteration=0.3) > 1.2 * limb_wood()


def test_juvenile_life_without_axes_clears_the_low_stem(bud_oak):
    def low_wood(**kw):
        kw = {"axis_juvenile_years": 0.0, **kw}
        t = _cat_tree({**bud_oak, "buds": {**bud_oak["buds"], **kw}}, age=15)   # the oak itself:
        # the test oak has no low limbs to clear
        pos, par, main = t["pos"], t["par"], t["main"]
        stem = np.zeros(len(par), bool)
        stem[0] = True
        base = np.zeros(len(par))                    # height where each node's limb leaves the stem
        for i in range(1, len(par)):                 # parents come before their children
            stem[i] = stem[par[i]] and main[i]
            base[i] = pos[par[i], 1] if stem[par[i]] and not stem[i] else base[par[i]]
        return int((~stem & (base < 0.2 * pos[:, 1].max())).sum())
    # temporary branches: the young stem's laterals are shed, so the crown base rises
    n0 = low_wood()
    assert n0 > 0
    assert low_wood(axis_juvenile_effect="life", axis_juvenile_years=6.0) < 0.5 * n0
