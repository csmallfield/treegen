"""Stem and crown shape metrics, the photo profile, and the study helpers."""
import importlib.util

import numpy as np

from conftest import ROOT
from treegen.metrics import crown_profile, profile_error, stem_shape
from treegen.pipeline import Skeleton


def _skeleton(curves, radii, parents):
    """A skeleton from point lists: curves[c] is (n, 3), radii[c] per point, parents[c] = (curve, point)."""
    pts = np.concatenate([np.asarray(c, float) for c in curves])
    counts = np.array([len(c) for c in curves])
    offsets = np.concatenate([[0], np.cumsum(counts)])
    rad = np.concatenate([np.asarray(r, float) for r in radii])
    pc = np.array([p[0] for p in parents])
    pp = np.array([offsets[p[0]] + p[1] if p[0] >= 0 else -1 for p in parents])
    arc = np.zeros(len(pts))
    for c in range(len(curves)):
        a, b = offsets[c], offsets[c + 1]
        arc[a + 1:b] = np.cumsum(np.linalg.norm(np.diff(pts[a:b], axis=0), axis=1))
    P = len(pts)
    return Skeleton(points=pts, counts=counts, offsets=offsets, order=np.array([0] + [1] * (len(curves) - 1)),
                    parent_curve=pc, parent_point=pp, path=[None] * len(curves), radius=rad, arc_length=arc,
                    downstream_mass=np.zeros(P), light_exposure=np.ones(P), birth_age=np.zeros(P),
                    dead=np.zeros(P, bool), node=np.arange(P), height=float(pts[:, 1].max()), age=10.0)


def _trunk(top=10.0, n=11, r0=0.2, r1=0.05):
    y = np.linspace(0, top, n)
    return np.stack([np.zeros(n), y, np.zeros(n)], 1), np.linspace(r0, r1, n)


def test_leader_reach_finds_the_first_codominant_fork():
    trunk, rt = _trunk()
    # at 3 m: a thin limb (one leader) or one as thick as the stem above it (a split)
    for limb_r, reach in ((0.03, 1.0), (rt[4], 0.3)):
        limb = np.array([[0, 3, 0], [1, 4, 0], [2, 5, 0], [3, 6, 0]], float)
        sk = _skeleton([trunk, limb], [rt, [limb_r] * 4], [(-1, 0), (0, 3)])
        assert np.isclose(stem_shape(sk)["leader_reach"], reach)


def test_taper_and_lowest_limb():
    trunk, rt = _trunk(r0=0.2, r1=0.2)                              # a column
    limb = np.array([[0, 4, 0], [1, 4.5, 0], [2, 5, 0]], float)
    sk = _skeleton([trunk, limb], [rt, [0.05] * 3], [(-1, 0), (0, 4)])
    s = stem_shape(sk)
    assert np.isclose(s["taper_25"], 1.0) and np.isclose(s["taper_50"], 1.0)
    assert np.isclose(s["lowest_limb"], 4.0)                        # 0.05 >= 0.15 * 0.2
    cone, rc = _trunk(r0=0.2, r1=0.02)
    s = stem_shape(_skeleton([cone], [rc], [(-1, 0)]))
    assert 1.0 > s["taper_25"] > s["taper_50"] > s["taper_75"] > 0
    assert s["lowest_limb"] == 10.0                                 # no limb: clear to the top


def test_crown_profile_and_error():
    trunk, rt = _trunk()
    right = np.array([[0, 6, 0], [2, 6.5, 0], [4, 7, 0]], float)    # one limb, out to +X
    sk = _skeleton([trunk, right], [rt, [0.03] * 3], [(-1, 0), (0, 6)])
    left, rgt = crown_profile(sk)
    assert len(left) == len(rgt) == 10 and max(left) == 0.0
    assert np.isclose(rgt[6], 0.2) and np.isclose(rgt[7], 0.4) and rgt[0] == 0.0   # 2 m out at 6.5 m, 4 m at 7 m
    assert profile_error(left, rgt, left, rgt) == 0.0
    assert profile_error(left, rgt, rgt, left, sided=True) == 0.0   # a mirror image counts as the same
    half = [x / 2 for x in rgt]                                     # the same width, split evenly
    assert profile_error(left, rgt, half, half) == 0.0
    assert profile_error(left, rgt, half, half, sided=True) > 0
    assert profile_error(left, rgt, [0] * 10, [0] * 10) > 0


def test_photo_profile_measures_a_drawn_tree(tmp_path):
    from PIL import Image
    im = np.full((200, 200), 255, np.uint8)
    im[100:200, 98:102] = 0                                         # trunk, 100 px tall
    im[100:110, 60:150] = 0                                         # crown, top band, 40 px left, 50 right
    Image.fromarray(im).save(tmp_path / "t.png")
    spec = importlib.util.spec_from_file_location("photo_profile", ROOT / "scripts" / "photo_profile.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    m = mod.measure(tmp_path / "t.png")
    assert m["height_px"] == 99
    assert abs(m["crown_profile_left"][9] - 40 / 99) < 0.03 and abs(m["crown_profile_right"][9] - 50 / 99) < 0.03
    assert m["crown_profile_left"][0] < 0.03                         # the trunk alone at the bottom
    assert 0.85 < m["lowest_wood_off_trunk"] < 0.95


def test_study_overrides_keep_types():
    from treegen.study import load_params, tag
    p = load_params(ROOT / "species" / "quercus_buds.toml", "buds.ground=none;buds.bud_life=3;buds.tropism=0.2")
    assert p["buds"]["ground"] == "none" and p["buds"]["bud_life"] == 3 and p["buds"]["tropism"] == 0.2
    assert tag("buds.tropism=0.2;radii.pipe_exponent=2.4") == "tropism0.2_pipe_exponent2.4"


def test_inspect_sees_every_season_and_changes_nothing():
    from treegen.core.buds import grow_buds
    from treegen.schema import Scene, load_species
    p = load_species(ROOT / "species" / "quercus_buds.toml")
    years = []
    a = grow_buds(p, Scene(), 3, 8, inspect=lambda s: years.append(s["year"]))
    b = grow_buds(p, Scene(), 3, 8)
    assert years == list(range(1, 9))
    assert np.array_equal(a.pos, b.pos)
