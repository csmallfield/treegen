from treegen.core.growth import grow
from treegen.metrics import tree_metrics
from treegen.pipeline import assemble_skeleton
from treegen.schema import Scene


def test_metrics_are_sane(small_oak):
    m = tree_metrics(assemble_skeleton(grow(small_oak, Scene(), 3, 40), small_oak, 3))
    assert 0 < m["crown_base"] < m["height"]
    assert 0 < m["bole_fraction"] < 1
    assert m["crown_width"] > 0 and m["dbh"] > 0 and m["branches"] > 0
    assert abs(m["crown_offset_x"]) < 0.25 * m["crown_width"]     # open field: no lean


def test_crown_openness_reads_sky_through_the_crown(small_oak):
    import copy

    from treegen.metrics import crown_openness
    sk = assemble_skeleton(grow(small_oak, Scene(), 3, 40), small_oak, 3)
    m = tree_metrics(sk)
    assert 0.0 < m["crown_openness"] < 1.0
    thick = copy.copy(sk)
    thick.radius = sk.radius * 6.0                                  # the same tree, much heavier wood
    assert crown_openness(thick, m["first_fork"]) < m["crown_openness"]


def test_pressler_wood_separates_twigs_from_the_trunk():
    import numpy as np

    from treegen.core.radii import ring_for_radius, ring_radius
    pipe = {"tip_radius": 0.0045, "pipe_exponent": 2.8, "ring_area": 0.0}
    press = {"tip_radius": 0.003, "pipe_exponent": 2.8, "ring_area": 1.4e-6}
    ring = np.array([1.0, 2000.0, 190000.0])                       # a shoot, a branch, an 80-year trunk
    rp, rq = ring_radius(ring, pipe), ring_radius(ring, press)
    assert rq[0] == 0.003 and rp[0] == 0.0045                       # a one-season shoot is its own size
    assert np.isclose(np.pi * (rq[2] ** 2 - rq[1] ** 2), 1.4e-6 * (ring[2] - ring[1]))   # area per tip-year
    assert rq[1] / rq[2] < rp[1] / rp[2]                            # branches thinner against the trunk
    for R in (pipe, press):
        assert np.isclose(ring_for_radius(float(ring_radius(np.array([500.0]), R)[0]), R), 500.0)
