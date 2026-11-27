"""Silhouette measurements for regression-checking the definition of done.

Numbers that describe what the contact sheet shows, so a change that is meant to
move one of them (say, bole length in a forest) can be checked against the ones
that are meant to stay put.
"""
from __future__ import annotations

import numpy as np


def tree_metrics(sk) -> dict:
    """Height, DBH, first fork, crown base, crown width and lean of one skeleton (metres)."""
    live = ~sk.dead
    pts = sk.points

    # crown base: 5th percentile height of living branch wood (everything but the main stem).
    # A percentile, not the lowest limb, so one surviving twig low on the bole does not count.
    branch = live.copy()
    branch[sk.offsets[0]:sk.offsets[1]] = False
    base = float(np.percentile(pts[branch, 1], 5)) if branch.any() else float(sk.height)

    # first fork: lowest point on the main stem where a living limb at least 30% of the
    # stem's radius leaves it. What the eye reads as "where the trunk ends".
    first_fork = float(sk.height)
    for c in np.flatnonzero(sk.parent_curve == 0):
        a, b = sk.offsets[c], sk.offsets[c + 1]
        pp = sk.parent_point[c]
        if b - a < 2 or not live[a + 1:b].any():
            continue
        if sk.radius[a + 1] >= 0.3 * sk.radius[pp]:
            first_fork = min(first_fork, float(pts[pp, 1]))

    # whips: limbs over 3 m long and more than 150x their base diameter, which wood
    # could not hold up (a self-supporting limb thickens as length^1.5)
    whips, slender = 0, []
    for c in np.flatnonzero(sk.order >= 1):
        a, b = sk.offsets[c], sk.offsets[c + 1]
        if b - a < 3:
            continue
        length = sk.arc_length[b - 1] - sk.arc_length[a]
        if length > 3.0:
            ld = length / (2 * sk.radius[a + 1])
            slender.append(ld)
            whips += ld > 150

    stick_inner, stick_mid = _sticks(sk)
    gap_inner, gap_outer = _fork_gaps(sk)
    lean, bend = _limbs(sk)

    lp = pts[live]
    rad = np.hypot(lp[:, 0], lp[:, 2])
    crown = lp[lp[:, 1] >= base] if (lp[:, 1] >= base).any() else lp
    return {
        "height": float(sk.height),
        "dbh": float(sk.dbh),
        "first_fork": first_fork,
        "crown_base": base,
        "bole_fraction": base / max(sk.height, 1e-9),
        "crown_width": float(2 * np.percentile(rad, 99)) if len(rad) else 0.0,
        "crown_offset_x": float(crown[:, 0].mean()) if len(crown) else 0.0,
        "branches": int(sk.curve_count),
        "whips": int(whips),
        "limb_ld_p95": float(np.percentile(slender, 95)) if slender else 0.0,
        "stick_inner": stick_inner,
        "stick_mid": stick_mid,
        "fork_gap_inner": gap_inner,
        "fork_gap_outer": gap_outer,
        "limb_angle": lean,
        "limb_bend": bend,
        "crown_openness": crown_openness(sk, first_fork),
    }


# The winter reference photo (reference/quercus_robur_winter.jpg) shows the tree 440 px
# tall; its crown, measured the same way, is 70% sky (69-72% across edge thresholds).
OPENNESS_PX = 440
OPENNESS_REFERENCE = 0.70


def crown_openness(sk, crown_base=None, px: int = OPENNESS_PX, depth: float = 0.85) -> float:
    """Share of the crown's side silhouette that is sky, as a photo of the tree would show it.

    The skeleton is drawn side on (two views, averaged) at px pixels for its height, the
    resolution of the reference photo. A branch thinner than a pixel adds coverage in
    proportion to its width, as a fine twig reads grey; thicker wood fills the pixels it
    crosses. Each pixel row from the crown top down through `depth` of the crown (to the
    crown base, the first fork by default) spans from its outermost branch to the other;
    openness is the uncovered share of all those spans. 0 is a solid crown.
    """
    H = float(sk.height)
    if H <= 0 or sk.curve_count == 0:
        return 0.0
    base = H * 0.3 if crown_base is None else float(crown_base)
    cell = H / px
    ia, ib = [], []
    for c in range(sk.curve_count):
        a, b = sk.offsets[c], sk.offsets[c + 1]
        ia.append(np.arange(a, b - 1))
        ib.append(np.arange(a + 1, b))
    ia, ib = np.concatenate(ia), np.concatenate(ib)
    out = []
    for axes in ([0, 1], [2, 1]):
        P = sk.points[:, axes]
        p0, p1 = P[ia], P[ib]
        r = 0.5 * (sk.radius[ia] + sk.radius[ib])
        seg = np.linalg.norm(p1 - p0, axis=1)
        n = np.maximum(np.ceil(seg / (0.5 * cell)).astype(np.int64), 1)
        rep = np.repeat(np.arange(len(seg)), n)
        t = (np.arange(len(rep)) - np.repeat(np.cumsum(n) - n, n) + 0.5) / n[rep]
        pts = p0[rep] + (p1[rep] - p0[rep]) * t[:, None]
        rr, step = r[rep], (seg / n)[rep]
        half = int(np.ceil(np.abs(pts[:, 0]).max() / cell)) + 2 if len(pts) else 2
        rows = int(np.ceil(H / cell)) + 2
        ix = np.floor(pts[:, 0] / cell).astype(np.int64) + half
        iy = np.clip(np.floor(pts[:, 1] / cell).astype(np.int64), 0, rows - 1)
        cov = np.zeros((rows, 2 * half + 1))
        thin = 2 * rr < cell
        np.add.at(cov, (iy[thin], ix[thin]), 2 * rr[thin] * step[thin] / (cell * cell))
        cov = np.minimum(cov, 1.0)
        k = np.ceil(rr[~thin] / cell).astype(np.int64)
        tx, ty = ix[~thin], iy[~thin]
        for kk in np.unique(k):                                       # stamp thick wood as discs
            sel = k == kk
            oy, ox = np.mgrid[-kk:kk + 1, -kk:kk + 1]
            disc = ox * ox + oy * oy <= kk * kk
            ox, oy = ox[disc], oy[disc]
            yy = np.clip(ty[sel][:, None] + oy[None, :], 0, rows - 1)
            xx = np.clip(tx[sel][:, None] + ox[None, :], 0, cov.shape[1] - 1)
            cov[yy.ravel(), xx.ravel()] = 1.0
        y_top = min(int(np.floor(H / cell)), rows - 1)
        y_low = max(int(np.floor((H - depth * (H - min(base, H))) / cell)), 0)
        filled = span = 0.0
        for y in range(y_low, y_top + 1):
            xs = np.flatnonzero(cov[y] > 0.3)
            if len(xs) < 2:
                continue
            s = cov[y, xs[0]: xs[-1] + 1]
            filled += float(s.sum())
            span += len(s)
        if span:
            out.append(1.0 - filled / span)
    return float(np.mean(out)) if out else 0.0


def _limbs(sk, ratio: float = 0.2) -> tuple[float, float]:
    """(lean, bend) of the main limbs, in degrees.

    Main limbs are axes whose base is at least ratio of the trunk's radius at breast
    height, wherever they start; shed limbs do not count. Lean is the angle from
    vertical of the chord over the first half of each limb, so a limb that sags out
    and turns its tip up counts by its sag; an old open-grown oak's limbs spider out
    at 55-65 deg. Bend is how far that chord has dropped below the limb's direction
    where it leaves its parent (its first metre): near 0 for a stiff, straight limb,
    tens of degrees for one arching under its weight. Both are averaged weighted by
    base cross-section, so big limbs dominate, as they do to the eye.
    """
    r_min = ratio * sk.dbh / 2
    lean, bend, wts = [], [], []
    for c in np.flatnonzero(sk.order >= 1):
        a, b = sk.offsets[c], sk.offsets[c + 1]
        if b - a < 3 or sk.dead[a + 1] or sk.radius[a + 1] < r_min:
            continue
        s = sk.arc_length[a:b] - sk.arc_length[a]
        half = max(a + int(np.searchsorted(s, s[-1] / 2)), a + 1)
        first = max(a + int(np.searchsorted(s, min(1.0, s[-1] / 4))), a + 1)
        chord = sk.points[half] - sk.points[a]
        start = sk.points[first] - sk.points[a]
        n, m = np.linalg.norm(chord), np.linalg.norm(start)
        if n < 1e-6 or m < 1e-6:
            continue
        a_half = np.degrees(np.arccos(np.clip(chord[1] / n, -1.0, 1.0)))
        a_start = np.degrees(np.arccos(np.clip(start[1] / m, -1.0, 1.0)))
        lean.append(a_half)
        bend.append(a_half - a_start)
        wts.append(sk.radius[a + 1] ** 2)
    if not wts:
        return 0.0, 0.0
    return float(np.average(lean, weights=wts)), float(np.average(bend, weights=wts))


def _sticks(sk):
    """Median length of wood between visible forks: (inner, middle).

    A visible fork splits into two or more children that each carry 2+ tips. Inner
    sticks carry 30+ tips (scaffold wood), middle ones 5-29. A winter oak has long
    inner sticks and short outer ones; colonization alone gives roughly even spacing.
    """
    P = len(sk.points)
    par = np.full(P, -1)
    alias = np.zeros(P, bool)                    # first point of a lateral = its attach point
    for c in range(sk.curve_count):
        a, b = sk.offsets[c], sk.offsets[c + 1]
        par[a + 1:b] = np.arange(a, b - 1)
        if c > 0:
            alias[a] = True
            if b - a > 1:
                par[a + 1] = sk.parent_point[c]
    nkids = np.zeros(P, int)
    real = np.flatnonzero((par >= 0) & ~alias)
    np.add.at(nkids, par[real], 1)
    tc = ((nkids == 0) & ~alias).astype(float)
    for i in real[::-1]:                         # curves are parents-first: children come later
        tc[par[i]] += tc[i]
    seglen = np.zeros(P)
    seglen[real] = np.linalg.norm(sk.points[real] - sk.points[par[real]], axis=1)
    big = np.zeros(P, int)
    np.add.at(big, par[real], (tc[real] >= 2).astype(int))
    fork = big >= 2
    order = np.argsort(par[real], kind="stable")
    kids_sorted = real[order]
    starts = np.searchsorted(par[kids_sorted], np.arange(P))
    ends = np.searchsorted(par[kids_sorted], np.arange(P), side="right")

    inner, mid = [], []
    stack = [int(sk.offsets[0])]
    while stack:
        k = stack.pop()
        carried, length = tc[k], 0.0
        while not fork[k]:
            kids = kids_sorted[starts[k]:ends[k]]
            if len(kids) == 0:
                break
            k = int(kids[np.argmax(tc[kids])])
            length += seglen[k]
        if fork[k] and length > 0:
            (inner if carried >= 30 else mid if carried >= 5 else []).append(length)
        if fork[k]:
            for c in kids_sorted[starts[k]:ends[k]]:
                if tc[c] >= 2:
                    stack.append(int(c))
    med = lambda v: float(np.median(v)) if v else 0.0           # noqa: E731
    return med(inner), med(mid)


def _fork_gaps(sk, ratio: float = 0.25, inner_radius: float = 0.05):
    """Median wood length between forks judged by thickness: (inner, outer).

    A fork counts when its smaller side is at least `ratio` of the parent's radius, so
    the measure does not depend on how finely a model divides its twigs (unlike the
    tip-count sticks above). Inner wood starts at least `inner_radius` thick.
    """
    P = len(sk.points)
    par = np.full(P, -1)
    alias = np.zeros(P, bool)
    for c in range(sk.curve_count):
        a, b = sk.offsets[c], sk.offsets[c + 1]
        par[a + 1:b] = np.arange(a, b - 1)
        if c > 0:
            alias[a] = True
            if b - a > 1:
                par[a + 1] = sk.parent_point[c]
    real = np.flatnonzero((par >= 0) & ~alias)
    seg = np.zeros(P)
    seg[real] = np.linalg.norm(sk.points[real] - sk.points[par[real]], axis=1)
    kids: dict = {}
    for i in real:
        kids.setdefault(int(par[i]), []).append(int(i))
    r = sk.radius
    inner, outer = [], []
    stack = [int(sk.offsets[0])]
    while stack:
        k = stack.pop()
        r0, length = r[k], 0.0
        while True:
            ks = sorted(kids.get(k, []), key=lambda c: -r[c])
            if not ks or (len(ks) > 1 and r[ks[1]] >= ratio * r[k]):
                break
            k = ks[0]
            length += seg[k]
        if length > 0:
            (inner if r0 >= inner_radius else outer).append(length)
        ks = kids.get(k, [])
        if len(ks) > 1:
            stack.extend(c for c in ks if r[c] >= ratio * r[k])
    med = lambda v: float(np.median(v)) if v else 0.0           # noqa: E731
    return med(inner), med(outer)
