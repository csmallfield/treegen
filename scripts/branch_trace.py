"""Trace a bare tree's branches in a side-on image and measure them by rank.

    python scripts/branch_trace.py reference_local/birch_winter.jpg --crop-bottom 100 \
        --out reference_local/birch_trace
    python scripts/branch_trace.py out/render.png --out out/render_trace

The image is a tree against a white sky (a photo, or a render). Two layers:

1. **Structure:** wood darker than --threshold and at least 3 px wide (an opening
   with a disk of radius 1), plus the trunk's pale bark, connected to the trunk
   base. Its skeleton is traced into a hierarchy: the shortest path along the
   skeleton from the base to every pixel makes a tree; at each fork the widest
   child continues the axis (widths within 25% are a tie, broken by the most
   skeleton beyond), the others start new axes one rank down. Rank 0 is the trunk,
   rank 1 the major limbs, rank 2 and beyond the minor branches.
2. **Fine twigs:** the thinner wood darker than --fine-threshold left over, cut into
   segments at its junctions. Each segment's length and its angle from vertical
   (as a line: 0 hangs or stands straight, 90 lies level) are measured; long steep
   segments are the whips.

Measures are in units of the visible tree height H. Writes OUT.json and OUT.png
(the image with the trunk red, major limbs blue, minor branches green and fine
twigs orange), so the tracing can be checked by eye.
"""
from __future__ import annotations

import argparse
import json
import math
from collections import deque
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

RANK_NAMES = ["trunk", "major", "minor"]
RANK_COLOURS = [(220, 30, 30), (30, 90, 230), (20, 170, 60), (240, 150, 0)]
NB = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]


def _disk(r):
    y, x = np.mgrid[-r:r + 1, -r:r + 1]
    return x * x + y * y <= r * r


def _fill(mask, hole_px):
    holes = ndi.binary_fill_holes(mask) & ~mask
    lab, n = ndi.label(holes)
    if n:
        size = ndi.sum(holes, lab, np.arange(1, n + 1))
        mask = mask | np.isin(lab, np.flatnonzero(size <= hole_px) + 1)
    return mask


def load_image(path, crop_bottom=0):
    from PIL import Image
    im = np.asarray(Image.open(path).convert("L")).astype(float)
    return im[:-crop_bottom] if crop_bottom else im


def load_layers(im, threshold=170, fine_threshold=215, hole_px=80, trunk_threshold=240, trunk_px=4):
    """(structure mask, fine-twig mask, width image) of a grey image."""
    pale = _fill(im < trunk_threshold, hole_px)
    trunkish = ndi.binary_opening(pale, structure=_disk(trunk_px))  # wide wood, white bark too
    dark = ndi.binary_opening(im < threshold, structure=_disk(1))   # at least 3 px wide
    struct = _fill(dark | trunkish, hole_px)
    struct = ndi.binary_closing(struct, structure=np.ones((3, 3))) | struct
    lab, _ = ndi.label(struct, structure=np.ones((3, 3)))
    base_row = np.flatnonzero(struct.any(axis=1)).max()
    keep = set(lab[base_row][lab[base_row] > 0].tolist())
    struct = np.isin(lab, list(keep))
    width = 2.0 * ndi.distance_transform_edt(struct | (pale & ndi.binary_dilation(struct, iterations=2)))
    fine = (im < fine_threshold) & ~ndi.binary_dilation(struct, iterations=2)
    return struct, fine, width


def skeleton(mask):
    from skimage.morphology import skeletonize
    return skeletonize(mask)


def build_tree(sk, width):
    """Shortest-path tree over skeleton pixels from the trunk base:
    (ys, xs, parent, order, root), order breadth-first from the root."""
    ys, xs = np.nonzero(sk)
    index = -np.ones(sk.shape, np.int64)
    index[ys, xs] = np.arange(len(ys))
    low = ys.max()                                       # root: the widest of the lowest pixels
    cand = np.flatnonzero(ys >= low - 2)
    root = cand[np.argmax(width[ys[cand], xs[cand]])]
    parent = -np.ones(len(ys), np.int64)
    parent[root] = root
    order = []
    q = deque([root])
    H, W = sk.shape
    while q:
        i = q.popleft()
        order.append(i)
        y, x = ys[i], xs[i]
        for dy, dx in NB:
            yy, xx = y + dy, x + dx
            if 0 <= yy < H and 0 <= xx < W:
                j = index[yy, xx]
                if j >= 0 and parent[j] < 0:
                    parent[j] = i
                    q.append(j)
    return ys, xs, parent, np.array(order), root


def ranks(ys, xs, parent, order, root, width, min_axis_px):
    """Axis, rank and spur flag of every reached pixel, with each axis's parent axis."""
    n = len(ys)
    reached = parent >= 0
    step = np.where(reached, np.hypot(ys - ys[parent.clip(0)], xs - xs[parent.clip(0)]), 0.0)
    sub = step.copy()                                    # skeleton length beyond each pixel
    for i in order[::-1]:
        if i != root:
            sub[parent[i]] += sub[i]
    heavy = -np.ones(n, np.int64)                        # each pixel's heaviest child
    heavyw = np.zeros(n)
    kids = {}
    for i in order[1:]:
        p = parent[i]
        kids.setdefault(p, []).append(i)
        if sub[i] > heavyw[p]:
            heavyw[p], heavy[p] = sub[i], i
    look = 8

    def ahead(i):                                        # mean width along the next few pixels
        w, k = 0.0, 0
        while i >= 0 and k < look:
            w += width[ys[i], xs[i]]
            k += 1
            i = heavy[i]
        return w / max(k, 1)
    best = heavy.copy()
    for p, ks in kids.items():
        if len(ks) > 1:
            real = [c for c in ks if sub[c] >= max(min_axis_px, width[ys[p], xs[p]])]
            if len(real) > 1:
                # the widest child goes on; widths within 25% are a tie, broken by the length beyond
                aw = {c: ahead(c) for c in real}
                wmax = max(aw.values())
                best[p] = max((c for c in real if aw[c] >= 0.75 * wmax), key=lambda c: sub[c])
    axis = -np.ones(n, np.int64)
    rank = -np.ones(n, np.int64)
    spur = np.zeros(n, bool)                             # bud and skeleton spurs: off the axis's line
    axis[root], rank[root] = 0, 0
    n_axes = 1
    axis_parent = [-1]
    for i in order[1:]:
        p = parent[i]
        if best[p] == i:
            axis[i], rank[i], spur[i] = axis[p], rank[p], spur[p]
        elif sub[i] < max(min_axis_px, width[ys[p], xs[p]]):
            # shorter than min_axis_px or than its parent is wide: a bud, or a spur off wide wood
            axis[i], rank[i], spur[i] = axis[p], rank[p], True
        else:
            axis[i], rank[i] = n_axes, rank[p] + 1
            axis_parent.append(axis[p])
            n_axes += 1
    return axis, rank, sub, np.array(axis_parent), spur


def _angle_from_vertical(dy, dx):
    """Angle of an image direction from straight up, degrees (0 up, 90 level, 180 down)."""
    return math.degrees(math.atan2(abs(dx), -dy))


def measure(ys, xs, parent, order, root, width, axis, rank, axis_parent, H, base_row, trunk_x, spur):
    """Measures of every axis, lengths in units of the visible height H."""
    axes = {}
    for i in order:
        if axis[i] >= 0 and not spur[i]:
            axes.setdefault(axis[i], []).append(i)       # breadth-first: base to tip
    rec = []
    for a, pix in axes.items():
        pix = np.array(pix)
        py, px = ys[pix], xs[pix]
        length = float(np.hypot(np.diff(py), np.diff(px)).sum()) + 1.0
        k = min(max(4, int(0.02 * H)), len(pix) - 1)    # direction over the first and last 0.02 H
        if k < 2:
            continue
        a0 = _angle_from_vertical(py[k] - py[0], px[k] - px[0])
        a1 = _angle_from_vertical(py[-1] - py[-1 - k], px[-1] - px[-1 - k])
        chord = math.hypot(py[-1] - py[0], px[-1] - px[0]) + 1e-9
        s = max(3, int(0.01 * H))                        # turning between successive 0.01 H chords
        hy, hx = py[::s], px[::s]
        turn = 0.0
        if len(hy) >= 3:
            hd = np.arctan2(np.diff(hy), np.diff(hx))
            turn = float(np.degrees(np.abs((np.diff(hd) + np.pi) % (2 * np.pi) - np.pi)).mean())
        ang = None
        if a:                                            # angle to the parent axis at the fork
            q = parent[pix[0]]
            back = [q]
            for _ in range(k):
                q = parent[q]
                back.append(q)
                if q == root:
                    break
            pdy, pdx = ys[back[0]] - ys[back[-1]], xs[back[0]] - xs[back[-1]]
            cdy, cdx = py[k] - py[0], px[k] - px[0]
            c = (pdy * cdy + pdx * cdx) / (math.hypot(pdy, pdx) * math.hypot(cdy, cdx) + 1e-9)
            ang = math.degrees(math.acos(max(-1.0, min(1.0, c))))
        w0 = float(np.median(width[py[: max(3, k // 2)], px[: max(3, k // 2)]]))
        rec.append(dict(axis=int(a), rank=int(rank[pix[0]]), parent=int(axis_parent[a]), length=length / H,
                        chord=chord / H, tortuosity=length / chord, turn=turn, start_angle=a0,
                        end_angle=a1, branch_angle=ang, base_width=w0,
                        origin_height=float(base_row - py[0]) / H, origin_offset=float(px[0] - trunk_x) / H))
    return rec


def _q(v):
    v = np.asarray(v, float)
    return [round(float(x), 3) for x in np.percentile(v, [25, 50, 75])] if len(v) else None


def summarise(rec, trunk_width, min_len):
    """Statistics of the major limbs and minor branches at least min_len (in H) long."""
    out = {}
    for r, name in ((1, "major"), (2, "minor")):
        sel = [a for a in rec if min(a["rank"], 2) == r and a["length"] >= min_len]
        f = lambda k: [a[k] for a in sel if a[k] is not None]  # noqa: E731
        out[name] = {
            "count": len(sel),
            "total_length": round(float(sum(f("length"))), 3),
            "length_q": _q(f("length")),
            "base_width_rel_trunk_q": _q(np.array(f("base_width")) / trunk_width),
            "branch_angle_q": _q(f("branch_angle")),
            "start_angle_q": _q(f("start_angle")),
            "end_angle_q": _q(f("end_angle")),
            "tortuosity_q": _q(f("tortuosity")),
            "turn_deg_q": _q(f("turn")),
            "ending_down_share": round(sum(a["end_angle"] > 110 for a in sel) / max(len(sel), 1), 3),
        }
    return out


def fine_segments(fine, H, base_row, min_px=4):
    """Segments of the fine-twig skeleton between junctions: (length in H, angle from
    vertical as a line in degrees 0-90, height of the middle in H)."""
    sk = skeleton(fine)
    nbrs = ndi.convolve(sk.astype(int), np.ones((3, 3), int), mode="constant") - 1
    lab, n = ndi.label(sk & (nbrs <= 2), structure=np.ones((3, 3)))
    out = []
    for k, sl in enumerate(ndi.find_objects(lab), 1):
        yy, xx = np.nonzero(lab[sl] == k)
        if len(yy) < min_px:
            continue
        yy, xx = yy + sl[0].start, xx + sl[1].start
        _, v = np.linalg.eigh(np.cov(np.vstack([xx, yy]).astype(float)))
        dx, dy = v[:, 1]
        out.append((len(yy) * 1.08 / H, math.degrees(math.atan2(abs(dx), abs(dy))), float(base_row - yy.mean()) / H))
    return out, float(sk.sum()) / H, sk


def fine_summary(segs, fine_len, bands=10):
    if not segs:
        return {"length": round(fine_len, 3), "segments": 0}
    L, A, Hm = (np.array([s[i] for s in segs]) for i in range(3))
    band = np.clip((Hm * bands).astype(int), 0, bands - 1)
    steep, level = A < 30, A > 60
    return {
        "length": round(fine_len, 3),
        "segments": int(len(segs)),
        "segment_length_q": _q(L),
        "angle_from_vertical_q": _q(A),
        "length_share_steep": round(float(L[steep].sum() / L.sum()), 3),   # within 30 deg of vertical
        "length_share_level": round(float(L[level].sum() / L.sum()), 3),   # within 30 deg of level
        "whip_length": round(float(L[steep & (L > 0.02)].sum()), 3),       # long steep segments
        "length_by_height": [round(float(v), 3) for v in np.bincount(band, weights=L, minlength=bands)],
    }


def trunk_profile(ys, xs, width, t, base_row, H, bands=10):
    out = []
    for b in range(bands):
        m = t & (ys >= base_row - (b + 1) * H / bands) & (ys < base_row - b * H / bands)
        out.append(float(np.median(width[ys[m], xs[m]])) if m.any() else None)
    return out


def width_classes(ys, xs, width, tw, H):
    """Structure skeleton length in width classes relative to the trunk's base width."""
    w = width[ys, xs] / tw
    edges = [0.0, 0.15, 0.3, 0.6, 10.0]
    names = ["under 0.15", "0.15-0.3", "0.3-0.6", "over 0.6"]
    return {nm: round(float(((w >= lo) & (w < hi)).sum()) / H, 3) for nm, lo, hi in zip(names, edges, edges[1:])}


def length_by_height(ys, rank, base_row, H, bands=10):
    """Each rank's structure skeleton length in each tenth of the height (in H), base first."""
    out = {}
    for r, name in enumerate(RANK_NAMES):
        m = np.minimum(rank, 2) == r
        h = np.clip(((base_row - ys[m]) / H * bands).astype(int), 0, bands - 1)
        out[name] = [round(float(v), 3) for v in np.bincount(h, minlength=bands) / H]
    return out


def crown_width(wood, base_row, H, bands=10):
    """Width of the wood (2nd to 98th percentile across) in each tenth of the height, in H."""
    yy, xx = np.nonzero(wood)
    band = np.clip(((base_row - yy) / H * bands).astype(int), 0, bands - 1)
    out = []
    for b in range(bands):
        x = xx[band == b]
        out.append(round(float(np.percentile(x, 98) - np.percentile(x, 2)) / H, 3) if len(x) > 20 else None)
    return out


def trace_image(im, threshold=170, fine_threshold=215, min_axis=0.01, out=None, label=""):
    struct, fine, width = load_layers(im, threshold, fine_threshold)
    sk = skeleton(struct)
    ys, xs, parent, order, root = build_tree(sk, width)
    rows = np.flatnonzero((struct | fine).any(axis=1))
    top, base_row = int(rows.min()), int(rows.max())
    H = float(base_row - top)
    axis, rank, _, axis_parent, spur = ranks(ys, xs, parent, order, root, width, min_axis * H)
    trunk_x = float(xs[root])
    rec = measure(ys, xs, parent, order, root, width, axis, rank, axis_parent, H, base_row, trunk_x, spur)
    t = (axis == 0) & ~spur
    low = np.argsort(-ys[t])[: max(1, int(t.sum() * 0.1))]
    tw = float(np.median(width[ys[t][low], xs[t][low]]))
    segs, fine_len, fsk = fine_segments(fine, H, base_row)
    res = {
        "image": label, "height_px": H, "trunk_width_px": tw, "trunk_width_rel_h": round(tw / H, 4),
        "trunk_profile_rel_base": [None if v is None else round(v / tw, 3)
                                   for v in trunk_profile(ys, xs, width, t, base_row, H)],
        "trunk_reach": round(float(base_row - ys[t].min()) / H, 3),
        "trunk_lean": round(float(np.abs(xs[t] - trunk_x).max()) / H, 3),
        "structure_length": round(float(sk.sum()) / H, 3),
        "structure_length_by_width": width_classes(ys, xs, width, tw, H),
        "ranks": summarise(rec, tw, min_axis),
        "major_limbs": [{k: (round(v, 3) if isinstance(v, float) else v) for k, v in a.items()
                         if k in ("origin_height", "origin_offset", "length", "chord", "branch_angle",
                                  "start_angle", "end_angle", "tortuosity", "turn")}
                        for a in sorted(rec, key=lambda a: a["origin_height"])
                        if a["rank"] == 1 and a["length"] >= 0.05],
        "structure_by_height": length_by_height(ys[~spur], rank[~spur], base_row, H),
        "crown_width_by_height": crown_width(struct | fine, base_row, H),
        "fine": fine_summary(segs, fine_len),
    }
    if out:
        out = Path(out)
        out.parent.mkdir(parents=True, exist_ok=True)
        Path(str(out) + ".json").write_text(json.dumps(res, indent=1))
        draw(im, ys, xs, rank, struct | fine, fsk, str(out) + ".png")
    res["axes"] = rec
    return res


def draw(im, ys, xs, rank, wood, fsk, path):
    from PIL import Image
    rgb = np.repeat(np.clip(im, 0, 255)[..., None], 3, axis=2)
    rgb = 255 - (255 - rgb) * 0.3                        # the image faded behind the tracing
    rgb[fsk] = RANK_COLOURS[3]
    for r in range(3):
        m = np.minimum(rank, 2) == r
        yy, xx = ys[m], xs[m]
        for dy, dx in ((0, 0), (1, 0), (0, 1)) if r < 2 else ((0, 0),):
            rgb[np.clip(yy + dy, 0, im.shape[0] - 1), np.clip(xx + dx, 0, im.shape[1] - 1)] = RANK_COLOURS[r]
    Image.fromarray(rgb.astype(np.uint8)).save(path)


def snap_path(im, pts, corridor=10):
    """The darkest 8-connected path through im along the waypoints pts ([x, y], source
    pixels), kept within corridor pixels of the straight legs between them."""
    from skimage.graph import route_through_array
    out = []
    for (x0, y0), (x1, y1) in zip(pts, pts[1:]):
        xa, xb = sorted((x0, x1))
        ya, yb = sorted((y0, y1))
        ox, oy = max(xa - corridor, 0), max(ya - corridor, 0)
        sub = im[oy:yb + corridor + 1, ox:xb + corridor + 1]
        yy, xx = np.mgrid[0:sub.shape[0], 0:sub.shape[1]]
        # distance of each pixel from the leg, to keep the path in its corridor
        vx, vy = x1 - x0, y1 - y0
        L2 = max(vx * vx + vy * vy, 1)
        t = np.clip(((xx + ox - x0) * vx + (yy + oy - y0) * vy) / L2, 0, 1)
        d = np.hypot(xx + ox - (x0 + t * vx), yy + oy - (y0 + t * vy))
        cost = 1.0 + (sub / 255.0) ** 2 * 30.0 + np.where(d > corridor, 1e4, 0.0)
        path, _ = route_through_array(cost, (y0 - oy, x0 - ox), (y1 - oy, x1 - ox), fully_connected=True)
        seg = [(p[1] + ox, p[0] + oy) for p in path]
        out.extend(seg if not out else seg[1:])
    return np.array(out, float)


def line_measures(path, H, base_row, trunk_x):
    """Length, chord, angles and bending of a drawn line (base first), in H."""
    xs, ys = path[:, 0], path[:, 1]
    steps = np.hypot(np.diff(xs), np.diff(ys))
    length = float(steps.sum())
    cum = np.concatenate([[0.0], np.cumsum(steps)])
    k = np.searchsorted(cum, min(0.03 * H, length / 3))          # first and last 0.03 H
    k1 = np.searchsorted(cum, max(length - min(0.03 * H, length / 3), 0))
    a0 = _angle_from_vertical(ys[k] - ys[0], xs[k] - xs[0])
    a1 = _angle_from_vertical(ys[-1] - ys[k1], xs[-1] - xs[k1])
    chord = float(math.hypot(xs[-1] - xs[0], ys[-1] - ys[0])) + 1e-9
    # heading every 0.02 H of length; turning = mean absolute change between them
    s = np.arange(0, length, 0.02 * H)
    hx, hy = np.interp(s, cum, xs), np.interp(s, cum, ys)
    turn = 0.0
    if len(hx) >= 3:
        hd = np.arctan2(np.diff(hy), np.diff(hx))
        turn = float(np.degrees(np.abs((np.diff(hd) + np.pi) % (2 * np.pi) - np.pi)).mean())
    # turning up (toward vertical) and down along the limb, headings every 0.06 H (coarse,
    # so kinks do not count); an arch turns one way, an S-curve both
    up = down = 0.0
    s3 = np.arange(0, length, 0.06 * H)
    if len(s3) >= 3:
        gx, gy = np.interp(s3, cum, xs), np.interp(s3, cum, ys)
        av = np.degrees(np.arctan2(np.abs(np.diff(gx)), -np.diff(gy)))
        da = np.diff(av)
        up, down = float(-da[da < 0].sum()), float(da[da > 0].sum())
    peak = float(cum[int(np.argmin(ys))] / max(length, 1e-9))
    # kinks: heading change between successive 0.01 H chords (high frequency: an arch
    # turns a few degrees a chord); the median, the 90th percentile and the share over 15
    kinks = np.zeros(0)
    s1 = np.arange(0, length, 0.01 * H)
    if len(s1) >= 3:
        kx, ky = np.interp(s1, cum, xs), np.interp(s1, cum, ys)
        hd1 = np.arctan2(np.diff(ky), np.diff(kx))
        kinks = np.degrees(np.abs((np.diff(hd1) + np.pi) % (2 * np.pi) - np.pi))
    # the highest point above the base, and the tip's height against the base
    return {
        "kink_med": round(float(np.median(kinks)), 1) if len(kinks) else None,
        "kink_p90": round(float(np.percentile(kinks, 90)), 1) if len(kinks) else None,
        "kink_share": round(float((kinks > 15).mean()), 3) if len(kinks) else None,
        "turn_up": round(up, 1), "turn_down": round(down, 1), "peak_at": round(peak, 2),
        "drop_after_peak": round(float(ys[-1] - ys.min()) / H, 3),
        "origin_height": round(float(base_row - ys[0]) / H, 3),
        "length": round(length / H, 3), "chord": round(chord / H, 3),
        "reach": round(float(abs(xs[-1] - trunk_x)) / H, 3),
        "max_reach": round(float(np.abs(xs - trunk_x).max()) / H, 3),
        "rise": round(float(ys[0] - ys.min()) / H, 3), "tip_rise": round(float(ys[0] - ys[-1]) / H, 3),
        "start_angle": round(a0, 1), "end_angle": round(a1, 1),
        "tortuosity": round(length / chord, 3), "turn_per_0.02H": round(turn, 1),
    }


def trace_limbs(im, spec, H, base_row, pale):
    """Measure the hand-drawn trunk and major limbs of spec (see reference_local/*_limbs.json)."""
    # the trunk row by row: the middle of the run of pale (filled) wood nearest the
    # waypoints' line (a darkest path would hop between bark marks on a white trunk);
    # where a limb joins and the run widens, or the bark is lost, the waypoints' line
    wp = np.array(spec["trunk"], float)
    wp = wp[np.argsort(-wp[:, 1])]
    ys_t = np.arange(int(wp[0, 1]), int(wp[-1, 1]) - 1, -1)
    guide = np.interp(-ys_t, -wp[:, 1], wp[:, 0])
    snapped = bool(spec.get("trunk_snap"))
    if snapped:                                   # a dark trunk in a dense crown (the oak): the darkest
        sp = snap_path(im, wp.astype(int).tolist())   # path, as for the limbs, row by row
        rows_sp, inv = np.unique(sp[:, 1].astype(int), return_inverse=True)
        x_sp = np.bincount(inv, sp[:, 0]) / np.bincount(inv)
        guide = np.interp(-ys_t, -rows_sp[::-1].astype(float), x_sp[::-1])
    runs = []
    for y, g in zip(ys_t, guide):
        row = pale[y]
        x = int(round(g))
        lo, hi = max(x - 15, 0), min(x + 16, len(row))
        hit = np.flatnonzero(row[lo:hi])
        if not len(hit):
            runs.append((g, 0))
            continue
        x = lo + hit[np.argmin(np.abs(lo + hit - g))]
        l, r = x, x
        while l > 0 and row[l - 1]:
            l -= 1
        while r < len(row) - 1 and row[r + 1]:
            r += 1
        runs.append(((l + r) / 2.0, r - l + 1))
    runs = np.array(runs, float)
    med = np.median(runs[runs[:, 1] > 0, 1][: max(1, int(0.05 * H))])
    ok = (runs[:, 1] > 0) & (runs[:, 1] <= 1.6 * med)
    cx = guide if snapped else np.where(ok, runs[:, 0], guide)
    cx = ndi.median_filter(cx, size=max(5, int(0.02 * H) | 1), mode="nearest")
    trunk = np.column_stack([cx, ys_t])
    widths = np.column_stack([base_row - ys_t[runs[:, 1] > 0], runs[runs[:, 1] > 0, 1]])
    trunk_x = float(trunk[0, 0])
    widths = np.array(widths, float)
    base_w = float(np.median(widths[widths[:, 0] < 0.05 * H, 1])) if len(widths) else 0.0
    prof = []
    for b in range(10):                                           # 10th percentile: limbs and twigs widen the run
        m = (widths[:, 0] >= b * H / 10) & (widths[:, 0] < (b + 1) * H / 10)
        prof.append(round(float(np.percentile(widths[m, 1], 10)) / base_w, 3) if m.any() else None)
    limbs = {}
    paths = {"trunk": trunk}
    dark_w = 2.0 * ndi.distance_transform_edt(_fill(im < 200, 20))
    for name, pts in spec["limbs"].items():
        p = snap_path(im, pts)
        paths[name] = p
        rec = line_measures(p, H, base_row, trunk_x)
        rec["side"] = "right" if p[-1, 0] > trunk_x else "left"
        # width 0.02-0.04 H out from the trunk (past the junction's swelling), against the
        # trunk's width where the limb leaves it
        cum = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(p[:, 0]), np.diff(p[:, 1])))])
        m = (cum >= 0.02 * H) & (cum <= 0.04 * H)
        if m.any():
            wl = float(np.median(dark_w[p[m, 1].astype(int), p[m, 0].astype(int)]))
            yh = base_row - p[0, 1]
            near = np.abs(widths[:, 0] - yh) < 0.03 * H
            wt = float(np.percentile(widths[near, 1], 10)) if near.any() else base_w
            rec["width_rel_trunk"] = round(wl / wt, 3)
        limbs[name] = rec
    # limbs leaving a drawn limb (an oak's codominant stem): drawn and measured apart,
    # so the trunk-limb measures stay comparable with the model's limbs off the trunk
    subs = {}
    for name, s in spec.get("sublimbs", {}).items():
        p = snap_path(im, s["points"])
        paths["sub:" + name] = p
        rec = line_measures(p, H, base_row, trunk_x)
        rec["from"] = s["from"]
        rec["side"] = "right" if p[-1, 0] > trunk_x else "left"
        subs[name] = rec
    tl = line_measures(trunk, H, base_row, trunk_x)
    L = [r["length"] for r in limbs.values()]
    out = {
        "trunk": {"base_width_rel_h": round(base_w / H, 4), "width_profile_rel_base": prof,
                  "lean": round(float(np.abs(trunk[:, 0] - trunk_x).max()) / H, 3),
                  "turn_per_0.02H": tl["turn_per_0.02H"]},
        "limb_count": len(limbs),
        "limb_origin_heights": sorted(r["origin_height"] for r in limbs.values()),
        "low_limb_length_max": round(max([r["length"] for r in limbs.values() if r["origin_height"] < 0.15] or [0.0]), 3),
        "limb_length_q": _q(L),
        "limb_reach_q": _q([r["max_reach"] for r in limbs.values()]),
        "limb_start_angle_q": _q([r["start_angle"] for r in limbs.values()]),
        "limb_end_angle_q": _q([r["end_angle"] for r in limbs.values()]),
        "limb_tortuosity_q": _q([r["tortuosity"] for r in limbs.values()]),
        "limb_turn_q": _q([r["turn_per_0.02H"] for r in limbs.values()]),
        "limb_kink_med_q": _q([r["kink_med"] for r in limbs.values() if r["kink_med"] is not None]),
        "limb_kink_p90_q": _q([r["kink_p90"] for r in limbs.values() if r["kink_p90"] is not None]),
        "limb_kink_share_q": _q([r["kink_share"] for r in limbs.values() if r["kink_share"] is not None]),
        "limb_turn_up_q": _q([r["turn_up"] for r in limbs.values()]),
        "limb_turn_down_q": _q([r["turn_down"] for r in limbs.values()]),
        "limb_s_share": round(float(np.mean([min(r["turn_up"], r["turn_down"]) > 25 for r in limbs.values()])), 2),
        "limb_drop_after_peak_q": _q([r["drop_after_peak"] for r in limbs.values()]),
        "limb_width_rel_trunk_q": _q([r["width_rel_trunk"] for r in limbs.values() if "width_rel_trunk" in r]),
        **_split_angles(list(limbs.values())),
        "limbs": limbs,
    }
    if subs:
        out["sublimb_count"] = len(subs)
        out["sublimb_length_q"] = _q([r["length"] for r in subs.values()])
        out["sublimb_reach_q"] = _q([r["max_reach"] for r in subs.values()])
        out["sublimb_start_angle_q"] = _q([r["start_angle"] for r in subs.values()])
        out["sublimb_end_angle_q"] = _q([r["end_angle"] for r in subs.values()])
        out["sublimbs"] = subs
    return out, paths


def _split_angles(limbs):
    """Median start angle of the lower and upper half of the limbs, by origin height."""
    if len(limbs) < 2:
        return {}
    ls = sorted(limbs, key=lambda r: r["origin_height"])
    h = len(ls) // 2
    return {"limb_start_angle_lower": round(float(np.median([r["start_angle"] for r in ls[:h]])), 1),
            "limb_start_angle_upper": round(float(np.median([r["start_angle"] for r in ls[h:]])), 1),
            "limb_length_lower": round(float(np.median([r["length"] for r in ls[:h]])), 3),
            "limb_length_upper": round(float(np.median([r["length"] for r in ls[h:]])), 3),
            "limb_reach_lower": round(float(np.median([r["max_reach"] for r in ls[:h]])), 3),
            "limb_reach_upper": round(float(np.median([r["max_reach"] for r in ls[h:]])), 3),
            "limb_rise_upper": round(float(np.median([r["rise"] for r in ls[h:]])), 3)}


def draw_limbs(im, paths, path):
    from PIL import Image, ImageDraw
    rgb = np.repeat(np.clip(im, 0, 255)[..., None], 3, axis=2)
    img = Image.fromarray((255 - (255 - rgb) * 0.45).astype(np.uint8))
    d = ImageDraw.Draw(img)
    for name, p in paths.items():
        sub = name.startswith("sub:")
        col = RANK_COLOURS[0] if name == "trunk" else RANK_COLOURS[2] if sub else RANK_COLOURS[1]
        d.line([tuple(q) for q in p], fill=col, width=3)
        if name != "trunk":
            d.text((p[-1, 0] + 3, p[-1, 1] - 5), name[4:] if sub else name, fill=(0, 0, 0))
    img.save(path)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("image")
    ap.add_argument("--out", required=True, help="OUT.json and OUT.png")
    ap.add_argument("--crop-bottom", type=int, default=0)
    ap.add_argument("--threshold", type=float, default=170, help="structure: wood darker than this")
    ap.add_argument("--fine-threshold", type=float, default=215, help="fine twigs: wood darker than this")
    ap.add_argument("--min-axis", type=float, default=0.01, help="shortest side branch kept as an axis, in H")
    ap.add_argument("--limbs", help="hand-placed trunk and major limb waypoints (JSON), measured as drawn")
    a = ap.parse_args()
    im = load_image(a.image, a.crop_bottom)
    res = trace_image(im, a.threshold, a.fine_threshold, a.min_axis, a.out, label=a.image)
    if a.limbs:
        pale = _fill(im < 240, 80)
        base_row = int(np.flatnonzero(pale.any(axis=1)).max())
        drawn, paths = trace_limbs(im, json.loads(Path(a.limbs).read_text()), res["height_px"], base_row, pale)
        res["drawn"] = drawn
        Path(a.out + ".json").write_text(json.dumps({k: v for k, v in res.items() if k != "axes"}, indent=1))
        draw_limbs(im, paths, a.out + "_limbs.png")
    print(json.dumps({k: v for k, v in res.items() if k != "axes"}, indent=1))


if __name__ == "__main__":
    main()
