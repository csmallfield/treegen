"""Measure grown trees the way scripts/branch_trace.py measures the reference photo.

    python scripts/branch_compare.py --species species/betula_buds.toml --scene cohort \
        --seeds 42,3,17 --age 90 --out out/compare/birch --photo reference_local/birch_trace.json
    python scripts/branch_compare.py ... --var "buds.tropism=0.15"

Each tree is rendered side on like the photo: black wood on white, every segment
drawn at its real diameter at the photo's scale (tree height = the photo's height in
pixels), anti-aliased, so a twig thinner than a pixel is a faint line as in a photo.
The render goes through the same automatic layers as the photo (structure ranks,
fine-twig segments). The trunk and major limbs come from the model itself: the stem
as the eye follows it (treegen.metrics.stem_path) and the branches leaving it, at
least 0.05 of the height long, projected to the side view and measured with the
same line measures as the photo's hand-drawn limbs. Since the photo's limbs were
drawn by hand (the most visible ones), each tree's limb measures use its longest
limbs, as many as the photo has; the limb count is of all of them.

Prints the photo's value and each variant's mean (and range over seeds) for each
measure, and writes OUT/<variant>_s<seed>.png (render with the tracing) and
OUT/compare.json.
"""
from __future__ import annotations

import argparse
import os
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
from branch_trace import _q, _split_angles, line_measures, snap_path, trace_image  # noqa: E402


def render_photo_like(sk, height_px, width_px, view="side", ss=3):
    """(grey image, metres per pixel, base row, trunk x) of a skeleton drawn side on."""
    from PIL import Image, ImageDraw
    from treegen.metrics import _point_parents
    par, real = _point_parents(sk)
    pts = sk.points
    live = ~sk.dead
    hx = pts[:, 0] if view == "side" else pts[:, 2]
    top = float(pts[live, 1].max())
    mpp = top / (height_px - 1)
    margin = 10
    W, Hh = width_px * ss, (height_px + 2 * margin) * ss
    img = Image.new("L", (W, Hh), 255)
    d = ImageDraw.Draw(img)

    def px(i):
        return ((hx[i] / mpp + width_px / 2) * ss, (height_px + margin - pts[i, 1] / mpp) * ss)
    # thick first so thin wood draws over it the same either way
    order = real[np.argsort(-sk.radius[real])]
    for i in order:
        p = par[i]
        if p < 0 or not (live[i] and live[p]):
            continue
        w = 2.0 * float(sk.radius[i]) / mpp                     # diameter in output pixels
        if w >= 1.0:
            d.line([px(p), px(i)], fill=0, width=max(1, int(round(w * ss))))
        else:                                                    # sub-pixel: a one-pixel line, paler
            d.line([px(p), px(i)], fill=int(255 * (1 - max(w, 0.25))), width=ss)
    im = img.resize((width_px, height_px + 2 * margin), Image.LANCZOS)
    return np.asarray(im).astype(float), mpp, height_px + margin, width_px / 2


def model_limbs(sk, mpp, base_row, trunk_x, H, min_len=0.05, view="side", min_px=1.5, im=None):
    """The stem as the eye follows it and the live branches leaving it, as pixel lines."""
    from treegen.metrics import stem_path
    path, _, kids = stem_path(sk)
    on_stem = set(int(i) for i in path)
    hx = sk.points[:, 0] if view == "side" else sk.points[:, 2]
    r = sk.radius

    def to_px(idx):
        return np.column_stack([hx[idx] / mpp + trunk_x, base_row - sk.points[idx, 1] / mpp])
    limbs = []
    for k in path:
        for c in kids.get(int(k), []):
            if c in on_stem:
                continue
            line = [int(k), c]                                   # follow the thickest child out
            while line[-1] in kids:
                nxt = max(kids[line[-1]], key=lambda j: r[j])
                if 2 * r[nxt] / mpp < min_px:          # as far as the wood is visible, as the
                    break                               # photo's limbs were drawn
                line.append(nxt)
            if len(line) < 3:
                continue
            p = to_px(np.array(line))
            rec = line_measures(p, H, base_row, trunk_x)
            if rec["length"] >= min_len and im is not None:
                # kinks as the photo's were measured: waypoints every 0.04 H along the limb
                # (the photo's hand-placed spacing), snapped through the render as a pixel path
                cum = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(p[:, 0]), np.diff(p[:, 1])))])
                sw = np.unique(np.append(np.arange(0, cum[-1], 0.04 * H), cum[-1]))
                wp = np.column_stack([np.interp(sw, cum, p[:, 0]), np.interp(sw, cum, p[:, 1])])
                wp = np.clip(np.round(wp), 0, [im.shape[1] - 1, im.shape[0] - 1]).astype(int)
                wp = wp[np.r_[True, np.any(np.diff(wp, axis=0) != 0, axis=1)]]
                if len(wp) >= 2:
                    snapped = line_measures(snap_path(im, [tuple(x) for x in wp]), H, base_row, trunk_x)
                    for kk in ("kink_med", "kink_p90", "kink_share"):
                        rec[kk] = snapped[kk]
            if rec["length"] >= min_len:
                # width 0.02-0.04 H out, against the stem's width where the limb leaves it
                cum = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(p[:, 0]), np.diff(p[:, 1])))])
                m = (cum >= 0.02 * H) & (cum <= 0.04 * H)
                if m.any():
                    rec["width_rel_trunk"] = round(float(np.median(r[np.array(line)[m]])) / float(r[k]), 3)
                limbs.append(rec)
    stem = to_px(path)
    return stem, limbs, path


def measure_tree(sk, H_px, W_px, out_png=None, label="", n_limbs=None):
    im, mpp, base_row, trunk_x = render_photo_like(sk, H_px, W_px)
    res = trace_image(im, out=out_png, label=label)
    if out_png:
        from PIL import Image
        Image.fromarray(im.astype(np.uint8)).save(str(out_png) + "_render.png")
    H = res["height_px"]
    stem, limbs, path = model_limbs(sk, mpp, base_row, trunk_x, H, im=im)
    n_all = len(limbs)
    every = [{k: l[k] for k in ("origin_height", "length", "max_reach")} for l in limbs]
    if n_limbs:                                  # the photo's limbs were drawn: the most visible,
        limbs = sorted(limbs, key=lambda l: -l["length"])[:n_limbs]   # so compare the longest
    r = sk.radius[path]
    yh = sk.points[path, 1] / sk.points[path, 1].max()
    base = float(np.median(r[(yh > 0.03) & (yh < 0.08)])) if np.any((yh > 0.03) & (yh < 0.08)) else float(r[0])
    prof = []
    for b in range(10):
        m = (yh >= b / 10) & (yh < (b + 1) / 10)
        prof.append(round(float(np.median(r[m])) / base, 3) if m.any() else None)
    tl = line_measures(stem, H, base_row, trunk_x)
    res["drawn"] = {
        "trunk": {"base_width_rel_h": round(2 * base / mpp / H, 4), "width_profile_rel_base": prof,
                  "lean": round(float(np.abs(stem[:, 0] - trunk_x).max()) / H, 3),
                  "turn_per_0.02H": tl["turn_per_0.02H"]},
        "limb_count": n_all,
        "limb_origin_heights": sorted(l["origin_height"] for l in limbs),
        "limb_length_q": _q([l["length"] for l in limbs]),
        "limb_reach_q": _q([l["max_reach"] for l in limbs]),
        "limb_start_angle_q": _q([l["start_angle"] for l in limbs]),
        "limb_end_angle_q": _q([l["end_angle"] for l in limbs]),
        "limb_tortuosity_q": _q([l["tortuosity"] for l in limbs]),
        "limb_turn_q": _q([l["turn_per_0.02H"] for l in limbs]),
        "limb_kink_med_q": _q([l["kink_med"] for l in limbs if l["kink_med"] is not None]),
        "limb_kink_p90_q": _q([l["kink_p90"] for l in limbs if l["kink_p90"] is not None]),
        "limb_kink_share_q": _q([l["kink_share"] for l in limbs if l["kink_share"] is not None]),
        "limb_turn_up_q": _q([l["turn_up"] for l in limbs]),
        "limb_turn_down_q": _q([l["turn_down"] for l in limbs]),
        "limb_s_share": round(float(np.mean([min(l["turn_up"], l["turn_down"]) > 25 for l in limbs])), 2) if limbs else None,
        "limb_drop_after_peak_q": _q([l["drop_after_peak"] for l in limbs]),
        "limb_width_rel_trunk_q": _q([l["width_rel_trunk"] for l in limbs if "width_rel_trunk" in l]),
        **_split_angles(limbs),
        "limbs_all": every,
        "low_limb_length_max": _low_max(every),
    }
    return res


def _low_max(limbs, below=0.15):
    """The longest limb leaving the trunk below 0.15 h (0 if none): the photo's low limbs are short."""
    return round(max([l["length"] for l in limbs if l["origin_height"] < below] or [0.0]), 3)


# the measures compared, as (label, getter); a getter returns a number or None
def _get(d, *keys):
    for k in keys:
        if d is None:
            return None
        d = d[k] if isinstance(k, int) else d.get(k)
    return d


MEASURES = [
    ("trunk width / height", lambda r: _get(r, "drawn", "trunk", "base_width_rel_h")),
    ("trunk width at 0.5 h / base", lambda r: _get(r, "drawn", "trunk", "width_profile_rel_base", 5)),
    ("trunk width at 0.7 h / base", lambda r: _get(r, "drawn", "trunk", "width_profile_rel_base", 7)),
    ("trunk turning (deg per 0.02 h)", lambda r: _get(r, "drawn", "trunk", "turn_per_0.02H")),
    ("major limbs (count)", lambda r: _get(r, "drawn", "limb_count")),
    ("lowest major limb (h)", lambda r: (_get(r, "drawn", "limb_origin_heights") or [None])[0]),
    ("longest limb below 0.15 h (h)", lambda r: _get(r, "drawn", "low_limb_length_max")),
    ("major limb length, median (h)", lambda r: _get(r, "drawn", "limb_length_q", 1)),
    ("major limb length, upper quartile (h)", lambda r: _get(r, "drawn", "limb_length_q", 2)),
    ("major limb reach, median (h)", lambda r: _get(r, "drawn", "limb_reach_q", 1)),
    ("major limb start angle, median (deg)", lambda r: _get(r, "drawn", "limb_start_angle_q", 1)),
    ("lower limbs' start angle, median (deg)", lambda r: _get(r, "drawn", "limb_start_angle_lower")),
    ("upper limbs' start angle, median (deg)", lambda r: _get(r, "drawn", "limb_start_angle_upper")),
    ("lower limbs' length, median (h)", lambda r: _get(r, "drawn", "limb_length_lower")),
    ("upper limbs' length, median (h)", lambda r: _get(r, "drawn", "limb_length_upper")),
    ("lower limbs' reach, median (h)", lambda r: _get(r, "drawn", "limb_reach_lower")),
    ("upper limbs' reach, median (h)", lambda r: _get(r, "drawn", "limb_reach_upper")),
    ("upper limbs' rise, median (h)", lambda r: _get(r, "drawn", "limb_rise_upper")),
    ("crown width at 0.3-0.4 h (h)", lambda r: _get(r, "crown_width_by_height", 3)),
    ("crown width at 0.5-0.6 h (h)", lambda r: _get(r, "crown_width_by_height", 5)),
    ("crown width at 0.7-0.8 h (h)", lambda r: _get(r, "crown_width_by_height", 7)),
    ("crown width at 0.9-1.0 h (h)", lambda r: _get(r, "crown_width_by_height", 9)),
    ("major limb end angle, median (deg)", lambda r: _get(r, "drawn", "limb_end_angle_q", 1)),
    ("major limb width / trunk width, median", lambda r: _get(r, "drawn", "limb_width_rel_trunk_q", 1)),
    ("major limb tortuosity, median", lambda r: _get(r, "drawn", "limb_tortuosity_q", 1)),
    ("limb kink per 0.01 h, median (deg)", lambda r: _get(r, "drawn", "limb_kink_med_q", 1)),
    ("limb kink per 0.01 h, 90th pct (deg)", lambda r: _get(r, "drawn", "limb_kink_p90_q", 1)),
    ("limb kinks over 15 deg (share)", lambda r: _get(r, "drawn", "limb_kink_share_q", 1)),
    ("major limb turning up, median (deg)", lambda r: _get(r, "drawn", "limb_turn_up_q", 1)),
    ("major limb turning down, median (deg)", lambda r: _get(r, "drawn", "limb_turn_down_q", 1)),
    ("share of limbs turning both ways (S)", lambda r: _get(r, "drawn", "limb_s_share")),
    ("major limb drop below its peak, median (h)", lambda r: _get(r, "drawn", "limb_drop_after_peak_q", 1)),
    ("major limb turning, median (deg per 0.02 h)", lambda r: _get(r, "drawn", "limb_turn_q", 1)),
    ("structure skeleton length (h)", lambda r: _get(r, "structure_length")),
    ("structure, minor branches (count)", lambda r: _get(r, "ranks", "minor", "count")),
    ("minor branch length, median (h)", lambda r: _get(r, "ranks", "minor", "length_q", 1)),
    ("minor branch end angle, median (deg)", lambda r: _get(r, "ranks", "minor", "end_angle_q", 1)),
    ("fine twig length (h)", lambda r: _get(r, "fine", "length")),
    ("fine twig segments (count)", lambda r: _get(r, "fine", "segments")),
    ("fine segment angle from vertical, median", lambda r: _get(r, "fine", "angle_from_vertical_q", 1)),
    ("fine twig share within 30 deg of vertical", lambda r: _get(r, "fine", "length_share_steep")),
    ("fine twig share within 30 deg of level", lambda r: _get(r, "fine", "length_share_level")),
    ("whips: long steep fine segments (h)", lambda r: _get(r, "fine", "whip_length")),
]


# the score: each measure's error against the photo over a scale, averaged (a guide only;
# the photo's limb count is a lower bound and its fine-twig length is blurred)
SCORE = [
    ("major limb start angle, median (deg)", "abs", 20.0),
    ("major limb end angle, median (deg)", "abs", 20.0),
    ("lower limbs' start angle, median (deg)", "abs", 20.0),
    ("upper limbs' start angle, median (deg)", "abs", 20.0),
    ("trunk width / height", "log", 0.4),
    ("major limb reach, median (h)", "log", 0.5),
    ("major limb length, median (h)", "log", 0.5),
    ("major limb width / trunk width, median", "log", 0.5),
    ("major limb tortuosity, median", "abs", 0.2),
    ("limb kink per 0.01 h, median (deg)", "abs", 4.0),
    ("limb kink per 0.01 h, 90th pct (deg)", "abs", 8.0),
    ("limb kinks over 15 deg (share)", "abs", 0.1),
    ("major limb turning up, median (deg)", "abs", 30.0),
    ("major limb turning down, median (deg)", "abs", 30.0),
    ("share of limbs turning both ways (S)", "abs", 0.3),
    ("major limb drop below its peak, median (h)", "abs", 0.03),
    ("major limbs (count)", "log", 0.7),
    ("trunk width at 0.7 h / base", "abs", 0.2),
    ("crown width at 0.3-0.4 h (h)", "abs", 0.06),
    ("crown width at 0.5-0.6 h (h)", "abs", 0.06),
    ("crown width at 0.7-0.8 h (h)", "abs", 0.06),
    ("crown width at 0.9-1.0 h (h)", "abs", 0.06),
    ("fine twig share within 30 deg of vertical", "abs", 0.15),
    ("fine twig share within 30 deg of level", "abs", 0.15),
    ("fine twig length (h)", "log", 1.0),
]


def score(photo, runs):
    get = dict(MEASURES)
    errs = []
    for name, kind, scale in SCORE:
        pv = get[name](photo)
        vals = [get[name](r) for r in runs]
        vals = [v for v in vals if v is not None]
        if pv is None or not vals:
            continue
        m = float(np.mean(vals))
        e = abs(m - pv) if kind == "abs" else abs(np.log(max(m, 1e-6) / max(pv, 1e-6)))
        errs.append(e / scale)
    return float(np.mean(errs)) if errs else float("nan")


def _one(job):
    species, v, scene, seed, age, H_px, W_px, out, n_limbs = job
    from treegen.study import load_params, load_scene_named, label as vlabel, tag
    from treegen.core.buds import grow_buds
    from treegen.pipeline import assemble_skeleton
    from treegen.metrics import tree_metrics
    p = load_params(species, v)
    g = grow_buds(p, load_scene_named(scene), seed, age)
    sk = assemble_skeleton(g, p, seed)
    res = measure_tree(sk, H_px, W_px, Path(out) / f"{tag(v)}_s{seed}", label=f"{vlabel(v)} s{seed}",
                       n_limbs=n_limbs)
    res.pop("axes", None)
    m = tree_metrics(sk)
    res["size"] = {"height_m": float(m["height"]), "dbh_m": float(m["dbh"]), "live": int(g.stats["alive"])}
    return vlabel(v), seed, res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--species", default=str(ROOT / "species" / "betula_buds.toml"))
    ap.add_argument("--scene", default="cohort")
    ap.add_argument("--seeds", default="42,3,17")
    ap.add_argument("--age", type=float, default=90)
    ap.add_argument("--var", action="append", default=[])
    ap.add_argument("--no-base", action="store_true")
    ap.add_argument("--photo", default=str(ROOT / "reference_local" / "birch_trace.json"))
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    a = ap.parse_args()
    photo = json.loads(Path(a.photo).read_text())
    H_px = int(photo["height_px"])
    W_px = 835                                    # the birch photo's width; a wider photo sets its own
    try:
        from PIL import Image
        W_px = max(W_px, Image.open(photo["image"]).size[0])
    except (KeyError, OSError):
        pass
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    variants = ([None] if not a.no_base else []) + a.var
    seeds = [int(x) for x in a.seeds.split(",")]
    n_limbs = (photo.get("drawn") or {}).get("limb_count")
    jobs = [(a.species, v, a.scene, sd, a.age, H_px, W_px, str(out), n_limbs) for v in variants for sd in seeds]
    from concurrent.futures import ProcessPoolExecutor
    from treegen.study import label as vlabel
    results = {vlabel(v): [] for v in variants}
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        for name, seed, res in ex.map(_one, jobs):
            results[name].append(res)
    names = list(results)
    w = max(len(m[0]) for m in MEASURES) + 2
    head = "".ljust(w) + "photo".rjust(9) + "".join(f"{('v%d' % i):>18}" for i in range(len(names)))
    lines = [f"v{i}: {n}" for i, n in enumerate(names)]
    lines += ["", head]
    for lab, get in MEASURES:
        row = lab.ljust(w) + (f"{get(photo):9.3g}" if get(photo) is not None else "        -")
        for n in names:
            vals = [get(r) for r in results[n]]
            vals = [x for x in vals if x is not None]
            if vals:
                m, h = float(np.mean(vals)), (max(vals) - min(vals)) / 2
                row += f"{m:>11.3g} +-{h:<5.2g}"
            else:
                row += "-".rjust(18)
        lines.append(row)
    for lab, get in (("height (m)", lambda r: r["size"]["height_m"]), ("DBH (m)", lambda r: r["size"]["dbh_m"]),
                     ("live nodes", lambda r: r["size"]["live"])):
        row = lab.ljust(w) + "        -"
        for n in names:
            vals = [get(r) for r in results[n]]
            row += f"{np.mean(vals):>11.3g} +-{(max(vals) - min(vals)) / 2:<5.2g}"
        lines.append(row)
    lines.append("score (lower is closer)".ljust(w) + "        0" +
                 "".join(f"{score(photo, results[n]):>11.3g}       " for n in names))
    text = "\n".join(lines)
    print(text)
    (out / "compare.txt").write_text(text)
    (out / "compare.json").write_text(json.dumps(results, indent=1))


if __name__ == "__main__":
    main()
