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
same line measures as the photo's hand-drawn limbs.

Prints the photo's value and each variant's mean (and range over seeds) for each
measure, and writes OUT/<variant>_s<seed>.png (render with the tracing) and
OUT/compare.json.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
from branch_trace import _q, line_measures, trace_image  # noqa: E402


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


def model_limbs(sk, mpp, base_row, trunk_x, H, min_len=0.05, view="side"):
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
                line.append(max(kids[line[-1]], key=lambda j: r[j]))
            p = to_px(np.array(line))
            rec = line_measures(p, H, base_row, trunk_x)
            if rec["length"] >= min_len:
                # width 0.02-0.04 H out, against the stem's width where the limb leaves it
                cum = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(p[:, 0]), np.diff(p[:, 1])))])
                m = (cum >= 0.02 * H) & (cum <= 0.04 * H)
                if m.any():
                    rec["width_rel_trunk"] = round(float(np.median(r[np.array(line)[m]])) / float(r[k]), 3)
                limbs.append(rec)
    stem = to_px(path)
    return stem, limbs, path


def measure_tree(sk, H_px, W_px, out_png=None, label=""):
    im, mpp, base_row, trunk_x = render_photo_like(sk, H_px, W_px)
    res = trace_image(im, out=out_png, label=label)
    H = res["height_px"]
    stem, limbs, path = model_limbs(sk, mpp, base_row, trunk_x, H)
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
        "limb_count": len(limbs),
        "limb_origin_heights": sorted(l["origin_height"] for l in limbs),
        "limb_length_q": _q([l["length"] for l in limbs]),
        "limb_reach_q": _q([l["max_reach"] for l in limbs]),
        "limb_start_angle_q": _q([l["start_angle"] for l in limbs]),
        "limb_end_angle_q": _q([l["end_angle"] for l in limbs]),
        "limb_tortuosity_q": _q([l["tortuosity"] for l in limbs]),
        "limb_turn_q": _q([l["turn_per_0.02H"] for l in limbs]),
        "limb_width_rel_trunk_q": _q([l["width_rel_trunk"] for l in limbs if "width_rel_trunk" in l]),
    }
    return res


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
    ("major limb length, median (h)", lambda r: _get(r, "drawn", "limb_length_q", 1)),
    ("major limb length, upper quartile (h)", lambda r: _get(r, "drawn", "limb_length_q", 2)),
    ("major limb reach, median (h)", lambda r: _get(r, "drawn", "limb_reach_q", 1)),
    ("major limb start angle, median (deg)", lambda r: _get(r, "drawn", "limb_start_angle_q", 1)),
    ("major limb end angle, median (deg)", lambda r: _get(r, "drawn", "limb_end_angle_q", 1)),
    ("major limb width / trunk width, median", lambda r: _get(r, "drawn", "limb_width_rel_trunk_q", 1)),
    ("major limb tortuosity, median", lambda r: _get(r, "drawn", "limb_tortuosity_q", 1)),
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


def main():
    from treegen.study import grow_and_measure  # noqa: F401  (keeps study's path setup)
    from treegen.study import load_params, load_scene_named, label as vlabel, tag
    from treegen.core.buds import grow_buds
    from treegen.pipeline import assemble_skeleton
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--species", default=str(ROOT / "species" / "betula_buds.toml"))
    ap.add_argument("--scene", default="cohort")
    ap.add_argument("--seeds", default="42,3,17")
    ap.add_argument("--age", type=float, default=90)
    ap.add_argument("--var", action="append", default=[])
    ap.add_argument("--no-base", action="store_true")
    ap.add_argument("--photo", default=str(ROOT / "reference_local" / "birch_trace.json"))
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    photo = json.loads(Path(a.photo).read_text())
    H_px = int(photo["height_px"])
    W_px = 835
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    variants = ([None] if not a.no_base else []) + a.var
    results = {}
    for v in variants:
        p = load_params(a.species, v)
        runs = []
        for seed in [int(s) for s in a.seeds.split(",")]:
            g = grow_buds(p, load_scene_named(a.scene), seed, a.age)
            sk = assemble_skeleton(g, p, seed)
            res = measure_tree(sk, H_px, W_px, out / f"{tag(v)}_s{seed}", label=f"{vlabel(v)} s{seed}")
            res.pop("axes", None)
            runs.append(res)
        results[vlabel(v)] = runs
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
    text = "\n".join(lines)
    print(text)
    (out / "compare.txt").write_text(text)
    (out / "compare.json").write_text(json.dumps(results, indent=1))


if __name__ == "__main__":
    main()
