"""Measure a reference photo of a bare tree the way treegen.metrics measures a skeleton.

    python scripts/photo_profile.py reference/quercus_robur_winter.jpg --crop-bottom 58         --ignore 225,255,387,460 --ignore 0,330,160,460 --ignore 140,380,175,460
    python scripts/photo_profile.py reference_local/birch_winter.jpg --crop-bottom 100 --base-cropped \
        --out reference_local/birch_winter.json

The photo should show the tree side on against a light sky. Wood is every pixel darker
than --threshold. Height runs from the lowest wood to the highest. The trunk's centre is
found from the wood in the bottom rows. The crown profile is the extent of wood left and
right of that centre in BANDS height bands, in units of tree height, as
`metrics.crown_profile` gives for a skeleton, so `metrics.profile_error` compares the two.

Leave out background (other trees, fences, a road) with --ignore boxes.
Pass --base-cropped when the photo cuts the trunk off: the profile is then relative to
the visible height and the clear trunk is a lower bound.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from treegen.metrics import BANDS  # noqa: E402


def measure(path, threshold=150, crop_bottom=0, crop_top=0, bands=BANDS, trunk_rows=0.03, limb_gap=0.04,
            ignore=()):
    from PIL import Image
    im = np.asarray(Image.open(path).convert("L")).astype(float)
    for x0, y0, x1, y1 in ignore:                                   # background to leave out, in source pixels
        im[y0:y1, x0:x1] = 255.0
    if crop_bottom:
        im = im[:-crop_bottom]
    if crop_top:
        im = im[crop_top:]
    wood = im < threshold
    rows = np.flatnonzero(wood.any(axis=1))
    if not len(rows):
        raise SystemExit(f"{path}: no pixel darker than {threshold}")
    top, base = int(rows.min()), int(rows.max())
    H = base - top
    low = wood[max(base - int(trunk_rows * H), top):base + 1]
    centre = float(np.median(np.nonzero(low)[1]))
    left, right = [0.0] * bands, [0.0] * bands
    for i in range(bands):
        y1 = base - int(i * H / bands)
        y0 = base - int((i + 1) * H / bands)
        ys, xs = np.nonzero(wood[max(y0, top):y1 + 1])
        if len(xs) < 3:
            continue
        lo, hi = np.percentile(xs, [0.2, 99.8])                    # a stray dark pixel is not a branch
        left[i] = round(float(max(centre - lo, 0.0) / H), 4)
        right[i] = round(float(max(hi - centre, 0.0) / H), 4)
    # the clear trunk: lowest row whose wood reaches limb_gap of the height away from the trunk
    clear = 1.0
    for y in range(base, top, -1):
        xs = np.flatnonzero(wood[y])
        if len(xs) and np.abs(xs - centre).max() > limb_gap * H:
            clear = (base - y) / H
            break
    width = [l + r for l, r in zip(left, right)]
    return {
        "photo": str(path), "height_px": int(H), "threshold": threshold,
        "crown_width": round(max(width), 4),                        # widest band, in tree heights
        "widest_band": int(np.argmax(width)),
        "lowest_wood_off_trunk": round(clear, 4),                   # in tree heights
        "crown_profile_left": left, "crown_profile_right": right,
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("photo")
    ap.add_argument("--threshold", type=float, default=150, help="grey level (0-255) below which a pixel is wood")
    ap.add_argument("--crop-bottom", type=int, default=0, help="pixels to drop at the bottom (a caption or banner)")
    ap.add_argument("--crop-top", type=int, default=0)
    ap.add_argument("--ignore", action="append", default=[], metavar="X0,Y0,X1,Y1",
                    help="a box of background (other trees, a fence) to leave out, in source pixels; repeatable")
    ap.add_argument("--base-cropped", action="store_true", help="the photo cuts the trunk off")
    ap.add_argument("--out", help="write the profile here as JSON")
    args = ap.parse_args(argv)
    boxes = [tuple(int(v) for v in b.split(",")) for b in args.ignore]
    m = measure(args.photo, args.threshold, args.crop_bottom, args.crop_top, ignore=boxes)
    m["base_cropped"], m["ignore"] = args.base_cropped, boxes
    print(f"{args.photo}: {m['height_px']} px tall, crown {m['crown_width']:.2f} of the height wide "
          f"(widest in band {m['widest_band']} of {BANDS}), wood leaves the trunk at "
          f"{m['lowest_wood_off_trunk']:.2f} of the height" + (" (base cropped: a lower bound)" if args.base_cropped else ""))
    print("band   left  right")
    for i in reversed(range(BANDS)):
        print(f"{i:4d}  {m['crown_profile_left'][i]:5.2f}  {m['crown_profile_right'][i]:5.2f}")
    if args.out:
        Path(args.out).write_text(json.dumps(m, indent=2) + "\n")
        print(f"-> {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
