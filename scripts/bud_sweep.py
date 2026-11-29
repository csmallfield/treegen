"""Grow a species and its variants on several seeds and ages; tabulate shape and size.

    python scripts/bud_sweep.py --species species/betula_buds.toml --out out/sweeps/birch_tropism \
        --var "buds.tropism=0.15" --var "buds.tropism=0.25;buds.lateral_angle=40"
    python scripts/bud_sweep.py --out out/sweeps/oak --seeds 42,1,3,5,7,11,13,17,23,31,2
    python scripts/bud_sweep.py --out out/sweeps/birch_tropism --report       # reprint, no growing
    python scripts/bud_sweep.py ... --photo reference_local/birch_winter.json  # score against a photo

Each --var is a set of overrides, `group.name=value` joined by `;`; the species as it
stands runs too unless --no-base. Every tree is a JSON line in OUT/runs.jsonl and a
side view in OUT/ (see scripts/bud_sheet.py for contact sheets). The report gives, for
each variant and age, the mean and range across seeds of:

  h, dbh, w        height, DBH, crown width (m)
  lead             leader reach: first codominant fork over height (1 = one leader to the top)
  t25 t50          stem diameter at 25 and 50% of height over DBH (a column is about 1.0 / 0.75)
  limb             lowest live limb (m), the clear trunk as the eye reads it
  open             crown openness (the oak photo: 0.70)
  prof             crown profile error against the reference photo, in tree heights (0 = same
                   outline; --photo, or the species' own in treegen/study.py)

Ages default to the species' target ages in scripts/bud_eval.py.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

COLUMNS = [("h", "height", 1), ("dbh", "dbh", 2), ("w", "crown_width", 1), ("lead", "leader_reach", 2),
           ("t25", "taper_25", 2), ("t50", "taper_50", 2), ("limb", "lowest_limb", 1),
           ("open", "crown_openness", 2)]


def _job(args):
    species, variant, scene, seed, age, png_dir = args
    sys.path.insert(0, str(ROOT))
    from treegen.study import grow_and_measure
    return grow_and_measure(species, variant, scene, seed, age, png_dir)


def report(recs, photo=None, out=sys.stdout):
    from treegen.metrics import profile_error
    from treegen.study import label
    variants = sorted({r["variant"] for r in recs}, key=lambda v: (v is not None, v or ""))
    ages = sorted({r["age"] for r in recs})
    cols = COLUMNS + ([("prof", None, 3)] if photo else [])
    names = {v: label(v) if len(label(v)) <= 30 else f"v{i}" for i, v in enumerate(variants)}
    for v in variants:
        if names[v] != label(v):
            print(f"{names[v]}: {label(v)}", file=out)
    for age in ages:
        print(f"\n{f'{age:g} years':30s}" + "".join(f"{c:>13s}" for c, _, _ in cols) + "   failed", file=out)
        for v in variants:
            rs = [r for r in recs if r["variant"] == v and r["age"] == age]
            ok = [r for r in rs if "error" not in r]
            row = f"{names[v]:30s}"
            for c, key, nd in cols:
                if not ok:
                    row += f"{'--':>13s}"
                    continue
                if key is None:
                    xs = [profile_error(r["crown_profile_left"], r["crown_profile_right"],
                                        photo["crown_profile_left"], photo["crown_profile_right"]) for r in ok]
                else:
                    xs = [r[key] for r in ok]
                cell = f"{np.mean(xs):.{nd}f}" + (f"+-{np.ptp(xs) / 2:.{nd}f}" if len(xs) > 1 else "")
                row += f"{cell:>13s}"
            fails = len(rs) - len(ok)
            print(row + (f"   {fails}" if fails else ""), file=out)
    print("\n(mean +- half the range across seeds)", file=out)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--species", default=str(ROOT / "species" / "quercus_buds.toml"))
    ap.add_argument("--var", action="append", default=[], metavar="G.N=V;G.N=V", help="a variant; repeatable")
    ap.add_argument("--no-base", action="store_true", help="do not grow the species as it stands")
    ap.add_argument("--scene", default="open_field")
    ap.add_argument("--seeds", default="42,3,17")
    ap.add_argument("--ages", help="comma-separated (default: the species' target ages)")
    ap.add_argument("--out", required=True, help="directory for runs.jsonl and the side views")
    ap.add_argument("--no-png", action="store_true")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--photo", help="a profile from scripts/photo_profile.py to score the crowns against "
                                    "(default: the species' reference photo, if there is one)")
    ap.add_argument("--report", action="store_true", help="only reprint the report of an earlier sweep")
    args = ap.parse_args(argv)
    out = Path(args.out)
    from treegen.study import species_ages, species_photo
    photo = json.loads(Path(args.photo).read_text()) if args.photo else species_photo(args.species)
    runs = out / "runs.jsonl"
    if args.report:
        report([json.loads(l) for l in runs.read_text().splitlines() if l.strip()], photo)
        return 0

    ages = [float(a) for a in args.ages.split(",")] if args.ages else species_ages(args.species)
    seeds = [int(s) for s in args.seeds.split(",")]
    variants = ([None] if not args.no_base else []) + args.var
    out.mkdir(parents=True, exist_ok=True)
    png = None if args.no_png else str(out)
    jobs = [(args.species, v, args.scene, s, a, png) for v in variants for s in seeds for a in ages]
    jobs.sort(key=lambda j: -j[4])                                  # oldest first: they take longest
    recs = []
    with ProcessPoolExecutor(min(args.workers, len(jobs))) as pool, runs.open("w") as f:
        for i, fut in enumerate(as_completed([pool.submit(_job, j) for j in jobs]), 1):
            r = fut.result()
            recs.append(r)
            f.write(json.dumps(r) + "\n")
            f.flush()
            print(f"\r{i}/{len(jobs)} trees", end="", flush=True)
    print()
    report(recs, photo)
    print(f"-> {runs}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
