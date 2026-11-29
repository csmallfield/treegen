"""Contact sheet of a sweep from scripts/bud_sweep.py: one row per variant, seeds x ages across.

    python scripts/bud_sheet.py out/sweeps/birch_tropism
    python scripts/bud_sheet.py out/sweeps/birch_tropism --photo reference_local/birch_winter.jpg \
        --seeds 42,3 --ages 50,90 --variants 0,2 --out out/sweeps/birch_tropism/sheet_a.png

Rows follow the report's order (the base first, then v0, v1, ...); --variants picks some by
position. --photo puts a reference photo down the left. Defaults to OUT/sheet.png.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


def main(argv=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.image as mpimg
    import matplotlib.pyplot as plt

    from treegen.study import label
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("sweep", help="a bud_sweep.py output directory")
    ap.add_argument("--seeds", help="comma-separated (default: all in the sweep)")
    ap.add_argument("--ages", help="comma-separated (default: all in the sweep)")
    ap.add_argument("--variants", help="comma-separated positions in the sweep's variant list (0 = first)")
    ap.add_argument("--photo", help="a reference photo to show down the left")
    ap.add_argument("--title")
    ap.add_argument("--out")
    ap.add_argument("--dpi", type=int, default=60)
    args = ap.parse_args(argv)
    sweep = Path(args.sweep)
    recs = [json.loads(l) for l in (sweep / "runs.jsonl").read_text().splitlines() if l.strip()]
    variants = sorted({r["variant"] for r in recs}, key=lambda v: (v is not None, v or ""))  # as the report
    if args.variants:
        variants = [variants[int(i)] for i in args.variants.split(",")]
    seeds = [int(s) for s in args.seeds.split(",")] if args.seeds else sorted({r["seed"] for r in recs})
    ages = [float(a) for a in args.ages.split(",")] if args.ages else sorted({r["age"] for r in recs})
    png = {(r["variant"], r["seed"], r["age"]): r.get("png") for r in recs}
    err = {(r["variant"], r["seed"], r["age"]): r.get("error") for r in recs}

    cols = len(seeds) * len(ages) + (1 if args.photo else 0)
    fig = plt.figure(figsize=(2.6 * cols, 2.9 * len(variants) + 0.4))
    gs = fig.add_gridspec(len(variants), cols)
    off = 0
    if args.photo:
        ax = fig.add_subplot(gs[:, 0])
        ax.imshow(mpimg.imread(args.photo))
        ax.set_axis_off()
        ax.set_title("reference photo", fontsize=10)
        off = 1
    for i, v in enumerate(variants):
        for j, s in enumerate(seeds):
            for k, a in enumerate(ages):
                ax = fig.add_subplot(gs[i, off + j * len(ages) + k])
                ax.set_axis_off()
                ax.set_title(f"{label(v)[:38]}\nseed {s}, {a:g} y", fontsize=8)
                p = png.get((v, s, a))
                if p and Path(p).exists():
                    ax.imshow(mpimg.imread(p)[60:])                  # drop the render's own title
                elif err.get((v, s, a)):
                    ax.text(0.5, 0.5, err[(v, s, a)][:40], ha="center", va="center", fontsize=8, wrap=True)
    if args.title:
        fig.suptitle(args.title, fontsize=12)
    fig.tight_layout()
    out = Path(args.out) if args.out else sweep / "sheet.png"
    fig.savefig(out, dpi=args.dpi)
    print(f"-> {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
