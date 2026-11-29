"""Look inside one bud-model tree: season by season, its stem limbs at one season, or its wood stress.

    python scripts/bud_trace.py seasons --species species/betula_buds.toml --age 90 --every 5
    python scripts/bud_trace.py limbs --year 30 --seed 42 --species species/betula_buds.toml
    python scripts/bud_trace.py stress --age 200 --seed 17
    ... --var "buds.shed_threshold=0.2" --scene forest_edge

seasons  live nodes, buds, live height, light gathered, resource after upkeep, the share
         upkeep takes, apical control and shedding threshold, every --every seasons: where
         a tree stalls, collapses or loses its leader.
limbs    each limb of 20+ internodes on the main stem at --year: where it leaves, its size,
         and its light and resource per internode against the whole tree's. A limb that
         should be shed but is as well lit and fed as the crown cannot be shed by either.
         (Light is after the hydraulic limit, as the allocation uses it.)
stress   bending stress M / (pi r^3 / 4) in the grown tree's wood thicker than 5 cm, against
         green oak's modulus of rupture (50-60 MPa), and the low limbs off the stem.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


def seasons(p, scene, seed, age, every):
    from treegen.core.buds import ALIVE, grow_buds
    rows = []

    def look(s):
        if s["year"] % every and s["year"] != int(age):
            return
        N, nodes = s["N"], s["nodes"]
        live = nodes.state[:N] == ALIVE
        rows.append((s["year"], int(live.sum()), len(s["bud_node"]), float(nodes.pos[:N][live, 1].max()),
                     float(s["light"][0]), float(s["resource"][0]),
                     s["upkeep"] / max(s["resource"][0] + s["upkeep"], 1e-9), s["lam"], s["shed_threshold"]))
    grow_buds(p, scene, seed, age, inspect=look)
    print(f"{'year':>5} {'live':>8} {'buds':>7} {'height':>7} {'light':>8} {'resource':>9} {'upkeep':>7} {'lambda':>7} {'shed':>6}")
    for r in rows:
        print(f"{r[0]:5d} {r[1]:8d} {r[2]:7d} {r[3]:7.1f} {r[4]:8.1f} {r[5]:9.1f} {r[6]:7.0%} {r[7]:7.3f} {r[8]:6.3f}")


def limbs(p, scene, seed, year, min_size=20):
    from treegen.core.buds import ALIVE, grow_buds
    got = {}

    def look(s):
        if s["year"] == year:
            N, nodes = s["N"], s["nodes"]
            got.update(N=N, par=nodes.parent[:N].copy(), main=nodes.main[:N].copy(), stem=nodes.stem[:N].copy(),
                       live=nodes.state[:N] == ALIVE, y=nodes.pos[:N, 1].copy(), levels=s["levels"],
                       light=s["light"].copy(), res=s["resource"].copy())
    grow_buds(p, scene, seed, year, inspect=look)
    if not got:
        raise SystemExit(f"the tree did not reach season {year}")
    par, live = got["par"], got["live"]
    size = live.astype(float)
    for lvl in reversed(got["levels"][1:]):
        np.add.at(size, par[lvl], size[lvl])
    L0, V0 = got["light"][0] / size[0], got["res"][0] / size[0]
    rows = [i for i in range(1, got["N"]) if live[i] and not got["main"][i] and got["stem"][par[i]]
            and size[i] >= min_size]
    print(f"season {year}, seed {seed}: {len(rows)} limbs of {min_size}+ internodes on the main stem")
    print(f"{'leaves at (m)':>14} {'internodes':>11} {'light/int (x tree)':>19} {'resource/int (x tree)':>22}")
    for i in sorted(rows, key=lambda i: got["y"][par[i]]):
        print(f"{got['y'][par[i]]:14.1f} {int(size[i]):11d} {got['light'][i] / size[i] / L0:19.2f} "
              f"{got['res'][i] / size[i] / V0:22.2f}")


def stress(p, scene, seed, age):
    from treegen.core.buds import grow_buds
    from treegen.core.radii import WOOD_DENSITY, ring_radius
    from treegen.core.refine import G
    g = grow_buds(p, scene, seed, age)
    N, par, pos = len(g.parent), g.parent, g.pos
    live = g.state == 0
    r = ring_radius(g.ring_area, p["radii"])
    seg = np.zeros(N)
    seg[1:] = np.linalg.norm(pos[1:] - pos[par[1:]], axis=1)
    m = np.where(live, np.pi * r * r * seg * WOOD_DENSITY, 0.0)
    M, mp = m.copy(), m[:, None] * pos
    for i in range(N - 1, 0, -1):
        if live[i]:
            M[par[i]] += M[i]
            mp[par[i]] += mp[i]
    com = mp / np.maximum(M[:, None], 1e-12)
    base = np.zeros_like(pos)
    base[1:] = pos[par[1:]]
    lever = np.hypot(com[:, 0] - base[:, 0], com[:, 2] - base[:, 2])
    sig = M * G * lever / (np.pi * np.maximum(r, 1e-4) ** 3 / 4) / 1e6
    sig[0] = 0
    big = live & (r > 0.05)
    print(f"seed {seed}, {age:g} y: height {pos[live, 1].max():.1f} m, lowest live wood {pos[live, 1].min():.2f} m")
    print(f"stress in wood over 5 cm, MPa: median {np.median(sig[big]):.1f}, 95th percentile "
          f"{np.percentile(sig[big], 95):.1f}, max {sig[big].max():.1f} (green oak breaks at 50-60)")
    kids = [[] for _ in range(N)]
    for i in range(1, N):
        if live[i]:
            kids[par[i]].append(i)
    path, n = [0], 0
    while kids[n]:
        n = max(kids[n], key=lambda c: M[c])
        path.append(n)
    on = set(path)
    for a in path:
        if pos[a, 1] > 3:
            break
        for c in kids[a]:
            if c in on or r[c] < 0.3 * r[a]:
                continue
            sub = np.zeros(N, bool)
            sub[c] = True
            for i in range(c + 1, N):
                if sub[par[i]] and live[i]:
                    sub[i] = True
            reach = np.hypot(pos[sub, 0], pos[sub, 2]).max()
            print(f"  limb at {pos[a, 1]:.2f} m (born {int(g.birth[c])}): radius {r[c]:.2f} against the stem's "
                  f"{r[a]:.2f}, {reach:.1f} m out, down to {pos[sub, 1].min():.2f} m, {M[c] / 1000:.1f} t")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("what", choices=("seasons", "limbs", "stress"))
    ap.add_argument("--species", default=str(ROOT / "species" / "quercus_buds.toml"))
    ap.add_argument("--var", help="overrides, group.name=value joined by ;")
    ap.add_argument("--scene", default="open_field")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--age", type=float, default=80.0)
    ap.add_argument("--year", type=int, default=30, help="the season for limbs")
    ap.add_argument("--every", type=int, default=5, help="seasons between rows for seasons")
    args = ap.parse_args(argv)
    from treegen.study import load_params, load_scene_named
    p, scene = load_params(args.species, args.var), load_scene_named(args.scene)
    if args.what == "seasons":
        seasons(p, scene, args.seed, args.age, args.every)
    elif args.what == "limbs":
        limbs(p, scene, args.seed, args.year)
    else:
        stress(p, scene, args.seed, args.age)
    return 0


if __name__ == "__main__":
    sys.exit(main())
