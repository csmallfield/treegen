"""Helpers for studying species settings: overrides, growing and measuring one tree.

Used by scripts/bud_sweep.py, bud_sheet.py and bud_trace.py, so a sweep, its contact
sheet and a trace of one of its trees all read settings the same way.
"""
from __future__ import annotations

import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]

# species meta.name: {age: (DBH m, height range m)}; the sources are in scripts/bud_eval.py
TARGETS = {
    "quercus_robur_buds": {20.0: (0.16, (6, 10)), 80.0: (0.64, (18, 26)), 200.0: (1.6, (22, 32))},
    "betula_pendula_buds": {20.0: (0.20, (10, 14)), 50.0: (0.40, (17, 24)), 90.0: (0.55, (20, 27))},
}
# species meta.name: crown profile of its reference photo (scripts/photo_profile.py). The
# birch photo is not in the repository (reference_local/ is ignored); it is used if present.
PHOTOS = {
    "quercus_robur_buds": "reference/quercus_robur_winter_profile.json",
    "betula_pendula_buds": "reference_local/birch_winter.json",
}


def species_name(species) -> str:
    from .schema import load_species
    return load_species(species)["meta"]["name"]


def species_ages(species) -> list[float]:
    """The species' target ages, or 20, 80 and 200 years."""
    return sorted(TARGETS.get(species_name(species), {})) or [20.0, 80.0, 200.0]


def species_photo(species):
    """The species' reference photo profile as a dict, or None."""
    import json
    path = PHOTOS.get(species_name(species))
    return json.loads((ROOT / path).read_text()) if path and (ROOT / path).exists() else None


def parse_variant(text: str | None) -> list[tuple[str, str]]:
    """'buds.tropism=0.2;radii.pipe_exponent=2.4' -> [(key, value), ...]; None or '' -> []."""
    out = []
    for kv in filter(None, (text or "").split(";")):
        k, v = kv.split("=", 1)
        out.append((k.strip(), v.strip()))
    return out


def load_params(species, variant: str | None = None) -> dict:
    """Species parameters with a variant's overrides, each cast to the type it replaces."""
    import json
    from .schema import load_species, validate
    p = load_species(species)
    for key, value in parse_variant(variant):
        g, n = key.split(".", 1)
        old = p[g][n]
        if isinstance(old, str):
            p[g][n] = value
        elif isinstance(old, list):
            p[g][n] = json.loads(value)
        elif isinstance(old, bool):
            p[g][n] = value.lower() in ("1", "true", "yes")
        else:
            p[g][n] = type(old)(float(value))
    return validate(p, variant or "species")


def load_scene_named(name: str | None):
    from .schema import Scene, load_scene
    """A scene by name from scenes/, or by path to a .toml file; open_field or None is no scene."""
    if not name or name == "open_field":
        return Scene()
    return load_scene(Path(name) if name.endswith(".toml") else ROOT / "scenes" / f"{name}.toml")


def label(variant: str | None) -> str:
    """A short label for a variant: group prefixes dropped."""
    if not variant:
        return "base"
    return variant.replace("buds.", "").replace("radii.", "").replace("meta.", "")


def tag(variant: str | None) -> str:
    """A file-name-safe tag for a variant; a long one is cut and given a hash, for Windows paths."""
    if not variant:
        return "base"
    t = label(variant).replace(";", "_").replace("=", "").replace("[", "").replace("]", "").replace(",", "-")
    if len(t) > 60:
        import hashlib
        t = t[:48] + "_" + hashlib.sha1(variant.encode()).hexdigest()[:10]
    return t


def grow_and_measure(species, variant, scene_name, seed, age, png_dir=None) -> dict:
    """Grow one tree, measure it with treegen.metrics, optionally render its side view."""
    from .core.buds import grow_buds
    from .metrics import tree_metrics
    from .pipeline import assemble_skeleton
    rec = {"variant": variant or "", "scene": scene_name or "open_field", "seed": seed, "age": age}
    p = load_params(species, variant)
    t = time.perf_counter()
    try:
        g = grow_buds(p, load_scene_named(scene_name), seed, age)
    except RuntimeError as e:
        return {**rec, "error": str(e)}
    if g.stats["alive"] < 20:
        return {**rec, "error": f"stalled at {g.stats['alive']} live nodes"}
    sk = assemble_skeleton(g, p, seed)
    m = tree_metrics(sk)
    for k, v in m.items():
        if isinstance(v, (list, tuple)):
            rec[k] = [float(x) for x in v]
        elif isinstance(v, (int, float, np.integer, np.floating)):
            rec[k] = float(v)
    rec.update(live=int(g.stats["alive"]), secs=round(time.perf_counter() - t, 1))
    if png_dir:
        from .preview import render_png
        path = Path(png_dir) / f"{tag(variant)}_s{seed}_a{age:g}.png"
        hw = 1.05 * float(np.abs(sk.points[:, [0, 2]]).max())
        render_png(sk, str(path), mode="skeleton", size=6.0, views=("side",), half_width=hw,
                   title=f"{label(variant)}, seed {seed}, {age:g} y")
        rec["png"] = str(path)
    return rec
