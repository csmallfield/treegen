"""Parameter schema — the single source of truth.

Every species parameter is declared once here with its default, range, unit,
group and a one-line doc. The TOML loader validates against it, and the Phase-1
viewer panel (M6) is meant to be generated from it, so adding a parameter means
editing this file and nothing else.

Curves (``age_response``, ``envelope.profile``) are lists of [x, y] pairs.
"""
from __future__ import annotations

import copy
import hashlib
import json
import tomllib
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any


@dataclass(frozen=True)
class Param:
    group: str
    name: str
    default: Any
    kind: str = "float"          # float | int | str | bool | curve | range | dict | list
    lo: float | None = None
    hi: float | None = None
    unit: str = ""
    doc: str = ""
    choices: tuple = ()


P = Param
SCHEMA: list[Param] = [
    # meta ------------------------------------------------------------------
    P("meta", "name", "unnamed", "str", doc="Species identifier"),
    P("meta", "reference_age", 80.0, lo=1, hi=500, unit="years",
      doc="Age at which the base values in this file hold"),
    P("meta", "max_age", 200.0, lo=1, hi=1000, unit="years",
      doc="Age that maps to normalised age 1.0 on every age_response curve"),
    # envelope ----------------------------------------------------------------
    P("envelope", "shape", "profile", "str", choices=("profile",),
      doc="Envelope type (mesh / implicit are Phase-2)"),
    P("envelope", "profile", [[0, 0], [0.3, 0.9], [0.7, 1.0], [1, 0.2]], "curve",
      doc="Radius (0-1) as a function of normalised height (0-1)"),
    P("envelope", "height", 22.0, lo=0.5, hi=120, unit="m", doc="Crown top height at reference age"),
    P("envelope", "spread_ratio", 1.15, lo=0.05, hi=4, doc="Crown diameter / height"),
    P("envelope", "clear_height", 0.0, lo=0, hi=0.9,
      doc="Fraction of height below which no attractors are seeded (0 lets light decide)"),
    P("envelope", "shade_response", 0.0, lo=0, hi=3,
      doc="Shade avoidance: with neighbours shading the crown's sides, the envelope stretches to "
          "height x (1 + k*shade) and radius / (1 + k*shade). Shade is 0 in the open, so the "
          "open-field tree is unchanged"),
    # growth ----------------------------------------------------------------
    P("growth", "model", "colonization", "str", choices=("colonization", "buds"),
      doc="Growth backend: space colonization inside the envelope, or the bud-based "
          "self-organising model ([buds] group; no envelope)"),
    P("growth", "attractor_count", 8000, "int", lo=100, hi=500_000,
      doc="Attractors inside the envelope at reference age (density is held constant across ages)"),
    P("growth", "influence_radius", 10.0, lo=1.0, hi=100, unit="x step",
      doc="Attractor influence radius, relative to step_length"),
    P("growth", "kill_radius", 2.0, lo=0.5, hi=20, unit="x step",
      doc="Attractor kill radius, relative to step_length"),
    P("growth", "step_length", 0.35, lo=0.02, hi=5, unit="m", doc="Node spacing"),
    P("growth", "apical_dominance", 0.75, lo=0, hi=2, doc="Vertical bias on growth direction"),
    P("growth", "iterations_per_year", 2, "int", lo=1, hi=50,
      doc="Colonization iterations run per simulated year"),
    P("growth", "straightness", 0.3, lo=0, hi=3, doc="Heading memory on tip extension; stops limbs tracing the lit shell"),
    P("growth", "bud_years", 0.0, lo=0, hi=50, unit="years",
      doc="Side buds only break on wood younger than this; older wood stays bare and only tips extend. "
          "With prune_share, stops pruned side branches simply regrowing. 0 = any wood can sprout"),
    P("growth", "centrifugal", 0.0, lo=0, hi=1,
      doc="Crowns grow outward: 1 = new wood never heads back toward the trunk axis, 0 = free. "
          "Stops edge shoots hooking back into a crown that pruning has emptied"),
    P("growth", "max_turn", 0.0, lo=0, hi=90, unit="deg",
      doc="Most a growing shoot may turn per step; direction changes sharper than this only happen "
          "at forks (elbows). Stops limbs looping back on themselves. 0 = unlimited"),
    P("growth", "epicormic", 0.0, lo=0, hi=1,
      doc="Chance per step that wood past bud_years sprouts anyway (dormant buds in old bark), "
          "so old crowns can refill where light reaches. 0 = never"),
    P("growth", "trunk_bias", 0.0, lo=0, hi=1,
      doc="Extra vertical bias on the leader only (conifers)"),
    # buds (growth.model = "buds") --------------------------------------------
    P("buds", "shoot_length", 0.3, lo=0.02, hi=2, unit="m", doc="Internode length per unit of resource"),
    P("buds", "light_model", "field", "str", choices=("field", "shadow"),
      doc="How buds sense light: 'shadow' is the paper's shadow propagation (each bud casts a pyramid "
          "of shadow below it); 'field' is treegen's smooth occlusion field"),
    P("buds", "shadow_cell", 0.25, lo=0.05, hi=2, unit="m", doc="Shadow grid cell size (the paper: about one internode)"),
    P("buds", "ground", "none", "str", choices=("none", "opaque"),
      doc="'opaque': the ground is an obstacle in the shadow grid, so a bud at or below it gets no "
          "light and shoots just above it steer up; wood that sags onto it starves and is shed. "
          "'none': there is no ground, and limbs can grow on below it"),
    P("buds", "shadow_scale", 0.0, lo=0, hi=2, unit="m",
      doc="Size the shadow is measured in: a bud's shadow fades as shadow_b per shadow_scale "
          "and reaches shadow_depth of them, and shadow_cell is then only the grid resolution "
          "(keep it at or below the scale: a footprint narrower than a cell cannot be drawn). "
          "0 = the paper, where the cell is that size"),
    P("buds", "shadow_a", 0.2, lo=0.001, hi=5, doc="a: shadow a bud casts on its own cell; b**-q of it q layers down"),
    P("buds", "shadow_b", 2.0, lo=1.01, hi=10, doc="b: how fast a bud's shadow fades with depth below it"),
    P("buds", "shadow_depth", 6, "int", lo=1, hi=20, doc="q_max: layers a bud's shadow reaches below it (the paper: 4-8)"),
    P("buds", "shadow_sky", "zenith", "str", choices=("zenith", "overcast"),
      doc="Where shadow-model light comes from: 'zenith' is the paper (shadows fall straight "
          "down); 'overcast' is the CIE standard overcast sky in 13 directions, so shadows "
          "slant and a bud at the crown edge sees sky beside it"),
    P("buds", "resource_per_light", 2.0, lo=0.1, hi=20,
      doc="alpha: growth resource the tree gets per unit of light its buds gather"),
    P("buds", "apical_control", 0.5, lo=0, hi=1,
      doc="lambda: share of resource to the main axis at each node. Above 0.5 favours leaders "
          "(a trunk), below favours laterals (a spreading crown); sensitive near 0.5"),
    P("buds", "apical_control_old", 0.5, lo=0, hi=1,
      doc="lambda at max_age; apical_control moves to this value over the tree's life, so a "
          "leader-dominated young tree can become a spreading old one"),
    P("buds", "leaves", "buds", "str", choices=("buds", "shoots"),
      doc="Where the leaves are, which cast the shadows and gather the light: 'buds' at the buds "
          "only (the paper, where every internode has a bud); 'shoots' on every node of last "
          "season's shoots as well, so a long shoot with few buds (lateral_buds) still has its leaves"),
    P("buds", "max_shoot", 12, "int", lo=1, hi=40,
      doc="Most internodes one bud adds in a season, each shoot_length long: the species' greatest "
          "annual extension (max_shoot x shoot_length). Resource beyond it is not used"),
    P("buds", "axis_sink", [], "list",
      doc="Axis categories by physiological age (Barthelemy and Caraglio 2007; GreenLab): sink "
          "strength of trunk, branch and twig axes in the resource sharing, e.g. [1, 0.6, 0.3]. A "
          "lateral starts an axis one category down. [] with the other axis_ settings empty = off"),
    P("buds", "axis_max_shoot", [], "list",
      doc="Most internodes a season for trunk, branch and twig axes; 1 makes twigs short (spur) "
          "shoots. [] = max_shoot for all"),
    P("buds", "axis_angle", [], "list", unit="deg",
      doc="Gravitropic set point of trunk, branch and twig axes from vertical. [] = up for the "
          "trunk, lateral_angle for the others"),
    P("buds", "axis_branch_years", 0, "int", lo=0, hi=200, unit="years",
      doc="Physiological ageing along a branch: after this many seasons a branch axis's own tip "
          "grows on as a twig (axis_max_shoot[2] internodes a season), so a branch has a "
          "species-typical length. 0 = branches never age"),
    P("buds", "axis_twig_years", 0, "int", lo=0, hi=200, unit="years",
      doc="Determinate twigs: a twig axis's tip stops extending after this many seasons (an aged "
          "branch tip after axis_branch_years + this) and stays a spur, a leafy bud that adds no "
          "wood. 0 = twigs extend for ever"),
    P("buds", "axis_vigour_spread", 0.0, lo=0, hi=2,
      doc="Each new branch or twig axis draws a vigour multiplying its sink strength, lognormal "
          "with this sigma and mean 1 (stochastic bud fates, as in the AMAP models), so a few limbs "
          "lead and the rest stay minor. 0 = every axis of a category is equal"),
    P("buds", "axis_juvenile_years", 0.0, lo=0, hi=200, unit="years",
      doc="A limb's vigour scales with the age of the trunk that bears it, up to full vigour at "
          "this age: a young tree's limbs are weak and stay short (sequential differentiation, "
          "Barthelemy and Caraglio 2007). 0 = every limb starts at full vigour"),
    P("buds", "axis_juvenile_floor", 0.0, lo=0, hi=1,
      doc="The vigour a limb on a newly started trunk has, rising to 1 at axis_juvenile_years"),
    P("buds", "axis_juvenile_effect", "vigour", "str", choices=("vigour", "span", "life"),
      doc="How a young trunk's limbs differ: vigour = weaker sinks; span = full vigour but "
          "fewer growing years (axis_branch_years and axis_twig_years scaled the same way, for "
          "the limb and its twigs); life = as span, and when the limb's years are up none of "
          "its buds grow, so it carries no leaves and is shed. Without axis categories only life "
          "applies, to the main stem's laterals: one grown when the stem was t years old (t under "
          "axis_juvenile_years) lives t more years (at least the floor x axis_juvenile_years), then "
          "is shed (temporary branches), so the crown base rises to where the stem was that age"),
    P("buds", "axis_light_growth", False, "bool",
      doc="With axis categories: a branch or twig shoot's most internodes a season scale with its "
          "tip's light (0-1), as in light-driven shoot growth (LIGNUM), so lit limbs outgrow shaded "
          "ones. The trunk keeps its full rate"),
    P("buds", "axis_branch_break", 1.0, lo=0, hi=1,
      doc="With axis categories: the chance (seeded) that a trunk node gets a lateral bud at all, so "
          "not every season's growth adds a limb (stochastic bud fates, AMAP). 1 = every one does"),
    P("buds", "allocation", "share", "str", choices=("share", "demand"),
      doc="How resource is shared out: 'share', the paper's Borchert-Honda sharing, where a bud "
          "gets its weighted share even past the most it can grow (the excess is lost); 'demand', "
          "the same sharing limited by demand, so a sink that is full (a shoot at its most "
          "internodes, a stopped twig) leaves its share to the others at its fork"),
    P("buds", "axis_old_max_shoot", -1, "int", lo=-1, hi=50,
      doc="With axis categories and axis_branch_years: the most internodes a season an old "
          "branch's own tip grows, so old limbs extend slowly while their twigs grow on. "
          "-1 = the twig's axis_max_shoot"),
    P("buds", "axis_upright_trunk", False, "bool",
      doc="The trunk (without axis categories, the main stem) does not sag under its crown's weight (wood_set), as "
          "a stem's reaction wood keeps it upright (posture control, Moulia and Almeras); limbs and "
          "twigs still bend. Without it a heavy, lopsided crown can bend a young stem to the ground"),
    P("buds", "axis_reiteration", 0.0, lo=0, hi=1,
      doc="With axis categories: the chance (seeded) that a limb's lateral starts a limb of its "
          "own rather than a twig (partial reiteration, Halle and Oldeman 1970): limbs fork into "
          "big limbs, as an oak's do. A reiterated limb keeps its parent's span and life. 0 = never"),
    P("buds", "axis_twig_break", 1.0, lo=0, hi=1,
      doc="With axis categories: the chance (seeded) that a twig node gets a lateral bud, so a "
          "twig grows on as a long, little-branched whip (the long shoots of birch) instead of "
          "forking every season into a brush. 1 = every one does"),
    P("buds", "apical_control_seedling", 0.0, lo=0, hi=1,
      doc="Juvenile apical control (the age-decaying lambda of Stava et al. 2014): lambda in the "
          "first season, relaxing to the apical_control schedule as exp(-year / seedling_years), so "
          "a seedling keeps one leader while the crown is unchanged. 0 = off"),
    P("buds", "apical_dominance", 0.0, lo=0, hi=5, unit="m",
      doc="Juvenile apical dominance (Stava et al. 2014): a lateral bud closer than this to the tip "
          "of its own axis (in wood length) cannot break, so a seedling's first laterals wait until "
          "the leader is well above them. Fades as exp(-year / seedling_years). 0 = off"),
    P("buds", "seedling_years", 3.0, lo=0.5, hi=50, unit="years",
      doc="Length of the juvenile phase: apical_control_seedling's excess over the schedule and "
          "apical_dominance fall by e every this-many years"),
    P("buds", "shed_threshold", 0.0, lo=0, hi=1,
      doc="A branch gathering less light than this per internode is shed. 0 = never"),
    P("buds", "shed_measure", "internode", "str", choices=("internode", "exposure"),
      doc="What shed_threshold is compared with: 'internode', a branch's light per internode (the "
          "paper; with lateral_buds it reads bud density, so vigorous shoots look starved), or "
          "'exposure', the mean light of its leaf sites (buds, and leaves with leaves = 'shoots')"),
    P("buds", "shed_threshold_old", 0.0, lo=0, hi=1,
      doc="shed_threshold at max_age; the threshold moves to it over the tree's life as "
          "apical_control does, so an old tree drops limbs a young one keeps. 0 = no change"),
    P("buds", "shed_max_diameter", 0.0, lo=0, hi=1, unit="m",
      doc="Branch autonomy: only branches thinner than this are judged on their light; thicker ones "
          "are shed only once they carry no live buds. 0 = every branch is judged"),
    P("buds", "leaf_area", 0.2, lo=0, hi=5, unit="m2",
      doc="Leaf area on each leaf-bearing node (last season's shoots and axis ends); sets how much "
          "the tree shades itself"),
    P("buds", "max_height", 0.0, lo=0, hi=150, unit="m",
      doc="Hydraulic limitation: a bud's light is worth (1 - height / max_height), so height growth "
          "slows and stops near the species' maximum. 0 = no limit"),
    P("buds", "max_path", 0.0, lo=0, hi=300, unit="m",
      doc="Hydraulic limitation by distance: a bud's light is also worth (1 - path / max_path), path "
          "being the length of wood from the root, so long limbs stop extending. 0 = no limit"),
    P("buds", "wood_set", 0.0, lo=0, hi=2,
      doc="Growth-time droop: the share of each season's elastic sag (green-oak stiffness, real "
          "thickness) that new wood fixes in place. Bends accumulate; thick limbs stop sagging. 0 = off"),
    P("buds", "droop_load", "total", "str", choices=("total", "added"),
      doc="What bends wood each season: 'total' is the whole load it carries, again every year; "
          "'added' is only the load gained since last season, since each new ring locks the "
          "bent shape in (Fournier et al. 1991), so wood_set = 1 is elastic"),
    P("buds", "reaction_wood", 0.0, lo=0, hi=50,
      doc="Reaction wood: each season a segment bends back toward the direction it grew in by this "
          "times its relative new growth, per metre of wood (thin shoots quickly, thick limbs "
          "slowly). 0 = off"),
    P("buds", "respiration", 0.0, lo=0, hi=1,
      doc="Maintenance respiration: resource lost each season per metre of sapwood between each live "
          "tip and the root, so a big tree's growth levels off. 0 = off"),
    P("buds", "bud_life", 0, "int", lo=0, hi=50, unit="years",
      doc="Bud viability: a lateral bud that has not broken within this many years goes latent and "
          "is dropped. 0 = buds wait forever"),
    P("buds", "lateral_buds", 0, "int", lo=0, hi=20,
      doc="Acrotony: only the last this-many nodes of each season's shoot carry a lateral bud, so "
          "branching clusters at the end of each year's growth (strong in oak). 0 = a bud on every node"),
    P("buds", "branching_angle", 45.0, lo=5, hi=90, unit="deg",
      doc="Angle of a lateral bud to the internode it sits on"),
    P("buds", "phyllotaxis", 137.5, lo=0, hi=360, unit="deg",
      doc="Rotation between successive lateral buds along an axis"),
    P("buds", "light_weight", 0.2, lo=0, hi=3, doc="xi: pull of each new internode toward the best light"),
    P("buds", "tropism", 0.1, lo=-3, hi=3,
      doc="eta: pull of each new internode toward its set point (positive) or away from it (negative)"),
    P("buds", "axis_tropism", [], "list",
      doc="With axis categories: tropism (eta) for trunk, branch and twig shoots, e.g. "
          "[0.25, 0.25, 1.5] for twigs that turn at once to their set point and hang (the "
          "pendulous twigs of birch). [] = tropism for all"),
    P("buds", "axis_height_limit", [], "list",
      doc="With axis categories: how strongly max_height shortens trunk, branch and twig "
          "shoots (1 = by 1 - height / max_height, 0 = not at all), e.g. [1, 0.3, 0.3] for a "
          "leader that slows near its height while the upper limbs still grow long, so an old "
          "crown fills out at the top instead of tapering to a cone. [] = 1 for all"),
    P("buds", "axis_lateral_buds", [], "list",
      doc="With axis categories: lateral_buds for trunk, branch and twig shoots (how many of a "
          "season's last nodes carry a lateral bud; 0 = every node), e.g. [1, 3, 3] for a sparse "
          "trunk and twiggy limbs. [] = lateral_buds for all"),
    P("buds", "axis_angle_rate", 0.0, lo=0, hi=20, unit="deg/year",
      doc="With axis categories: a branch or twig's set point sinks from its axis_angle by this much "
          "for each season of the axis's age, up to 150 degrees (the gravitropic set point changes "
          "with development; Digby and Firn 1995), so limbs rise from the trunk and arch over. 0 = fixed"),
    P("buds", "shoot_wander", 0.0, lo=0, hi=60, unit="deg",
      doc="Each season's shoot sets off askew of the way its axis was going, by a seeded angle of "
          "this typical size (Rayleigh), so limbs bend from year to year instead of running "
          "straight to their set point. With axis categories the trunk is spared. 0 = off"),
    P("buds", "shoot_kink", 0.0, lo=0, hi=60, unit="deg",
      doc="Each season's shoot sets off askew by a seeded angle of this typical size (Rayleigh), "
          "but unlike shoot_wander the next season's shoot sets off from the axis's course, not "
          "from the askew shoot: an angular kink at each season's start with no drift (a "
          "sympodial zigzag), large some seasons and slight in others. Trunk spared with axis "
          "categories. 0 = off"),
    P("buds", "shoot_kink_alternate", False, "bool",
      doc="Kinks alternate side season by season (a zigzag in one plane, as when each season's "
          "shoot grows from the last season's uppermost lateral bud) instead of a random side"),
    P("buds", "lateral_angle", 0.0, lo=0, hi=120, unit="deg",
      doc="Gravitropic set point of side shoots, from vertical; the main stem's is always up. "
          "0 = every shoot is pulled straight up"),
    # architecture ----------------------------------------------------------
    P("architecture", "branch_angle", {"mean": 48.0, "var": 12.0}, "dict", unit="deg",
      doc="Minimum divergence between a lateral and its sibling continuation"),
    P("architecture", "branch_angle_max", 0.0, lo=0, hi=175, unit="deg",
      doc="Largest divergence a new side branch may take from its parent's continuation; stops side "
          "branches sprouting backwards toward the trunk. 0 = no limit"),
    P("architecture", "max_order", 4, "int", lo=0, hi=12, doc="Branches above this order are pruned at extraction"),
    P("architecture", "max_unbranched", 0.0, lo=0, hi=30, unit="m",
      doc="Longest a 10 cm thick limb may grow past its last real fork; thicker limbs may run further, "
          "as diameter^(2/3) (elastic similarity). An overlong tip stops until the limb forks, which "
          "stops whips. The main stem is exempt. 0 = off"),
    P("architecture", "bole_height", 0.0, lo=0, hi=40, unit="m",
      doc="Clear trunk below the first limb at reference_age, scaled with age like height. As the "
          "tree grows, limbs leaving the trunk below this line are shed (crown lifting). 0 = off"),
    P("architecture", "min_radius_for_mesh", 0.04, lo=0, hi=2, unit="m",
      doc="Mesh-order branches thinner than this at their base become curves"),
    # radii -----------------------------------------------------------------
    P("radii", "pipe_exponent", 2.3, lo=1.5, hi=3.0, doc="r_parent^n = sum r_child^n"),
    P("radii", "ring_area", 0.0, lo=0, hi=1e-4, unit="m^2",
      doc="Bud model: wood area added per tip-year carried (Pressler's law), on top of the shoot's "
          "own tip_radius; 0 keeps the pipe model and its exponent"),
    P("radii", "buckling_safety", 0.0, lo=0, hi=10,
      doc="Bud model with ring_area: the stem is at least as thick as a column that stands "
          "under its own weight with this safety factor over Greenhill's buckling height "
          "(elastic similarity, McMahon 1973), so a young tree with few tips is not too slender. "
          "0 = off"),
    P("radii", "tip_radius", 0.01, lo=0.0005, hi=0.1, unit="m", doc="Radius of every terminal node"),
    P("radii", "trunk_flare", {"amount": 0.4, "height": 0.08}, "dict",
      doc="Base flare: amount (x radius) over height (fraction of tree height)"),
    P("radii", "junction_swell", 1.15, lo=1.0, hi=2.0, doc="Radius multiplier at bifurcations"),
    P("radii", "trunk_thickness", 1.0, lo=0.3, hi=3.0,
      doc="Trunk radius multiplier: full strength at the base, fading out toward the twigs"),
    # refinement ------------------------------------------------------------
    P("refinement", "smoothing", 0.5, lo=0, hi=1, doc="Chain smoothing before bending (removes colonization zig-zag)"),
    P("refinement", "gravity_droop", 0.45, lo=0, hi=3, doc="Sag scaled by downstreamMass"),
    P("refinement", "droop_model", "relative", "str", choices=("relative", "elastic"),
      doc="'relative': sag scaled to the tree's own most-loaded wood; 'elastic': beam bending in "
          "absolute units (gravity_droop 1 = green oak), so thick limbs hold themselves up"),
    P("refinement", "phototropism", 0.2, lo=0, hi=2, doc="Bend toward the local light direction"),
    P("refinement", "noise", {"amplitude": 0.08, "frequency": 2.0}, "dict",
      doc="Low-amplitude per-node direction noise"),
    # light -----------------------------------------------------------------
    P("light", "shed_threshold", 0.15, lo=0, hi=1, doc="Branches whose best tip exposure falls below this are shed"),
    P("light", "grid_resolution", 64, "int", lo=8, hi=256, doc="Voxels along the longest axis"),
    P("light", "foliage_density", 2.0, lo=0, hi=20,
      doc="Optical depth contributed per growing tip, per cubic metre of voxel"),
    P("light", "sky_bias", 1.5, lo=0, hi=8, doc="Exponent on cos(zenith): higher = overhead light dominates"),
    P("light", "ray_count", 24, "int", lo=4, hi=128, doc="Hemisphere directions per exposure sample"),
    P("light", "epoch_years", 5.0, lo=0.5, hi=50, unit="years", doc="Light field rebuild + shed interval"),
    P("light", "stub_nodes", 2, "int", lo=0, hi=10, doc="Nodes kept as dead stubs when a branch is shed"),
    P("light", "prune_share", 0.0, lo=0, hi=0.5,
      doc="Self-pruning: a side branch carrying less than this share of its strongest sibling's tips "
          "is shed once it is prune_age old. Leaves long runs between real forks. 0 = off"),
    P("light", "prune_max_diameter", 0.0, lo=0, hi=1.0, unit="m",
      doc="Only side branches thinner than this (pipe-model diameter) are self-pruned; big limbs "
          "are left to light shedding. 0 = no limit"),
    P("light", "prune_age", 10.0, lo=1, hi=100, unit="years",
      doc="Side branches younger than this are never self-pruned (keeps the twig clumps at the edge)"),
    # geometry --------------------------------------------------------------
    P("geometry", "mesh_orders", [0, 1], "list", doc="Branch orders swept as meshes; others become BasisCurves"),
    P("geometry", "radial_segments", {"min": 6, "max": 24}, "dict", doc="Adaptive ring resolution"),
    P("geometry", "cluster_twigs", 0, "int", lo=0, hi=20,
      doc="Short twigs fanned around every live branch tip, finer than the simulation resolves "
          "(the tufts at the end of each year's shoots). 0 = off"),
    P("geometry", "cluster_length", 0.25, lo=0.02, hi=2, unit="m", doc="Mean length of a cluster twig"),
    P("geometry", "cluster_spread", 35.0, lo=0, hi=90, unit="deg",
      doc="Half-angle of the cone the cluster twigs fan out in, around the branch tip's direction"),
    # materials -------------------------------------------------------------
    P("materials", "order_ranges", [[0, 1, "bark_mature"], [2, 12, "bark_young"]], "list",
      doc="[min_order, max_order, material] triples"),
    # age_response ----------------------------------------------------------
    P("age_response", "height", [[0, 0.1], [0.3, 0.7], [1, 1.0]], "curve"),
    P("age_response", "trunk_radius", [[0, 0.05], [1, 1.0]], "curve"),
    P("age_response", "crown_flatten", [[0, 0.0], [1, 0.6]], "curve"),
    P("age_response", "apical_dominance", [[0, 1.0], [1, 0.3]], "curve"),
    P("age_response", "shed_threshold", [[0, 0.05], [1, 0.3]], "curve"),
    P("age_response", "reiteration", [[0, 0.0], [0.8, 0.4]], "curve"),
]

GROUPS = list(dict.fromkeys(p.group for p in SCHEMA))

# Which stage each group invalidates (see design doc §8 Caching).
STAGE_GROUPS = {
    "skeleton": ["meta", "envelope", "growth", "buds", "light", "architecture", "age_response"],
    "radii": ["radii", "refinement"],
    "geometry": ["geometry", "materials"],
}


class SchemaError(ValueError):
    pass


def defaults() -> dict:
    out: dict = {g: {} for g in GROUPS}
    for p in SCHEMA:
        out[p.group][p.name] = copy.deepcopy(p.default)
    return out


def _check(p: Param, v: Any, where: str) -> Any:
    if p.kind in ("float", "int"):
        if not isinstance(v, (int, float)) or isinstance(v, bool):
            raise SchemaError(f"{where}: expected number, got {v!r}")
        v = int(v) if p.kind == "int" else float(v)
        if p.lo is not None and v < p.lo or p.hi is not None and v > p.hi:
            raise SchemaError(f"{where}: {v} outside [{p.lo}, {p.hi}]")
    elif p.kind == "str":
        if not isinstance(v, str):
            raise SchemaError(f"{where}: expected string")
        if p.choices and v not in p.choices:
            raise SchemaError(f"{where}: {v!r} not in {p.choices}")
    elif p.kind == "curve":
        try:
            pts = [(float(a), float(b)) for a, b in v]
        except Exception as e:  # noqa: BLE001
            raise SchemaError(f"{where}: curve must be [[x, y], ...]") from e
        if len(pts) < 1 or any(pts[i + 1][0] < pts[i][0] for i in range(len(pts) - 1)):
            raise SchemaError(f"{where}: curve x values must be ascending")
        v = [list(q) for q in pts]
    elif p.kind == "bool":
        if not isinstance(v, bool):
            raise SchemaError(f"{where}: expected true or false")
    elif p.kind == "dict":
        if not isinstance(v, dict):
            raise SchemaError(f"{where}: expected table")
        merged = copy.deepcopy(p.default)
        unknown = set(v) - set(merged)
        if unknown:
            raise SchemaError(f"{where}: unknown keys {sorted(unknown)}")
        merged.update({k: float(x) for k, x in v.items()})
        v = merged
    return v


def validate(raw: dict, source: str = "<dict>") -> dict:
    by_key = {(p.group, p.name): p for p in SCHEMA}
    out = defaults()
    for group, table in raw.items():
        if group not in out:
            raise SchemaError(f"{source}: unknown group [{group}]")
        if not isinstance(table, dict):
            raise SchemaError(f"{source}: [{group}] must be a table")
        for name, v in table.items():
            p = by_key.get((group, name))
            if p is None:
                raise SchemaError(f"{source}: unknown parameter {group}.{name}")
            out[group][name] = _check(p, v, f"{source}: {group}.{name}")
    return out


def load_species(path: str | Path) -> dict:
    path = Path(path)
    with path.open("rb") as f:
        return validate(tomllib.load(f), str(path))


def group_hash(params: dict, groups: list[str], extra: Any = None) -> str:
    blob = json.dumps({"p": {g: params[g] for g in groups}, "x": extra}, sort_keys=True, default=str)
    return hashlib.sha1(blob.encode()).hexdigest()[:16]


# --------------------------------------------------------------------------- scene
@dataclass
class Neighbour:
    kind: str                      # capsule | box | sphere
    a: tuple[float, float, float]  # capsule p0 / box centre / sphere centre
    b: tuple[float, float, float] = (0.0, 0.0, 0.0)  # capsule p1 / box half-size
    radius: float = 1.0
    density: float = 1.5           # optical depth per metre
    age_scaled: bool = False       # scale height with the tree's height curve (same-age stand)


@dataclass
class Scene:
    name: str = "open_field"
    neighbours: list[Neighbour] = field(default_factory=list)


def load_scene(path: str | Path | None) -> Scene:
    if path is None:
        return Scene()
    path = Path(path)
    with path.open("rb") as f:
        raw = tomllib.load(f)
    sc = Scene(name=raw.get("name", path.stem))
    for i, n in enumerate(raw.get("neighbour", [])):
        kind = n.get("type")
        where = f"{path}: neighbour[{i}]"
        common = dict(density=float(n.get("density", 1.5)), age_scaled=bool(n.get("age_scaled", False)))
        if kind == "capsule":
            sc.neighbours.append(Neighbour("capsule", tuple(n["p0"]), tuple(n["p1"]), float(n["radius"]), **common))
        elif kind == "sphere":
            sc.neighbours.append(Neighbour("sphere", tuple(n["center"]), radius=float(n["radius"]), **common))
        elif kind == "box":
            sc.neighbours.append(Neighbour("box", tuple(n["center"]), tuple(v / 2 for v in n["size"]), **common))
        else:
            raise SchemaError(f"{where}: type must be capsule | box | sphere")
    return sc


def scene_key(scene: Scene) -> Any:
    return [(n.kind, n.a, n.b, n.radius, n.density, n.age_scaled) for n in scene.neighbours]
