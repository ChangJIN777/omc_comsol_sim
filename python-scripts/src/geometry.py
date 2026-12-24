"""Geometry mapping and feasibility checks for the 1D diamond OMC unit cell.

Design variables (normalized u in [0,1]) -> physical parameters (meters).
Rectangular cross-section nanobeam (width w, thickness t) with one elliptical
hole per period a (semi-axes hx along beam axis z, hy along width y).

Keep this module dependency-light (stdlib + PyYAML) so it can be imported by
every backend (MPB, COMSOL, surrogate) and by the optimizer.
"""
from __future__ import annotations

import os
from dataclasses import dataclass, asdict
from typing import Dict, List

import yaml

_CFG_DIR = os.path.join(os.path.dirname(__file__), "..", "configs")

# Order of the optimizer's normalized vector u.
# u[4] = t (thickness) added in campaign 2; old 4-D results use u4=0 → t=t_min.
VARS: List[str] = ["a", "w", "hx", "hy", "t"]

# Cell types. "hole" is the original elliptical-hole cell; every function below
# defaults to it, so existing callers are unchanged. "rib" is the spine +
# centred-rib cell of comsol/build_omc_unitcell_rib.m. "rib2" is the
# elliptical edge-notch cell of comsol/omc_unitcell_rib2.mph
# (comsol/omc_mechanical_livelink_rib2.m), mechanics only.
CELLTYPES = ("hole", "rib", "rib2")

# Rib parameters in canonical order. These ARE the global parameter names of
# comsol/omc_unitcell_rib.mph. NOTE the clash with the hole cell: for the rib,
# t is the RIB WIDTH along the beam and th is the slab thickness (hole cell: t
# is the thickness). The searched subset (bounds.yaml: rib.variables) keeps
# this order, which is the order of the optimizer's u for celltype "rib".
RIB_PARAMS: List[str] = ["a", "w", "t", "s", "th", "r1", "r2"]

# Rib2 parameters in canonical order: the global parameter names of
# comsol/omc_unitcell_rib2.mph. The SAME names as the hole cell (t = slab
# thickness), but hx, hy describe the half-elliptical notches centred ON the
# two side walls y = +-w/2: hy is the notch DEPTH from the wall, 2*hx the
# notch opening at the wall. The order mirrors VARS (a, w, hx, hy, t), so a
# searched t comes last, as for the hole cell. The searched subset
# (bounds.yaml: rib2.variables) keeps this order = the order of u.
RIB2_PARAMS: List[str] = ["a", "w", "hx", "hy", "t"]
# Cell types whose parameters come from a bounds.yaml section with
# `variables` / `fixed` / `fabrication` (the hole cell uses the top level).
CELL_PARAMS = {"rib": RIB_PARAMS, "rib2": RIB2_PARAMS}

# Cross-sections (config key `xsect`, both cell types).
#   "rect"   vertical walls, flat underside: the slab only.
#   "wedge"  the slab plus a triangular underside, as left by an angled etch.
# Wedge definition, taken from comsol/omc_unitcell_iso.mph (Polygon 1:
# (-t/2, +w/2), (-t/2, -w/2), (-t/2 - w/2/sqrt(3), 0), extruded along the beam)
# and scripts/run_opt_comsol.py:_draw_cross_section: an isosceles triangle
# whose base is the bottom face of the slab over the full width b of the
# strip, base angles WEDGE_ANGLE_DEG = 30 deg (apex angle 120 deg), so the
# apex lies b/2*tan(30 deg) = b/(2*sqrt(3)) below the slab. Holes are cut
# vertically through slab and wedge.
#   hole cell: one prism along the beam, b = beam width w (unchanged; the
#              hole has no fillets and its template is a binary .mph).
#   rib cell : the angled-etch "roof" of the FILLETED outline. Under a point
#              p of the cell the wedge is d(p)*tan(30 deg) deep, d(p) = the
#              in-plane distance from p to the filleted outline (neighbouring
#              cells included). rib_roof_distance gives d in closed form:
#                straight strip of width b  -> the triangle above (spine
#                                              b = s, rib arm b = t)
#                tip edge                   -> a hip plane, d = w/2 - |y|
#                tip fillet (convex, r2)    -> a cone, d = r2 - rho, rho from
#                                              the arc centre (apex below it)
#                root fillet (concave, r1) and the whole rib/spine junction
#                                           -> a cone, d = rho - r1, rho from
#                                              the arc centre, so the wedge is
#                                              DEEPEST under the junction
#                                              centre, not under a centreline
XSECTS = ("rect", "wedge")
DEFAULT_XSECT = "rect"
WEDGE_ANGLE_DEG = 30.0


def resolve_xsect(xsect=None) -> str:
    """Validated cross-section name; None means DEFAULT_XSECT ("rect")."""
    xsect = DEFAULT_XSECT if xsect is None else xsect
    if xsect not in XSECTS:
        raise ValueError(f"unknown xsect {xsect!r}; expected one of {XSECTS}")
    return xsect


def wedge_depth(width: float, angle_deg: float = WEDGE_ANGLE_DEG) -> float:
    """Depth of the wedge apex below the slab for a strip of this width."""
    import math
    return 0.5 * width * math.tan(math.radians(angle_deg))


def rib_roof_distance(g, z: float, y: float) -> float:
    """In-plane distance d [m] from a point to the filleted rib outline.

    z: along the beam, from the centre of a rib (any period); y: across.
    Positive inside the cell, <= 0 on or outside its outline. With
      u = t/2 - |z|   (signed distance to the rib flank line)
      v = s/2 - |y|   (signed distance to the spine edge line)
      f = w/2 - |y|   (signed distance to the tip line)
    the outline is: spine edge, concave root arc (radius r1, centre at
    u = v = -r1, in the air), flank, convex tip arc (radius r2, centre at
    u = f = r2, in the diamond), tip edge. Then
      g = hypot(max(u + r1, 0), max(v + r1, 0)) - r1   spine / root / flank
      d = min(g, f)                                    ... and the tip edge
      d = r2 - hypot(r2 - u, r2 - f)                   in the tip corner
                                                       (0 <= u < r2, f < r2)
    Valid for cells that pass _check_rib_feasibility (the root and the tip
    fillets do not meet).
    """
    import math
    z = (z + g.a / 2.0) % g.a - g.a / 2.0          # periodic: nearest rib
    u = g.t / 2.0 - abs(z)
    v = g.s / 2.0 - abs(y)
    f = g.w / 2.0 - abs(y)
    if 0.0 <= u < g.r2 and f < g.r2:
        return g.r2 - math.hypot(g.r2 - u, g.r2 - f)
    return min(math.hypot(max(u + g.r1, 0.0), max(v + g.r1, 0.0)) - g.r1, f)


def rib_wedge_depth(g, z: float, y: float,
                    angle_deg: float = WEDGE_ANGLE_DEG) -> float:
    """Depth [m] of the rib wedge below the slab at (z, y); 0 outside."""
    import math
    return max(rib_roof_distance(g, z, y), 0.0) * math.tan(math.radians(angle_deg))


def wedge_depths(g) -> Dict[str, float]:
    """Characteristic wedge depths [m] of a cell (see XSECTS above).

    hole: {"beam"}. rib: "spine" and "rib" are the depths under the two
    centrelines away from the junction and the tip (the apexes of the plain
    triangles), "junction" the depth under the junction centre, and "max"
    the deepest point of the cell (the junction, cut by the tip plane if the
    rib is very short).
    """
    if getattr(g, "celltype", "hole") == "rib":
        junction = rib_wedge_depth(g, 0.0, 0.0)
        return {"spine": wedge_depth(g.s),
                "rib": rib_wedge_depth(g, 0.0, (g.s / 2.0 + g.r1 + g.w / 2.0
                                                - g.r2) / 2.0),
                "junction": junction, "max": junction}
    return {"beam": wedge_depth(g.w)}


def z_mirror_symmetric(xsect=None) -> bool:
    """Does the cell have a mid-thickness mirror plane? (rect yes, wedge no).

    OPTICS ONLY: when it does, every optical engine keeps one thickness-parity
    family (TE-like = in-plane E even); when it does not, all modes are kept.
    Mechanics always uses the full thickness and all modes.
    """
    return resolve_xsect(xsect) == "rect"


# Crystal rotation of the rib cell about the slab normal (rib.rxtal_deg;
# P.rxtal of omc-comsol-chang): 0 = beam along <100>, 45 = beam along <110>.
# Mechanics only. The templates model the y >= 0 half with a y = 0 mirror,
# which a cubic crystal keeps only at multiples of 45 deg.
RXTAL_ALLOWED_DEG = (0.0, 45.0)


def resolve_rxtal(rxtal_deg=None) -> float:
    """Validated crystal rotation in degrees: 0.0 or 45.0; None means 0.

    The angle is reduced modulo 90 (the cubic crystal repeats every 90 deg
    about a cube axis), so 90, 180 and -90 give 0.0 and -45, 135 give 45.0.
    Any other angle raises ValueError: it couples normal and shear strain
    across the y = 0 plane (gCrot != 0), so the y-even / y-odd split of the
    half model (sym1 / as1) would be wrong.
    """
    import math
    if rxtal_deg is None:
        return 0.0
    try:
        r = float(rxtal_deg)
    except (TypeError, ValueError):
        raise ValueError(f"rxtal_deg must be a number, got {rxtal_deg!r}")
    if not math.isfinite(r):
        raise ValueError(f"rxtal_deg must be finite, got {rxtal_deg!r}")
    m = r % 90.0
    tol = 1e-9
    if m < tol or 90.0 - m < tol:
        return 0.0
    if abs(m - 45.0) < tol:
        return 45.0
    raise ValueError(
        f"rxtal_deg = {rxtal_deg!r} is not a multiple of 45 deg: a cubic "
        "crystal rotated by any other angle about the slab normal has no "
        "y = 0 mirror plane, and the rib templates model the y >= 0 half "
        f"with that mirror. Allowed (mod 90): {RXTAL_ALLOWED_DEG}.")


_MATERIALS = os.path.join(_CFG_DIR, "materials.yaml")


def diamond_index(path: str | None = None) -> float:
    """Diamond refractive index of every optical engine (materials.yaml)."""
    with open(path or _MATERIALS) as fh:
        return float(yaml.safe_load(fh)["diamond"]["refractive_index_1550nm"])


def diamond_elastic(path: str | None = None) -> Dict[str, float]:
    """Cubic diamond elastic constants of materials.yaml (crystal axes).

    Returns {"C11_GPa", "C12_GPa", "C44_GPa", "density_kg_m3"} as floats.
    Used by comsol_client.set_cubic_elasticity (hole and rib2 cells).
    """
    with open(path or _MATERIALS) as fh:
        d = yaml.safe_load(fh)["diamond"]
    c = d["stiffness_GPa"]
    return {"C11_GPa": float(c["C11"]), "C12_GPa": float(c["C12"]),
            "C44_GPa": float(c["C44"]),
            "density_kg_m3": float(d["density_kg_m3"])}


def load_bounds(path: str | None = None) -> dict:
    path = path or os.path.join(_CFG_DIR, "bounds.yaml")
    with open(path) as fh:
        return yaml.safe_load(fh)


@dataclass
class Geometry:
    a: float        # lattice constant [m]
    w: float        # beam width [m]
    t: float        # beam thickness [m]
    hx: float       # hole semi-axis along beam axis z [m]
    hy: float       # hole semi-axis along width y [m]

    celltype = "hole"   # class attribute (not a dataclass field, not in as_dict)

    def as_dict(self) -> Dict[str, float]:
        return asdict(self)


@dataclass
class RibGeometry:
    """Spine + centred-rib cell of comsol/build_omc_unitcell_rib.m (meters).

    Field names are the template's global parameter names, so as_dict() is sent
    to COMSOL as is. Unlike Geometry, t is the rib width and th the thickness.
    """
    a: float        # period along the beam axis z (cell width) [m]
    w: float        # rib tip-to-tip width along y, = 2L [m]
    t: float        # rib width along the beam axis z [m]  (NOT the thickness)
    s: float        # spine width along y, full width [m]
    th: float       # slab thickness along x [m]
    r1: float       # concave rib/spine (root) fillet radius, > 0 [m]
    r2: float       # convex rib-tip fillet radius, > 0 [m]

    celltype = "rib"    # class attribute (not a dataclass field, not in as_dict)

    def as_dict(self) -> Dict[str, float]:
        return asdict(self)


@dataclass
class Rib2Geometry:
    """Elliptical edge-notch cell of comsol/omc_unitcell_rib2.mph (meters).

    A beam of full outer width w and thickness t with one half-elliptical
    notch per period on EACH side wall, centred on the wall (y = +-w/2) at
    z = 0. Field names are the template's global parameters (as_dict() is
    sent to COMSOL as is); they are the hole cell's names, with another
    meaning of hx and hy (see RIB2_PARAMS).
    """
    a: float        # period along the beam axis z [m]
    w: float        # full outer width along y, tooth tip to tooth tip [m]
    t: float        # slab thickness along x [m] (as the hole cell)
    hx: float       # notch semi-axis along z; notch opening at the wall = 2*hx [m]
    hy: float       # notch semi-axis along y = notch depth from each wall [m]

    celltype = "rib2"   # class attribute (not a dataclass field, not in as_dict)

    def as_dict(self) -> Dict[str, float]:
        return asdict(self)

    def derived(self) -> Dict[str, float]:
        """Record-only quantities [m]: solid core, tooth tip, notch opening,
        radius of curvature at the notch bottom (hx^2/hy)."""
        return dict(core_width=self.w - 2.0 * self.hy,
                    tooth_width=self.a - 2.0 * self.hx,
                    notch_opening=2.0 * self.hx,
                    notch_tip_radius=(self.hx ** 2 / self.hy if self.hy > 0
                                      else float("inf")))


CELL_CLASSES = {"rib": RibGeometry, "rib2": Rib2Geometry}


def _cell_cfg(bounds: dict, celltype: str = "rib") -> dict:
    if celltype not in bounds:
        raise KeyError(f"bounds have no {celltype!r} section (see configs/bounds.yaml)")
    return bounds[celltype]


def _rib_cfg(bounds: dict) -> dict:
    return _cell_cfg(bounds, "rib")


def search_vars(celltype: str, bounds: dict | None = None) -> List[str]:
    """Names of the searched variables of a rib-like cell type (CELL_PARAMS),
    in canonical order (= order of u).

    Every parameter must appear exactly once, either under
    <celltype>.variables ({min, max}, searched) or under <celltype>.fixed (a
    value in meters).
    """
    if celltype not in CELL_PARAMS:
        raise ValueError(f"unknown celltype {celltype!r}; expected one of "
                         f"{tuple(CELL_PARAMS)}")
    names_all = CELL_PARAMS[celltype]
    bounds = bounds or load_bounds()
    cell = _cell_cfg(bounds, celltype)
    variables = cell.get("variables") or {}
    fixed = cell.get("fixed") or {}
    unknown = [n for n in list(variables) + list(fixed) if n not in names_all]
    both = [n for n in names_all if n in variables and n in fixed]
    missing = [n for n in names_all if n not in variables and n not in fixed]
    if unknown or both or missing:
        raise ValueError(
            f"bounds {celltype!r} section: each of "
            f"{names_all} must be in exactly one of variables/fixed "
            f"(unknown: {unknown}, in both: {both}, missing: {missing})")
    return [n for n in names_all if n in variables]


def rib_search_vars(bounds: dict | None = None) -> List[str]:
    """Names of the searched rib variables, in RIB_PARAMS order (= order of u).

    Every rib parameter must appear exactly once, either under rib.variables
    ({min, max}, searched) or under rib.fixed (a value in meters).
    """
    return search_vars("rib", bounds)


def with_fixed(bounds: dict, celltype: str, **values) -> dict:
    """Copy of `bounds` with <celltype>.fixed[name] = value (meters).

    For run-config overrides of a fixed parameter (rib2: fixed_t). A name
    that is searched (under <celltype>.variables) or unknown is an error,
    as is a value that is not a positive finite number. `bounds` itself is
    not changed.
    """
    import copy
    import math
    if celltype not in CELL_PARAMS:
        raise ValueError(f"unknown celltype {celltype!r}")
    out = copy.deepcopy(bounds)
    cell = _cell_cfg(out, celltype)
    for name, val in values.items():
        if name not in CELL_PARAMS[celltype]:
            raise ValueError(f"{celltype}: unknown parameter {name!r}")
        if name in (cell.get("variables") or {}):
            raise ValueError(
                f"{celltype}: {name} is searched (bounds.yaml {celltype}.variables); "
                f"a fixed value for it would be ignored. Move {name} to "
                f"{celltype}.fixed or drop the override.")
        try:
            val = float(val)
        except (TypeError, ValueError):
            raise ValueError(f"{celltype}: fixed {name} must be a number in "
                             f"meters, got {val!r}")
        if not (math.isfinite(val) and val > 0):
            raise ValueError(f"{celltype}: fixed {name} must be > 0, got {val!r}")
        cell.setdefault("fixed", {})
        cell["fixed"] = dict(cell["fixed"] or {}, **{name: val})
    return out


def n_dim(celltype: str = "hole", bounds: dict | None = None) -> int:
    """Length of the optimizer's u for a cell type."""
    if celltype == "hole":
        return len(VARS)
    if celltype in CELL_PARAMS:
        return len(search_vars(celltype, bounds))
    raise ValueError(f"unknown celltype {celltype!r}; expected one of {CELLTYPES}")


def _rib_phys_to_u(params: dict, bounds: dict, celltype: str = "rib") -> list:
    v = _cell_cfg(bounds, celltype)["variables"]
    u = []
    for name in search_vars(celltype, bounds):
        lo, hi = float(v[name]["min"]), float(v[name]["max"])
        val = float(params.get(name, lo))
        u.append(min(1.0, max(0.0, (val - lo) / (hi - lo))))
    return u


def _u_to_rib_geometry(u, bounds: dict, celltype: str = "rib"):
    cell = _cell_cfg(bounds, celltype)
    names = search_vars(celltype, bounds)
    u = list(u)
    if len(u) != len(names):
        raise ValueError(f"expected {len(names)} {celltype} variables {names}, "
                         f"got {len(u)}")
    # float(): PyYAML reads an exponent without a decimal point (20e-9) as str
    phys = {name: float(val) for name, val in (cell.get("fixed") or {}).items()}
    for name, uu in zip(names, u):
        lo = float(cell["variables"][name]["min"])
        hi = float(cell["variables"][name]["max"])
        uu = min(1.0, max(0.0, float(uu)))
        phys[name] = lo + uu * (hi - lo)
    return CELL_CLASSES[celltype](**phys)


def _check_rib_feasibility(g: RibGeometry):
    """Can the template BUILD this cell? (ok, reasons), reasons 'GEOM_*: ...'.

    Geometric validity only: the rules in the header of
    comsol/build_omc_unitcell_rib.m (= checkRibGeometry in
    omc_mechanical_livelink_rib.m, validateRibParams.m for d = 0).
    Fabrication limits are separate: check_fabricability.
    """
    nm = 1e9
    reasons: List[str] = []
    for name, val in g.as_dict().items():
        if not val > 0:                       # also catches NaN
            reasons.append(f"GEOM_NONPOSITIVE: {name} = {val*nm:.1f} nm must be > 0")
    if reasons:
        return False, reasons
    if g.t >= g.a:
        reasons.append(f"GEOM_RIBS_MERGE: rib width t {g.t*nm:.0f} nm >= period a {g.a*nm:.0f} nm")
    if g.s >= g.w:
        reasons.append(f"GEOM_NO_RIB: spine s {g.s*nm:.0f} nm >= width w {g.w*nm:.0f} nm")
    if 2.0 * g.r2 >= g.t:
        reasons.append(f"GEOM_TIP_FILLET: 2*r2 {2*g.r2*nm:.0f} nm >= rib width t {g.t*nm:.0f} nm")
    if g.t + 2.0 * g.r1 >= g.a:
        reasons.append(f"GEOM_ROOT_FILLET: t + 2*r1 {(g.t + 2*g.r1)*nm:.0f} nm >= period a {g.a*nm:.0f} nm")
    if g.r1 + g.r2 >= (g.w - g.s) / 2.0:
        reasons.append(f"GEOM_FILLETS_MEET: r1 + r2 {(g.r1 + g.r2)*nm:.0f} nm >= rib arm "
                       f"(w - s)/2 {(g.w - g.s)/2*nm:.0f} nm")
    return (len(reasons) == 0), reasons


def _check_rib2_feasibility(g: Rib2Geometry):
    """Can omc_unitcell_rib2.mph BUILD this cell? (ok, reasons 'GEOM_*: ...').

    The template stores explicit face numbers (Symmetry / Antisymmetry on
    face 7, Floquet periodicity on faces 8, 9). They hold for the topology of
    the saved model, i.e. while the notches neither meet at y = 0 (2*hy < w)
    nor reach the periodic faces z = +-a/2 (2*hx < a). Fabrication limits
    (min core / tooth / opening) are separate: check_fabricability.
    """
    nm = 1e9
    reasons: List[str] = []
    for name, val in g.as_dict().items():
        if not val > 0:                       # also catches NaN
            reasons.append(f"GEOM_NONPOSITIVE: {name} = {val*nm:.1f} nm must be > 0")
    if reasons:
        return False, reasons
    if 2.0 * g.hy >= g.w:
        reasons.append(f"GEOM_CORE_CUT: notch depths 2*hy {2*g.hy*nm:.0f} nm >= "
                       f"width w {g.w*nm:.0f} nm (the notches cut the beam)")
    if 2.0 * g.hx >= g.a:
        reasons.append(f"GEOM_NOTCHES_MERGE: notch opening 2*hx {2*g.hx*nm:.0f} nm "
                       f">= period a {g.a*nm:.0f} nm (the notch reaches z = +-a/2)")
    return (len(reasons) == 0), reasons


def _rib2_fab_rules(g: Rib2Geometry):
    def ratio(num, den):
        return num / den if den > 0 else float("inf")
    d = g.derived()
    return [
        # code, description, value, threshold key, kind
        ("FAB_MIN_CORE", "core width w - 2*hy", d["core_width"], "min_feature", "min"),
        ("FAB_MIN_TOOTH", "tooth width a - 2*hx", d["tooth_width"], "min_feature", "min"),
        ("FAB_MIN_NOTCH_GAP", "notch opening 2*hx", d["notch_opening"], "min_gap", "min"),
        ("FAB_MIN_THICKNESS", "slab thickness t", g.t, "min_thickness", "min"),
        ("FAB_MIN_TIP_RADIUS", "notch-bottom radius hx^2/hy",
         d["notch_tip_radius"], "min_tip_radius", "min"),
        ("FAB_ETCH_ASPECT", "etch aspect ratio t/(2*hx)",
         ratio(g.t, d["notch_opening"]), "max_etch_aspect", "max"),
        ("FAB_TOOTH_SLENDERNESS", "tooth slenderness hy/(a - 2*hx)",
         ratio(g.hy, d["tooth_width"]), "max_tooth_slenderness", "max"),
    ]


def check_fabricability(g, bounds: dict | None = None):
    """Can the cell be FABRICATED? Returns (ok, failures); no solver needed.

    Separate from check_feasibility (can the template build it). Thresholds
    come from bounds.yaml rib.fabrication; a missing or null threshold disables
    its rule. Each failure is a dict(code, rule, value, limit, kind), with
    kind "min" (value must be >= limit) or "max" (value must be <= limit);
    lengths in meters, ratios dimensionless. Hole cells have no rules here
    (their min_feature rule lives in check_feasibility) and always pass.
    """
    bounds = bounds or load_bounds()
    celltype = getattr(g, "celltype", "hole")
    if celltype not in CELL_PARAMS:
        return True, []
    fab = _cell_cfg(bounds, celltype).get("fabrication") or {}
    if celltype == "rib2":
        return _apply_fab_rules(_rib2_fab_rules(g), fab)

    def ratio(num, den):
        return num / den if den > 0 else float("inf")

    arm = (g.w - g.s) / 2.0          # free-standing rib length beyond the spine
    gap = g.a - g.t                  # etched slot between neighbouring ribs
    rules = [
        # code, description, value, threshold key, kind
        ("FAB_MIN_RIB_WIDTH", "rib width t", g.t, "min_feature", "min"),
        ("FAB_MIN_SPINE_WIDTH", "spine width s", g.s, "min_feature", "min"),
        ("FAB_MIN_RIB_ARM", "rib arm (w - s)/2", arm, "min_feature", "min"),
        ("FAB_MIN_GAP", "air gap between ribs a - t", gap, "min_gap", "min"),
        ("FAB_MIN_THICKNESS", "slab thickness th", g.th, "min_thickness", "min"),
        ("FAB_ETCH_ASPECT", "etch aspect ratio th/(a - t)",
         ratio(g.th, gap), "max_etch_aspect", "max"),
        ("FAB_SOLID_ASPECT", "solid aspect ratio th/min(t, s)",
         ratio(g.th, min(g.t, g.s)), "max_solid_aspect", "max"),
        ("FAB_RIB_SLENDERNESS", "rib slenderness ((w - s)/2)/t",
         ratio(arm, g.t), "max_rib_slenderness", "max"),
        ("FAB_RIB_OVERHANG", "rib overhang ((w - s)/2)/th",
         ratio(arm, g.th), "max_rib_overhang", "max"),
        ("FAB_RELEASE_WIDTH", "widest strip to undercut max(t, s)",
         max(g.t, g.s), "max_release_width", "max"),
    ]
    return _apply_fab_rules(rules, fab)


def _apply_fab_rules(rules, fab):
    """(ok, failures) of rules [(code, rule, value, key, kind)] against the
    thresholds `fab` (a missing or null threshold disables its rule)."""
    failures = []
    for code, rule, value, key, kind in rules:
        limit = fab.get(key)
        if limit is None:
            continue
        limit = float(limit)
        bad = value < limit if kind == "min" else value > limit
        if bad or value != value:
            failures.append(dict(code=code, rule=rule, value=float(value),
                                 limit=limit, kind=kind))
    return (len(failures) == 0), failures


def fab_failure_text(failure: dict) -> str:
    """One-line text of a check_fabricability failure (for `reasons`)."""
    op = "<" if failure["kind"] == "min" else ">"
    return (f"{failure['code']}: {failure['rule']} = {failure['value']:.4g} "
            f"{op} limit {failure['limit']:.4g}")


def phys_to_u(params: dict, bounds: dict | None = None,
              celltype: str = "hole") -> list:
    """Convert physical params dict (meters) → normalized u in [0,1]^N.

    Uses the CURRENT bounds, so the result is always consistent with whatever
    bounds.yaml says right now — no migration needed when bounds change.
    Clips silently to [0,1] for params outside the current range.
    """
    bounds = bounds or load_bounds()
    if celltype in CELL_PARAMS:
        return _rib_phys_to_u(params, bounds, celltype)
    if celltype != "hole":
        raise ValueError(f"unknown celltype {celltype!r}; expected one of {CELLTYPES}")
    v = bounds["variables"]
    u = []
    for name in VARS:
        lo, hi = v[name]["min"], v[name]["max"]
        val = float(params.get(name, lo))
        u.append(min(1.0, max(0.0, (val - lo) / (hi - lo))))
    return u


def u_to_geometry(u, bounds: dict | None = None, celltype: str = "hole"):
    """Map normalized u in [0,1]^N -> Geometry (physical meters).

    Accepts 4-D (legacy, t fixed at t_min) or 5-D (t as free variable).

    celltype="rib" returns a RibGeometry instead; u then has one entry per
    searched rib variable (rib_search_vars), the rest come from rib.fixed.
    celltype="rib2" likewise returns a Rib2Geometry (bounds.yaml rib2).
    """
    bounds = bounds or load_bounds()
    if celltype in CELL_PARAMS:
        return _u_to_rib_geometry(u, bounds, celltype)
    if celltype != "hole":
        raise ValueError(f"unknown celltype {celltype!r}; expected one of {CELLTYPES}")
    v = bounds["variables"]

    u = list(u)
    if len(u) == 4 and "t" in v:
        u = u + [0.0]   # backward-compat: u4=0 → t = t_min (see bounds.yaml)
    if len(u) != len(VARS):
        raise ValueError(f"expected {len(VARS)} variables {VARS}, got {len(u)}")

    def lerp(name, uu):
        lo, hi = v[name]["min"], v[name]["max"]
        uu = min(1.0, max(0.0, float(uu)))
        return lo + uu * (hi - lo)

    phys = {name: lerp(name, uu) for name, uu in zip(VARS, u)}
    return Geometry(**phys)


def check_feasibility(g: Geometry, bounds: dict | None = None, xsect=None):
    """Return (ok: bool, reasons: list[str]). Cheap pre-simulation gate.

    Hole cell (Geometry): the min-feature rules below. Rib cell (RibGeometry):
    template validity only (_check_rib_feasibility); its fabrication limits
    are in check_fabricability.

    xsect="wedge" adds what the wedge needs:
      hole: WEDGE_HOLE_BLIND. The hole cutter of comsol/omc_unitcell_iso.mph
            is 3*t long, centred on the slab, so it reaches 1.5*t below the
            mid-plane; the wedge apex is t/2 + w/(2*sqrt(3)) below it. The
            hole goes through (as it does in the Tidy3D model) only if
            t >= w/(2*sqrt(3)).
      rib : nothing more. The roof (rib_roof_distance) follows from s, t, w,
            r1, r2 and exists for every cell that passes the rules of the
            rectangular template; the air half-disk of the wedge template
            is centred on the mid-depth of the beam (slab + wedge) and its
            radius grows with the wedge depth.
    """
    xsect = resolve_xsect(xsect)
    if getattr(g, "celltype", "hole") == "rib":
        return _check_rib_feasibility(g)
    if getattr(g, "celltype", "hole") == "rib2":
        if xsect != "rect":
            raise ValueError(f"rib2: xsect {xsect!r} is not available; there is "
                             "no rib2 wedge template (rect only)")
        return _check_rib2_feasibility(g)
    bounds = bounds or load_bounds()
    f = bounds["feasibility"]
    reasons: List[str] = []

    # Single absolute minimum-feature-size rule (2026-07-02): the remaining
    # solid material — sidewall (w/2 - hy) and bridge (a - 2*hx) — must each
    # be at least min_feature. Replaces the old mix of a generic f_min check,
    # separate min_sidewall/min_bridge values, and percentage-based
    # hy_frac_max/hx_frac_max caps, which could disagree with each other and
    # made it hard to reason about what the actual minimum feature was for a
    # given geometry (a % of a shrinking w is not a fixed nm value).
    #
    # Rule changed 2026-12-02 (user request, applied as written):
    #     w - hy >= 2 * min_feature      (was w/2 - hy >= min_feature)
    #     a - hx >= min_feature          (was a - 2*hx >= min_feature)
    # hx and hy are still SEMI-axes in every solver (the hole is 2*hx by 2*hy),
    # so this rule passes cells whose hole is wider than the beam
    # (2*hy > w, the beam is cut in two) or whose holes overlap (2*hx > a).
    # The user chose this over keeping the old rule (which is the same rule
    # applied to the full hole widths 2*hy, 2*hx).
    min_feature = f["min_feature"]
    side = g.w - g.hy
    bridge = g.a - g.hx
    if side < 2.0 * min_feature:
        reasons.append(f"sidewall w - hy {side*1e9:.0f} nm < 2*min_feature "
                       f"{2*min_feature*1e9:.0f} nm")
    if bridge < min_feature:
        reasons.append(f"bridge a - hx {bridge*1e9:.0f} nm < min_feature "
                       f"{min_feature*1e9:.0f} nm")
    if xsect == "wedge" and g.t < wedge_depth(g.w):
        reasons.append(
            f"WEDGE_HOLE_BLIND: thickness t {g.t*1e9:.0f} nm < wedge depth "
            f"w/(2*sqrt(3)) {wedge_depth(g.w)*1e9:.0f} nm, the hole would not "
            "go through the wedge")

    return (len(reasons) == 0), reasons


def rib2_outline(g, n_periods: int = 3, n_arc: int = 48):
    """Closed top-view outline (z, y) [m] of n_periods rib2 cells, centred.

    Returns two lists (z, y): the upper edge from left to right (flat at
    y = w/2, an elliptical notch of depth hy and half-opening hx per period),
    then the mirrored lower edge from right to left. Pure Python, for the
    loop's drawings and the tests.
    """
    import math
    z0 = -n_periods * g.a / 2.0
    top = [(z0, g.w / 2.0)]
    for i in range(n_periods):
        zc = z0 + (i + 0.5) * g.a
        for j in range(n_arc + 1):                 # notch, from -hx to +hx
            th = math.pi * (1.0 - j / n_arc)
            top.append((zc + g.hx * math.cos(th),
                        g.w / 2.0 - g.hy * math.sin(th)))
    top.append((-z0, g.w / 2.0))
    pts = top + [(z, -y) for z, y in reversed(top)]
    pts.append(pts[0])                             # closed
    return [p[0] for p in pts], [p[1] for p in pts]


def filling_fraction(g: Geometry) -> float:
    """Air fraction of the hole within the cell footprint (rough, 2D in-plane)."""
    import math
    cell_area = g.a * g.w
    hole_area = math.pi * g.hx * g.hy
    return hole_area / cell_area


if __name__ == "__main__":
    g = u_to_geometry([0.5, 0.5, 0.5, 0.5])
    ok, why = check_feasibility(g)
    print("geometry:", {k: f"{v*1e9:.1f} nm" for k, v in g.as_dict().items()})
    print("feasible:", ok, why)
    print(f"air fill fraction: {filling_fraction(g):.3f}")
