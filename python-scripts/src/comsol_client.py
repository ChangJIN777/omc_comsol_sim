"""Shared COMSOL/MPh client singleton.

Both acoustic_comsol and optical_comsol import from here so the whole Python
process shares ONE COMSOL instance and ONE loaded model.
"""
from __future__ import annotations

import os

try:
    import mph
    _HAVE_MPH = True
except Exception:
    _HAVE_MPH = False

_client = None
_model = None
_model_path = None
_released = False


def have_mph() -> bool:
    return _HAVE_MPH


def get_client():
    global _client
    if not _HAVE_MPH:
        raise RuntimeError("MPh not installed. Run: pip install MPh")
    if _client is None:
        if _released:
            raise RuntimeError(
                "the COMSOL session of this process was released "
                "(comsol_client.release_client); start a new Python process "
                "for more COMSOL work")
        _client = mph.start()
    return _client


def session_active() -> bool:
    """True while this process holds a COMSOL session (and so licences)."""
    return _client is not None


def get_model(template: str):
    """Return a loaded mph.Model, reloading only when the path changes."""
    global _model, _model_path
    client = get_client()
    if _model is None or _model_path != template:
        if _model is not None:
            try:
                client.remove(_model)
            except Exception:
                pass
        _model = client.load(template)
        _model_path = template
    return _model


def release_model():
    """Unload the current model (e.g. to force a reload after template rebuild)."""
    global _model, _model_path
    if _model is not None and _client is not None:
        try:
            _client.remove(_model)
        except Exception:
            pass
    _model = None
    _model_path = None


def release_client() -> bool:
    """End the COMSOL session of this process so its licences are returned.

    Unloads every model, disconnects the client and stops the local COMSOL
    server that mph.start() launched. Call it when no more COMSOL work is
    queued (scripts/run_batch_rib.py does, in a finally block): MPh would
    otherwise keep the session, and the seats, until the interpreter exits.

    Returns True if a session was open. Never raises, and calling it without
    a session (or twice) does nothing. A released session is not restarted:
    get_client() raises afterwards.

    With MPh's stand-alone client (mph.option('session', 'stand-alone')) there
    is no server to stop; the module seats go back when the models are
    cleared, the COMSOL seat when the process exits.
    """
    global _client, _released
    release_model()
    if _client is None:
        return False
    client, _client = _client, None
    _released = True
    try:
        client.clear()
    except Exception:
        pass
    try:
        if getattr(client, "port", None):
            client.disconnect()
    except Exception:
        pass
    try:
        import mph.session as _session
        server = getattr(_session, "server", None)
        if server is not None and server.running():
            server.stop()
    except Exception:
        pass
    return True


# One template per cell type (geometry.CELLTYPES) and cross-section
# (geometry.XSECTS). Checked against the .mph contents (dmodel.xml):
#   omc_unitcell.mph      Block(t, w, a) minus the scaled hole cylinder: a
#                         clean RECTANGULAR beam.
#   omc_unitcell_iso.mph  the same plus Polygon 1 / Extrude 1, the triangular
#                         WEDGE under the slab. ("iso" = the isotropic
#                         elasticity both hole templates are SAVED with,
#                         E = 1050 GPa, nu = 0.1; the hole pipeline replaces
#                         it with the cubic tensor at run time by default,
#                         set_cubic_elasticity; `elastic: iso` keeps it.)
#                         Frame of both: thickness x, width y, beam z
#                         (Block size (t, w, a), Floquet k = (0, 0, kF)),
#                         the frame of the rib templates.
#   omc_unitcell_rib.mph        build_omc_unitcell_rib()        (rectangular)
#   omc_unitcell_rib_wedge.mph  build_omc_unitcell_rib('wedge') (see BUILD)
#   omc_unitcell_rib2.mph       comsol/omc_mechanical_livelink_rib2.m: the
#                               elliptical edge-notch cell, mechanics only
#                               (isotropic as saved; the pipeline sets the
#                               cubic tensor at run time, set_cubic_elasticity)
_COMSOL_DIR = os.path.join(os.path.dirname(__file__), "..", "comsol")
TEMPLATES = {
    ("hole", "rect"): "omc_unitcell.mph",
    ("hole", "wedge"): "omc_unitcell_iso.mph",
    ("rib", "rect"): "omc_unitcell_rib.mph",
    ("rib", "wedge"): "omc_unitcell_rib_wedge.mph",
    ("rib2", "rect"): "omc_unitcell_rib2.mph",
}
# The hole loop scripts/run_opt_comsol.py has always used the wedge template.
LEGACY_XSECT = {"hole": "wedge", "rib": "rect", "rib2": "rect"}
# How to get a missing template.
BUILD = {
    ("hole", "rect"): "build it in the COMSOL GUI (comsol/README_template.md)",
    ("hole", "wedge"): "it is the rectangular template plus the wedge polygon "
                       "(comsol/README_template.md)",
    ("rib", "rect"): "in MATLAB with LiveLink: cd python-scripts/comsol; "
                     "build_omc_unitcell_rib();",
    ("rib", "wedge"): "in MATLAB with LiveLink: cd python-scripts/comsol; "
                      "build_omc_unitcell_rib('wedge');",
    ("rib2", "rect"): "in MATLAB with LiveLink: cd python-scripts/comsol; "
                      "model = omc_mechanical_livelink_rib2(); "
                      "mphsave(model, fullfile(pwd, 'omc_unitcell_rib2.mph'));",
}
# Name of the slab-thickness parameter in the templates of each cell type.
THICKNESS_PARAM = {"hole": "t", "rib": "th", "rib2": "t"}

# Identity of a template, for the cell types whose parameter names do not
# tell it apart: the rib2 geometry has the hole cell's names (a, w, t, hx,
# hy), so set_geometry would accept it on a hole template, and the reverse.
# The rib2 builder labels the model 'omc_unitcell_rib2.mph'; that string is
# in the dmodel.xml / smodel.json of the rib2 template and of no other.
TEMPLATE_MARKERS = {"rib2": "omc_unitcell_rib2"}


def template_is_kind(path: str, celltype: str) -> bool:
    """Is the .mph at `path` the template of `celltype` (TEMPLATE_MARKERS)?

    Strict, unlike _template_mentions: a file that cannot be read, or has
    neither model entry, is NOT the template. A cell type without a marker
    gives True.
    """
    word = TEMPLATE_MARKERS.get(celltype)
    if word is None:
        return True
    import zipfile
    try:
        with zipfile.ZipFile(path) as z:
            names = [n for n in ("dmodel.xml", "smodel.json")
                     if n in z.namelist()]
            return any(word.encode() in z.read(n) for n in names)
    except Exception:
        return False


def require_template_kind(path: str, celltype: str) -> str:
    """Return `path`, or raise if it is not the template of `celltype`."""
    if not template_is_kind(path, celltype):
        build = BUILD.get((celltype, "rect"), "")
        raise RuntimeError(
            f"{path} is not the {celltype} template: its model description "
            f"does not contain {TEMPLATE_MARKERS[celltype]!r} (the model label "
            f"set by its builder). A hole template here would accept the "
            f"{celltype} parameters and solve the wrong cell. To get it: {build}")
    return path


def template_path(celltype: str = "hole", xsect: str = "rect",
                  must_exist: bool = False) -> str:
    """Path of the .mph template for a cell type and cross-section.

    must_exist=True raises FileNotFoundError, with the build step, when the
    template has not been built (the rib wedge template is not shipped).
    """
    key = (celltype, "rect" if xsect is None else xsect)
    if key not in TEMPLATES:
        raise ValueError(f"no template for celltype {celltype!r}, xsect "
                         f"{xsect!r}; expected one of {sorted(TEMPLATES)}")
    path = os.path.join(_COMSOL_DIR, TEMPLATES[key])
    if must_exist and not os.path.exists(path):
        raise FileNotFoundError(
            f"COMSOL template for celltype {key[0]!r}, xsect {key[1]!r} not "
            f"found: {path}\nTo get it: {BUILD[key]}")
    if must_exist and key == ("rib", "wedge") and not rib_wedge_is_roof(path):
        raise RuntimeError(
            f"{path} was built with the first wedge definition (straight "
            "prisms with a flat end, parameter wd = max(s,t)/2*tan(wedge_angle)). "
            "The wedge is now the roof of the filleted outline "
            "(geometry.rib_roof_distance). Delete the file and rebuild it: "
            f"{BUILD[key]}")
    return path


_mentions_checked = {}


def _template_mentions(path: str, word: str) -> bool:
    """Does the model description inside this .mph mention `word`?

    Read from the .mph (a zip: dmodel.xml / smodel.json) without COMSOL, to
    tell which builder version made a template from the global parameters it
    defines. Cached by (path, mtime, word). A file that cannot be read, or
    has neither entry, counts as True (current), so an unusual .mph layout
    never blocks a run.
    """
    try:
        st = os.stat(path)       # size too: a rewrite within one mtime tick
        stamp = (path, st.st_mtime_ns, st.st_size, word)
    except OSError:
        return True
    if stamp not in _mentions_checked:
        import zipfile
        try:
            with zipfile.ZipFile(path) as z:
                names = [n for n in ("dmodel.xml", "smodel.json")
                         if n in z.namelist()]
                text = "".join(z.read(n).decode("utf-8", "replace") for n in names)
            _mentions_checked[stamp] = (not names) or (word in text)
        except Exception:
            _mentions_checked[stamp] = True
    return _mentions_checked[stamp]


def rib_wedge_is_roof(path: str) -> bool:
    """Was this rib wedge template built with the roof construction?

    The roof builder defines the global parameter `wdj` (wedge depth under
    the junction); the first, straight-prism builder did not.
    """
    return _template_mentions(path, "wdj")


def rib_air_is_disk(path: str) -> bool:
    """Was this rib template built with the air half-disk?

    The half-disk builder defines the global parameter `air_r` (and air_gap,
    air_xc); the templates built before it have an air box of 5*th by 1.5*w
    and no air_r.
    """
    return _template_mentions(path, "air_r")


def require_rib_air_disk(path: str) -> str:
    """Return `path`, or raise if this rib template still has the air box.

    For the COMSOL optical solves only: the old box put the scattering
    boundary inside the evanescent tail of the guided modes. Mechanics does
    not use the air, so it does not call this.
    """
    if not rib_air_is_disk(path):
        raise RuntimeError(
            f"{path} was built with the old air box (no global parameter "
            "air_r): its outer faces sit inside the evanescent tail of the "
            "guided modes. The rib templates now have an air half-disk of "
            "radius air_r = farthest beam corner + air_gap. Delete the file "
            "and rebuild it in MATLAB with LiveLink: "
            "build_omc_unitcell_rib() (rect) or build_omc_unitcell_rib('wedge'). "
            "Mechanical solves are unaffected.")
    return path


# Crystal rotation (rib.rxtal_deg / rib2.rxtal_deg / the hole configs'
# rxtal_deg; mechanics only). The rib builder defines the global parameter
# `rxt` and the derived dCrot / gCrot; rib templates built before it have the
# unrotated tensor and no rxt. Hole and rib2 templates get rxt at run time
# from set_cubic_elasticity.
RXTAL_PARAM = "rxt"
_RXTAL_MARKER = "dCrot"


def template_has_rxtal(path: str) -> bool:
    """Was this rib template built with the crystal rotation `rxt`?"""
    return _template_mentions(path, _RXTAL_MARKER)


def require_rxtal_template(path: str, rxtal_deg=0.0) -> str:
    """Return `path`, or raise if a nonzero rotation needs a rebuilt template."""
    from geometry import resolve_rxtal
    r = resolve_rxtal(rxtal_deg)
    if r != 0.0 and not template_has_rxtal(path):
        raise RuntimeError(
            f"rxtal_deg = {r:g} needs a rib template with the crystal "
            f"rotation parameter {RXTAL_PARAM!r}, but {path} was built "
            "before it (unrotated tensor, beam along <100>). Delete the file "
            "and rebuild it in MATLAB with LiveLink: build_omc_unitcell_rib() "
            "(rect) or build_omc_unitcell_rib('wedge').")
    return path


def set_crystal_rotation(model, rxtal_deg=0.0) -> float:
    """Set the crystal rotation of a loaded template; returns it in deg.

    The rotation is reduced by geometry.resolve_rxtal (0 or 45 only). A
    template with the global parameter `rxt` gets it set on every call (the
    model is a shared singleton, so a previous rotation must not stay). A
    template without it (hole and rib2 templates as saved, rib templates
    built before rxt) has the unrotated tensor: 0 is accepted, anything
    else raises. set_cubic_elasticity defines `rxt`, so call it first to
    rotate a hole or rib2 template.
    """
    from geometry import resolve_rxtal
    r = resolve_rxtal(rxtal_deg)
    if RXTAL_PARAM in set(model.parameters()):
        model.parameter(RXTAL_PARAM, f"{r:g}[deg]")
    elif r != 0.0:
        raise RuntimeError(
            f"rxtal_deg = {r:g} but the loaded template has no parameter "
            f"{RXTAL_PARAM!r} (hole template, or a rib template built before "
            "the crystal rotation): refusing to solve the unrotated crystal. "
            "Rebuild the rib template with build_omc_unitcell_rib.")
    return r


def set_diamond_index(model, n=None) -> float:
    """Set the diamond refractive index of a loaded template; returns n.

    The templates store relpermittivity 5.76 (n = 2.40) and the hole ones are
    binary files that are not rebuilt, so the value of configs/materials.yaml
    (2.386) is written at run time, before every optical solve. Mechanics does
    not use it. A template with a global parameter `n_diamond` (rib templates
    built after 2026-11-23, hole templates patched with
    comsol/patch_hole_templates_index.m, both with relpermittivity =
    n_diamond^2) gets the parameter set; any other gets the relpermittivity
    of its diamond material (label starting with "Diamond", else mat1) set
    to n^2, so unpatched templates keep working. Raises if neither works: solving with another index
    than the one recorded must not happen silently.
    """
    if n is None:
        from geometry import diamond_index
        n = diamond_index()
    n = float(n)
    if "n_diamond" in set(model.parameters()):
        model.parameter("n_diamond", repr(n))
        return n
    try:
        comp = model.java.component("comp1")
        tags = [str(t) for t in comp.material().tags()]
        diamond = [t for t in tags
                   if str(comp.material(t).label()).lower().startswith("diamond")]
        tag = diamond[0] if diamond else "mat1"
        eps, zero = repr(n * n), "0"
        tensor = [eps, zero, zero, zero, eps, zero, zero, zero, eps]
        try:                            # as MPh does: an explicit String[]
            from jpype import JArray, JString
            tensor = JArray(JString)(tensor)
        except Exception:               # no jpype / no JVM: plain sequence
            pass
        comp.material(tag).propertyGroup("def").set("relpermittivity", tensor)
    except Exception as e:
        raise RuntimeError(
            f"could not set the diamond refractive index {n} on the COMSOL "
            f"template ({type(e).__name__}: {e}); refusing to solve optics "
            "with the template's own value") from e
    return n


# Cubic (anisotropic) diamond elasticity set at run time (hole and rib2
# cells). The hole templates (omc_unitcell.mph, omc_unitcell_iso.mph) and the
# rib2 template are saved with an isotropic diamond (E = 1050 GPa, nu = 0.1,
# material mat1 "Diamond (100)") and .mph files are not committed, so the
# pipeline writes the cubic tensor of configs/materials.yaml into the loaded
# model before every mechanical solve, the same definition as
# comsol/build_omc_unitcell_rib.m: global parameters C11, C12, C44 (and rxt,
# Cani, dCrot, gCrot for the crystal rotation about the slab normal x), an
# "Anisotropic, Voigt notation" group on the diamond material, and the linear
# elastic material lemm1 of the Solid Mechanics interface switched to
# Anisotropic / Voigt / from material. Frame of hole, rib and rib2 alike:
# beam z, width y, thickness x.
CUBIC_DVO = ['C11',
             'C12', 'C11-dCrot',
             'C12', 'C12+dCrot', 'C11-dCrot',
             '0', 'gCrot', '-gCrot', 'C44+dCrot',
             '0', '0', '0', '0', 'C44',
             '0', '0', '0', '0', '0', 'C44']
CUBIC_DERIVED = (("Cani", "C11-C12-2*C44"),
                 ("dCrot", "Cani/2*sin(2*rxt)^2"),
                 ("gCrot", "Cani/4*sin(4*rxt)"))


def _jstrings(values):
    """An explicit Java String[] when jpype runs (as MPh does), else a list."""
    values = [str(v) for v in values]
    try:
        from jpype import JArray, JString
        return JArray(JString)(values)
    except Exception:
        return values


def set_cubic_elasticity(model, constants=None) -> dict:
    """Make the diamond of a loaded template cubic-anisotropic; returns the
    constants used ({"C11_GPa", "C12_GPa", "C44_GPa", "density_kg_m3"}).

    constants=None reads configs/materials.yaml (geometry.diamond_elastic).
    Idempotent: safe on every solve of the shared model, and on a template
    already saved with the cubic tensor (rib builder, or a rib2 template
    re-saved from the updated omc_mechanical_livelink_rib2.m): C11, C12, C44
    and the density are overwritten with the configured values, the derived
    parameters are (re)defined, and an existing rotation rxt is kept (it is
    set by set_crystal_rotation, called after this). Raises RuntimeError if
    any step fails: an isotropic solve must never be recorded as cubic.
    """
    if constants is None:
        from geometry import diamond_elastic
        constants = diamond_elastic()
    c = {k: float(constants[k]) for k in
         ("C11_GPa", "C12_GPa", "C44_GPa", "density_kg_m3")}
    try:
        model.parameter("C11", f"{c['C11_GPa']!r}[GPa]")
        model.parameter("C12", f"{c['C12_GPa']!r}[GPa]")
        model.parameter("C44", f"{c['C44_GPa']!r}[GPa]")
        if RXTAL_PARAM not in set(model.parameters()):
            model.parameter(RXTAL_PARAM, "0[deg]")
        for name, expr in CUBIC_DERIVED:
            model.parameter(name, expr)
        comp = model.java.component("comp1")
        tags = [str(t) for t in comp.material().tags()]
        diamond = [t for t in tags
                   if str(comp.material(t).label()).lower().startswith("diamond")]
        mat = comp.material(diamond[0] if diamond else "mat1")
        groups = [str(t) for t in mat.propertyGroup().tags()]
        if "AnisotropicVoGrp" not in groups:
            mat.propertyGroup().create("AnisotropicVoGrp",
                                       "Anisotropic, Voigt notation")
        mat.propertyGroup("AnisotropicVoGrp").set("DVo", _jstrings(CUBIC_DVO))
        mat.propertyGroup("def").set("density",
                                     f"{c['density_kg_m3']!r}[kg/m^3]")
        lemm = comp.physics("solid").feature("lemm1")
        lemm.set("SolidModel", "Anisotropic")
        lemm.set("AnisotropicOption", "AnisotropicVo")
        lemm.set("DVo_mat", "from_mat")
    except Exception as e:
        raise RuntimeError(
            "could not set the cubic diamond elasticity on the COMSOL template "
            f"({type(e).__name__}: {e}); refusing to solve with the template's "
            "own (isotropic) material") from e
    return c


def set_isotropic_elasticity(model) -> None:
    """Make lemm1 use the isotropic E / nu of the diamond material again.

    The opposite of set_cubic_elasticity for a template saved isotropic (the
    hole templates: group "Enu" of mat1, E = 1050 GPa, nu = 0.1): the loaded
    model is a shared singleton, so after a cubic solve in this process an
    `elastic: iso` solve must switch lemm1 back explicitly. The material
    itself is not changed (its Enu group is never touched by
    set_cubic_elasticity). Raises RuntimeError if the diamond material has no
    "Enu" group (a template built cubic, e.g. the rib ones) or a step fails:
    a cubic solve must never be recorded as isotropic.
    """
    try:
        comp = model.java.component("comp1")
        tags = [str(t) for t in comp.material().tags()]
        diamond = [t for t in tags
                   if str(comp.material(t).label()).lower().startswith("diamond")]
        mat = comp.material(diamond[0] if diamond else "mat1")
        groups = [str(t) for t in mat.propertyGroup().tags()]
        if "Enu" not in groups:
            raise RuntimeError("the diamond material has no isotropic "
                               "(Young's modulus and Poisson's ratio) group")
        lemm = comp.physics("solid").feature("lemm1")
        lemm.set("SolidModel", "Isotropic")
        lemm.set("IsotropicOption", "Enu")
        lemm.set("E_mat", "from_mat")
        lemm.set("nu_mat", "from_mat")
    except Exception as e:
        raise RuntimeError(
            "could not set the isotropic diamond elasticity on the COMSOL "
            f"template ({type(e).__name__}: {e}); refusing to solve") from e


def set_elasticity(model, elastic="cubic", rxtal_deg=0.0) -> float:
    """Elasticity + crystal rotation of a loaded hole / rib2 template, set
    explicitly on every call (the model is shared by every solve of the
    process, so nothing may carry over). Returns the rotation in deg.

    elastic: "cubic" (set_cubic_elasticity: the tensor of
    configs/materials.yaml, rotated by rxtal_deg about x), "iso"
    (set_isotropic_elasticity: the template's own E / nu; rxtal_deg must be
    0), or None (keep the template's material; rotation only). Used by the
    MPh scripts that solve mechanics themselves (scripts/run_opt_comsol.py
    and the tools built on it); acoustic_comsol.run_mechanical_comsol does
    the same steps for src/objective.py.
    """
    if elastic == "cubic":
        set_cubic_elasticity(model)
    elif elastic == "iso":
        set_isotropic_elasticity(model)
    elif elastic is not None:
        raise ValueError(f"elastic must be 'cubic', 'iso' or None, got {elastic!r}")
    return set_crystal_rotation(model, rxtal_deg)


def set_geometry(model, g) -> None:
    """Set the geometry parameters of `g` (meters) on a loaded template.

    The names in g.as_dict() must all be global parameters of the model
    already. COMSOL would otherwise create the missing ones silently, and a
    hole geometry sent to the rib template (or the reverse) would solve with
    the wrong meaning of `t` (hole: thickness, rib: rib width).
    """
    params = g.as_dict()
    have = set(model.parameters())
    missing = sorted(name for name in params if name not in have)
    if missing:
        raise RuntimeError(
            f"template has no parameter(s) {missing}: "
            f"{getattr(g, 'celltype', '?')!r} geometry sent to the wrong "
            f"template? Template parameters: {sorted(have)}")
    for name, val in params.items():
        model.parameter(name, f"{val}[m]")
