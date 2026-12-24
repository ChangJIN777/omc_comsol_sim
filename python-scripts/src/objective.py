"""Objective: geometry -> (optical gap, mechanical gap, scalar score).

Backend selection (config/CLI), feasibility gating, caching, and the penalized
score from configs/targets.yaml. Optical can be 'surrogate' (numpy, always
available), 'mpb', 'comsol', or 'tidy3d' (FDTD on the Tidy3D cloud, COSTS
FlexCredits; see optical_tidy3d.py). Mechanical is 'comsol' (or
'surrogate_stub' that returns NaN until the COMSOL template exists).

Score:
  S = min(G_o, G_m)
      - lo  * max(0, gmin_o - G_o)^2
      - lm  * max(0, gmin_m - G_m)^2
      - lof * ((f_o,c - f_o,target)/f_o,target)^2
      - lmf * ((f_m,c - f_m,target)/f_m,target)^2
Infeasible geometry -> large negative score, no solve.
"""
from __future__ import annotations

import os
import hashlib
import json
from typing import Optional

import yaml

from geometry import (u_to_geometry, check_feasibility, load_bounds,
                      resolve_xsect, diamond_index, z_mirror_symmetric,
                      resolve_rxtal)
from bandgap import gap_near_frequency

_CFG = os.path.join(os.path.dirname(__file__), "..", "configs")
C0 = 299_792_458.0


def _load(name):
    with open(os.path.join(_CFG, name)) as fh:
        return yaml.safe_load(fh)


def _hash_u(u, backends):
    key = json.dumps([round(float(x), 6) for x in u] + list(backends))
    return "cand_" + hashlib.sha1(key.encode()).hexdigest()[:12]


# Optical engines that model the plain rectangular beam only.
RECT_ONLY_OPTICS = ("surrogate", "mpb")


def check_xsect_backend(xsect, optical_backend):
    """Refuse, before any solve, an engine that cannot model the cross-section."""
    xsect = resolve_xsect(xsect)
    if xsect != "rect" and optical_backend in RECT_ONLY_OPTICS:
        raise ValueError(
            f"optical: {optical_backend} models the rectangular cross-section "
            f"only; xsect: {xsect} needs optical: comsol or tidy3d")
    return xsect


def physics_id_tag(optical_backend, xsect, z_family=None, tidy3d_tag=None):
    """Part of the record id that pins what was simulated, or None.

    The cross-section, the diamond index and (COMSOL optics) the scored
    thickness-parity family change the result for the same u, so they are in
    the id: records with another cross-section or index never replace each
    other, and neither do records made before these options existed.
    None (id unchanged) only for a rectangular cell without optics.
    """
    xsect = resolve_xsect(xsect)
    if optical_backend == "tidy3d":
        return tidy3d_tag               # holds engine, xsect, index, k sampling
    if optical_backend in (None, "none"):
        return None if xsect == "rect" else f"xsect={xsect}"
    tag = f"n={diamond_index():.4f}|xsect={xsect}"
    if optical_backend == "comsol":
        tag += f"|z={z_family or 'all'}"
    return tag


# Elasticity of the hole cell's COMSOL mechanics (config key `elastic`).
#   cubic  (default) the cubic diamond tensor C11/C12/C44 + density of
#          configs/materials.yaml, written into the loaded hole template
#          before every solve (comsol_client.set_cubic_elasticity), as the
#          rib2 cell does; the crystal rotation `rxtal_deg` (0 = beam along
#          <100>, 45 = <110>, about the thickness axis x) applies.
#   iso    the isotropic material the hole templates are saved with
#          (E = 1050 GPa, nu = 0.1, rho = 3515 kg/m^3): the behaviour before
#          the cubic tensor was introduced. Ids are the old ones, so old
#          records match it; rxtal_deg must be 0.
HOLE_ELASTIC = ("cubic", "iso")
DEFAULT_HOLE_ELASTIC = "cubic"
HOLE_TEMPLATE_ISO = dict(E_GPa=1050.0, nu=0.1, density_kg_m3=3515.0)


def resolve_hole_elastic(elastic=None, rxtal_deg=None):
    """Validated (elastic, rxtal) of the hole cell; None means the defaults.

    Raises ValueError for an unknown elastic model, a rotation that is not a
    multiple of 45 deg (geometry.resolve_rxtal), or a rotation with "iso"
    (an isotropic solid has no orientation).
    """
    elastic = DEFAULT_HOLE_ELASTIC if elastic is None else str(elastic)
    if elastic not in HOLE_ELASTIC:
        raise ValueError(f"elastic must be one of {list(HOLE_ELASTIC)}, "
                         f"got {elastic!r}")
    rxtal = resolve_rxtal(rxtal_deg)
    if elastic == "iso" and rxtal != 0.0:
        raise ValueError(f"rxtal_deg = {rxtal:g} needs elastic: cubic; the "
                         "isotropic template material has no orientation")
    return elastic, rxtal


def hole_elastic_model(elastic="cubic", rxtal=0.0, constants=None) -> dict:
    """The `elastic_model` entry of a hole record (what the solve used)."""
    if elastic == "iso":
        return dict(kind="iso", rxtal_deg=0.0, **HOLE_TEMPLATE_ISO,
                    source="the hole template's own material (mat1 "
                           "'Diamond (100)', saved isotropic; "
                           "comsol_client.set_isotropic_elasticity)")
    if constants is None:
        from geometry import diamond_elastic
        constants = diamond_elastic()
    return dict(kind="cubic",
                C11_GPa=float(constants["C11_GPa"]),
                C12_GPa=float(constants["C12_GPa"]),
                C44_GPa=float(constants["C44_GPa"]),
                density_kg_m3=float(constants["density_kg_m3"]),
                rxtal_deg=float(rxtal),
                source="configs/materials.yaml, written into the loaded "
                       "template at run time (comsol_client.set_cubic_elasticity)")


def hole_elastic_tag(em):
    """Part of the hole record id for its elastic model, or None.

    None for "iso" (the ids of every record made before the cubic tensor,
    which all solved the isotropic template), so iso and cubic records of the
    same u never share an id and an old isotropic record is never returned
    for a cubic request. The rotation is in the tag only when nonzero.
    """
    if em is None or em["kind"] == "iso":
        return None
    tag = (f"elastic=cubic:{em['C11_GPa']:g}/{em['C12_GPa']:g}/"
           f"{em['C44_GPa']:g}/{em['density_kg_m3']:g}")
    if em["rxtal_deg"]:
        tag += f"|rxtal={em['rxtal_deg']:g}"
    return tag


def record_hole_elastic(rec, default=None):
    """(elastic, rxtal) a saved hole record was solved with.

    From its `elastic_model`; a record without one was solved before the
    cubic tensor existed, i.e. with the isotropic template material, unless
    the caller passes `default` = (elastic, rxtal_deg) from its own config
    or CLI (validated by resolve_hole_elastic). Tools that re-solve a record
    use this so the re-solve has the record's physics.
    """
    em = (rec or {}).get("elastic_model")
    if em:
        return resolve_hole_elastic(em.get("kind"), em.get("rxtal_deg") or 0.0)
    if default is not None:
        return resolve_hole_elastic(*default)
    return "iso", 0.0


def record_elastic_tag(rec):
    """hole_elastic_tag of a saved record (None: isotropic, incl. every
    record without `elastic_model`). Records whose tags differ were solved
    with different elastic models and must not be mixed (warm starts,
    dedup)."""
    return hole_elastic_tag((rec or {}).get("elastic_model"))


def evaluate_candidate(u, *, optical_backend="surrogate",
                       mech_backend="comsol", cache=None, bounds=None,
                       targets=None, on_stage=None, celltype="hole",
                       rib_options=None, tidy3d_options=None, xsect=None,
                       verbose=True, bands_out=None, elastic=None,
                       rxtal_deg=None):
    """Evaluate one normalized design vector u. Returns a result record dict.

    elastic / rxtal_deg: hole cell only (None = defaults "cubic" / 0; see
    HOLE_ELASTIC). The elasticity of the COMSOL mechanics: "cubic" writes
    the cubic tensor of configs/materials.yaml into the hole template before
    every solve, rotated by rxtal_deg (0 = beam along <100>, 45 = <110>)
    about the thickness axis; "iso" keeps the template's isotropic material.
    Records carry `elastic_model` and `rxtal_deg` (None when no mechanics
    is solved); a cubic record has its own id (hole_elastic_tag), an iso one
    the id it always had. The rib cells take their rotation from rib_options
    and are always cubic, so these must stay None for them.

    celltype="rib" evaluates the rib cell instead (objective_rib.py);
    rib_options is then a dict of its keyword options (mech_gap_mode, n_k,
    n_bands_mech, optical_study, n_k_opt, n_bands_opt, optical_rel_tol,
    rxtal_deg). For
    the hole cell, whose path below is unchanged, leave both at their defaults.
    celltype="rib2" evaluates the elliptical edge-notch cell (mechanics only,
    objective_rib.evaluate_rib2_candidate); rib_options then holds the keys
    of the `rib2:` config section (objective_rib.RIB2_OPTIONS), and
    optical_backend must be "none".

    tidy3d_options is the `tidy3d:` config section, used by
    optical_backend="tidy3d" only (either cell type). Without
    `allow_cloud: true` and a `max_credits` budget nothing is uploaded and the
    record comes back with status "optical_not_run" and the key
    `optical_tidy3d_stop`; loops should save it and stop.

    xsect: cross-section, "rect" (default) or "wedge" (geometry.XSECTS), for
    both cell types. It selects the COMSOL template (optics AND mechanics: one
    device) and the Tidy3D geometry; the surrogate and MPB are rect only and
    raise ValueError for "wedge" before any solve. For OPTICS, "rect" keeps
    only the modes that are even across the thickness (the rectangular beam
    has that mirror plane): Tidy3D by its symmetry plane, COMSOL by the parity
    of the solved field; "wedge" keeps all modes. Mechanics always uses all
    modes. Records carry `xsect`, `optical_index` and `optical_z_symmetry`,
    and xsect is part of the id.

    on_stage, if given, is called as on_stage(name, event, info=None) at each
    stage boundary (name in {"feasibility","optical","mechanical","score"},
    event in {"start","done","skip","fail"}) -- e.g. for CLI progress
    reporting. It is a no-op hook: evaluate_candidate never raises because
    of it and callers that omit it see no behavior change. The Tidy3D
    engine also sends its sub-steps as event "info" of stage "optical".

    verbose (optical_backend="tidy3d" only): False silences Tidy3D's web
    progress and the "info" sub-steps (`quiet: true` of the scripts). All
    of that output goes to stderr, never to stdout.

    bands_out: optional dict, hole cell only. When given, it is filled with
    the band structures the solves produce and the record does not keep:
    bands_out["optical"] / ["mechanical"] = dict(k_frac [n_k] (k_z*a/pi, X
    at 1), freqs_hz [n_k, n_bands] (Hz, NaN = no mode), a [m], sector,
    gap (found, normalized_gap, f_lower, f_upper, f_center; Hz),
    gap_method). A stage that did not run leaves its key out; a failure to
    collect them is listed in bands_out["errors"], never raised. The record
    and its id are unchanged by it (scripts/run_one.py writes it to disk).
    With optical_backend="surrogate" it costs one more TMM sweep
    (optical_surrogate.surrogate_band_array). Rib records carry their band
    arrays themselves (_k_o/_freqs_o/_k_m/_freqs_m), so the rib path
    ignores it.
    """
    def _stage(name, event, info=None):
        if on_stage is not None:
            on_stage(name, event, info)

    bounds = bounds or load_bounds()
    targets = targets or _load("targets.yaml")
    if celltype != "hole" and (elastic is not None or rxtal_deg is not None):
        raise ValueError(
            f"elastic / rxtal_deg are hole-cell options; celltype {celltype!r} "
            "is always cubic and takes its rotation from its own section "
            "(rib.rxtal_deg / rib2.rxtal_deg)")
    if celltype == "rib2":
        # elliptical edge-notch cell, mechanics only (objective_rib); it
        # refuses any optical backend but "none" itself.
        from objective_rib import evaluate_rib2_candidate, RIB2_OPTIONS
        opts = dict(rib_options or {})
        unknown = sorted(set(opts) - set(RIB2_OPTIONS))
        if unknown:
            raise ValueError(f"unknown rib2 option(s) {unknown}; expected a "
                             f"subset of {list(RIB2_OPTIONS)}")
        return evaluate_rib2_candidate(
            u, bounds=bounds, targets=targets,
            optical_backend=optical_backend, mech_backend=mech_backend,
            cache=cache, on_stage=on_stage, tidy3d_options=tidy3d_options,
            xsect=xsect, verbose=verbose, **opts)
    xsect = check_xsect_backend(xsect, optical_backend)
    if celltype == "rib":
        from objective_rib import evaluate_rib_candidate
        return evaluate_rib_candidate(
            u, bounds=bounds, targets=targets,
            optical_backend=optical_backend, mech_backend=mech_backend,
            cache=cache, on_stage=on_stage, tidy3d_options=tidy3d_options,
            xsect=xsect, verbose=verbose, **(rib_options or {}))
    if celltype != "hole":
        raise ValueError(f"unknown celltype {celltype!r}")
    if rib_options:
        raise ValueError("rib_options given for celltype 'hole'")
    # Elasticity of the COMSOL mechanics, validated before any solve. Only a
    # COMSOL mechanical solve uses it (surrogate_stub: nothing recorded).
    elastic, rxtal = resolve_hole_elastic(elastic, rxtal_deg)
    elastic_model = (hole_elastic_model(elastic, rxtal)
                     if mech_backend == "comsol" else None)
    # Thickness-parity family scored by COMSOL optics ("even" = TE-like for
    # a rectangular beam, None = all modes for the wedge).
    z_family = None
    if optical_backend == "comsol":
        from comsol_optics import study_z_family
        z_family = study_z_family("opt TE", xsect)
    tidy3d_tag = None
    if optical_backend == "tidy3d":
        # engine, xsect, index, k sampling and numerics: a Tidy3D record never
        # replaces a COMSOL one.
        from optical_tidy3d import id_settings
        tidy3d_tag = id_settings(tidy3d_options, "hole", xsect=xsect)
    tag = physics_id_tag(optical_backend, xsect, z_family, tidy3d_tag)
    # optics_cid: the id without the elasticity (= the id of an iso record).
    # It names the Tidy3D results folder, so a cubic run of a cell whose
    # optics were already downloaded reuses them instead of paying again.
    optics_cid = _hash_u(u, (optical_backend, mech_backend)
                         + ((tag,) if tag else ()))
    etag = hole_elastic_tag(elastic_model)
    cid = (optics_cid if etag is None else
           _hash_u(u, (optical_backend, mech_backend)
                   + ((tag,) if tag else ()) + (etag,)))

    if cache is not None and cid in cache:
        return cache[cid]

    def _bands(stage, make):
        # Side channel for callers that save band data (not the record).
        # make() -> (k_frac, freqs_hz, a, gap, gap_method, sector). It can
        # never change the evaluation: a failure only leaves the key out.
        if bands_out is None:
            return
        try:
            k_frac, freqs_hz, a, gp, method, sector = make()
            bands_out[stage] = dict(k_frac=k_frac, freqs_hz=freqs_hz, a=a,
                                    sector=sector, gap=_gap_dict(gp),
                                    gap_method=method)
        except Exception as e:
            bands_out.setdefault("errors", []).append("%s: %r" % (stage, e))

    _stage("feasibility", "start")
    g = u_to_geometry(u, bounds)
    ok, reasons = check_feasibility(g, bounds, xsect)
    rec = dict(id=cid, u=[float(x) for x in u], params=g.as_dict(),
               optical_backend=optical_backend, mech_backend=mech_backend,
               optical_engine=optical_backend, xsect=xsect,
               optical_index=diamond_index(),
               optical_z_symmetry=z_mirror_symmetric(xsect),
               elastic_model=elastic_model,
               rxtal_deg=(rxtal if elastic_model is not None else None),
               status="pending", reasons=reasons)

    if not ok:
        _stage("feasibility", "fail", reasons)
        rec.update(status="infeasible", optical_gap=0.0, mechanical_gap=0.0,
                   score=-10.0,
                   optical_center_frequency=0.0, mechanical_center_frequency=0.0)
        if cache is not None:
            cache[cid] = rec
        return rec
    _stage("feasibility", "done")

    f_o_target = C0 / (targets["optical"]["target_wavelength_nm"] * 1e-9)
    f_m_target = targets["mechanical"]["target_frequency_GHz"] * 1e9

    # ---- optical ----
    _stage("optical", "start", optical_backend)
    try:
        if optical_backend == "surrogate":
            from optical_surrogate import optical_gap_surrogate
            o = optical_gap_surrogate(g)
            G_o, f_o_c = o["normalized_gap"], o["center_freq_Hz"]

            def _surrogate_bands():
                from optical_surrogate import surrogate_band_array
                sb = surrogate_band_array(g)
                return (sb["k_frac"], sb["freqs_hz"], g.a,
                        dict(found=o["found"], normalized_gap=G_o,
                             f_lower=o["f_lower_Hz"], f_upper=o["f_upper_Hz"],
                             f_center=f_o_c),
                        "optical_gap_surrogate (largest TMM stop band)",
                        "surrogate")
            _bands("optical", _surrogate_bands)
        elif optical_backend == "mpb":
            from optical_mpb import run_optical_mpb
            d = run_optical_mpb(g)
            gp = gap_near_frequency(d["freqs_hz"], f_o_target)
            G_o, f_o_c = gp.normalized_gap, gp.f_center
            _bands("optical", lambda: (d["k_frac"], d["freqs_hz"], d["a"], gp,
                                       "gap_near_frequency", d.get("parity")))
        elif optical_backend == "comsol":
            from optical_comsol import run_optical_comsol
            d = run_optical_comsol(g, xsect=xsect)
            gp = gap_near_frequency(d["freqs_hz"], f_o_target)
            G_o, f_o_c = gp.normalized_gap, gp.f_center
            _bands("optical", lambda: (
                d["k_frac"], d["freqs_hz"], d["a"], gp, "gap_near_frequency",
                "z=%s" % (d.get("z_family") or "all")))
            # per k: every returned mode and its thickness-parity fraction
            rec.update(optical_comsol_detail=dict(
                z_family=d.get("z_family"),
                freqs_all_hz=d.get("freqs_all_hz"),
                z_even_fraction=d.get("z_even_fraction")))
        elif optical_backend == "tidy3d":
            # Feasibility (min feature) was enforced above, before this solver.
            from optical_tidy3d import run_optical_tidy3d
            o = run_optical_tidy3d(g, celltype="hole", eval_id=optics_cid,
                                   f_target=f_o_target, options=tidy3d_options,
                                   xsect=xsect, verbose=verbose,
                                   on_progress=lambda m: _stage(
                                       "optical", "info", m))
            G_o, f_o_c = o["gap"].normalized_gap, o["gap"].f_center
            rec.update(o["record"])
            _bands("optical", lambda: (
                o["k_frac"], o["freqs_hz"], g.a, o["gap"],
                o["record"]["optical_tidy3d_detail"].get("gap_method"),
                "tidy3d"))
        else:
            raise ValueError(f"unknown optical_backend {optical_backend}")
    except Exception as e:  # solver failed -> record, don't crash loop
        _stage("optical", "fail", str(e))
        if getattr(e, "tidy3d_stop", None):
            # Nothing was run or charged (cloud not allowed, dry run, credit
            # budget, ...). Not cached: the next call may be allowed to run.
            from optical_tidy3d import not_run_record
            return not_run_record(rec, e)
        rec.update(status="optical_failed", error=str(e),
                   optical_gap=0.0, mechanical_gap=0.0, score=-5.0,
                   optical_center_frequency=0.0, mechanical_center_frequency=0.0)
        if cache is not None:
            cache[cid] = rec
        return rec
    _stage("optical", "done")

    # ---- mechanical ----
    _stage("mechanical", "start" if mech_backend != "surrogate_stub" else "skip",
           mech_backend)
    try:
        if mech_backend == "comsol":
            from acoustic_comsol import run_mechanical_comsol
            from comsol_client import template_path
            # same device as the optics: template by cross-section. Mechanics
            # is full thickness, all modes, whatever the cross-section.
            # elastic is set explicitly either way ("cubic" writes the tensor
            # of materials.yaml, "iso" restores the template's E / nu), since
            # the loaded model is shared by every solve of this process.
            d = run_mechanical_comsol(
                g, template=template_path("hole", xsect, must_exist=True),
                rxtal_deg=rxtal, elastic=elastic)
            gp = gap_near_frequency(d["freqs_hz"], f_m_target)
            G_m, f_m_c = gp.normalized_gap, gp.f_center
            _bands("mechanical", lambda: (d["k_frac"], d["freqs_hz"], d["a"],
                                          gp, "gap_near_frequency",
                                          "sym"))   # study 'mech sym'
        elif mech_backend == "surrogate_stub":
            G_m, f_m_c = float("nan"), float("nan")
        else:
            raise ValueError(f"unknown mech_backend {mech_backend}")
    except Exception as e:
        _stage("mechanical", "fail", str(e))
        rec.update(status="mech_failed", error=str(e),
                   optical_gap=G_o, mechanical_gap=0.0, score=-2.0,
                   optical_center_frequency=f_o_c,
                   mechanical_center_frequency=0.0)
        if cache is not None:
            cache[cid] = rec
        return rec
    if mech_backend != "surrogate_stub":
        _stage("mechanical", "done")

    _stage("score", "start")
    score = _score(G_o, G_m, f_o_c, f_m_c, f_o_target, f_m_target, targets)
    rec.update(status="success", optical_gap=float(G_o),
               mechanical_gap=float(G_m) if G_m == G_m else None,
               optical_center_frequency=float(f_o_c),
               mechanical_center_frequency=(float(f_m_c) if f_m_c == f_m_c else None),
               score=float(score))
    _stage("score", "done")
    if cache is not None:
        cache[cid] = rec
    return rec


def _gap_dict(gp):
    """A bandgap.Gap (or a dict of its fields) as plain floats."""
    get = gp.get if isinstance(gp, dict) else (lambda k: getattr(gp, k))
    return dict(found=bool(get("found")),
                normalized_gap=float(get("normalized_gap")),
                f_lower=float(get("f_lower")), f_upper=float(get("f_upper")),
                f_center=float(get("f_center")))


def _score(G_o, G_m, f_o_c, f_m_c, f_o_t, f_m_t, targets):
    s = targets["scoring"]
    gmin_o = targets["optical"]["min_gap"]
    gmin_m = targets["mechanical"]["min_gap"]
    # if mechanical not yet available (NaN), score on optical only (pre-screen)
    if G_m != G_m:
        base = G_o
        pen = s["lambda_optical"] * max(0.0, gmin_o - G_o) ** 2
        freqpen = s["lambda_optical_freq"] * ((f_o_c - f_o_t) / f_o_t) ** 2
        return base - pen - freqpen
    base = min(G_o, G_m)
    pen = (s["lambda_optical"] * max(0.0, gmin_o - G_o) ** 2
           + s["lambda_mech"] * max(0.0, gmin_m - G_m) ** 2)
    freqpen = (s["lambda_optical_freq"] * ((f_o_c - f_o_t) / f_o_t) ** 2
               + s["lambda_mech_freq"] * ((f_m_c - f_m_t) / f_m_t) ** 2)
    return base - pen - freqpen
