"""Minimal tests that run with numpy only (no MPB/COMSOL)."""
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import numpy as np
import json
import sqlite3
import tempfile

from geometry import (u_to_geometry, check_feasibility, check_fabricability,
                      phys_to_u, n_dim, rib_search_vars, RibGeometry)
from bandgap import largest_gap, gap_near_frequency, interval_gap, trusted_window
from optical_surrogate import optical_gap_surrogate
from objective import evaluate_candidate


def test_geometry_mapping_and_bounds():
    g = u_to_geometry([0.0, 0.0, 0.0, 0.0])
    assert g.a > 0 and g.w > 0 and g.hx > 0 and g.hy > 0
    g2 = u_to_geometry([1, 1, 1, 1])
    assert g2.a > g.a and g2.w > g.w


def test_feasibility_rejects_oversized_hole():
    # force a hole bigger than the beam -> infeasible
    g = u_to_geometry([0.0, 0.0, 1.0, 1.0])
    ok, reasons = check_feasibility(g)
    assert ok is False and len(reasons) > 0
    # rule since 2026-12-02: w - hy >= 2*min_feature, a - hx >= min_feature
    from geometry import Geometry, load_bounds
    mf = load_bounds()["feasibility"]["min_feature"]
    cell = dict(a=600e-9, w=700e-9, t=250e-9, hx=200e-9, hy=200e-9)
    assert check_feasibility(Geometry(**cell)) == (True, [])
    on_w = dict(cell, hy=cell["w"] - 2 * mf - 1e-12)        # just inside
    assert check_feasibility(Geometry(**on_w))[0] is True
    ok, reasons = check_feasibility(Geometry(**dict(cell, hy=cell["w"] - 2 * mf + 1e-9)))
    assert ok is False and reasons[0].startswith("sidewall w - hy")
    assert check_feasibility(Geometry(**dict(cell, hx=cell["a"] - mf - 1e-12)))[0] is True
    ok, reasons = check_feasibility(Geometry(**dict(cell, hx=cell["a"] - mf + 1e-9)))
    assert ok is False and reasons[0].startswith("bridge a - hx")


def test_largest_gap_detects_clean_gap():
    k = np.linspace(0, np.pi, 11)
    b1 = 0.20 + 0.01 * np.sin(k)
    b2 = 0.30 + 0.01 * np.cos(k)
    g = largest_gap(np.column_stack([b1, b2]))
    assert g.found and g.normalized_gap > 0.3


def test_surrogate_returns_telecom_gap():
    g = u_to_geometry([0.5, 0.6, 0.5, 0.6])
    r = optical_gap_surrogate(g)
    assert r["found"]
    assert 0.0 < r["normalized_gap"] < 1.0
    assert 1000 < r["center_wavelength_nm"] < 2400


def test_objective_end_to_end_surrogate():
    rec = evaluate_candidate([0.5, 0.6, 0.5, 0.6],
                             optical_backend="surrogate",
                             mech_backend="surrogate_stub")
    assert rec["status"] in ("success",)
    assert rec["optical_gap"] > 0
    assert "score" in rec


# ---- rib cell (celltype="rib"); no COMSOL needed ----------------------------
RIB_CELL = dict(a=570e-9, w=1747e-9, t=391e-9, s=254e-9, th=250e-9,
                r1=40e-9, r2=40e-9)
FAB_LIMITS = dict(min_feature=50e-9, min_gap=50e-9, min_thickness=50e-9,
                  max_etch_aspect=5.0, max_solid_aspect=5.0,
                  max_rib_slenderness=10.0, max_rib_overhang=10.0,
                  max_release_width=None)


def _rib(**change):
    return RibGeometry(**{**RIB_CELL, **change})


def _fab_codes(g, **limits):
    bounds = {"rib": {"fabrication": {**FAB_LIMITS, **limits}}}
    ok, failures = check_fabricability(g, bounds)
    assert ok == (len(failures) == 0)
    return [f["code"] for f in failures]


def _rib_u0():
    return phys_to_u(RIB_CELL, celltype="rib")


def test_rib_u_mapping_roundtrip():
    names = rib_search_vars()
    assert n_dim("hole") == 5 and n_dim("rib") == len(names)
    g = u_to_geometry(_rib_u0(), celltype="rib")
    assert set(g.as_dict()) == set(RIB_CELL)
    assert all(abs(g.as_dict()[k] - RIB_CELL[k]) < 1e-12 for k in names)
    lo = u_to_geometry([0.0] * len(names), celltype="rib").as_dict()
    hi = u_to_geometry([1.0] * len(names), celltype="rib").as_dict()
    assert all(hi[k] > lo[k] for k in names)
    for bad in ([0.5] * (len(names) + 1), [0.5] * (len(names) - 1)):
        try:
            u_to_geometry(bad, celltype="rib")
        except ValueError:
            pass
        else:
            raise AssertionError("wrong-length rib u accepted")


def test_rib_template_validity_rules():
    assert check_feasibility(_rib()) == (True, [])
    cases = {"GEOM_RIBS_MERGE": dict(t=570e-9),
             "GEOM_NO_RIB": dict(s=1747e-9),
             "GEOM_TIP_FILLET": dict(r2=200e-9),
             "GEOM_ROOT_FILLET": dict(r1=95e-9),
             "GEOM_FILLETS_MEET": dict(w=400e-9),
             "GEOM_NONPOSITIVE": dict(r1=0.0)}
    for code, change in cases.items():
        ok, reasons = check_feasibility(_rib(**change))
        assert ok is False and any(r.startswith(code) for r in reasons), code


def test_rib_fabricability_rules():
    assert _fab_codes(_rib()) == []
    assert "FAB_MIN_RIB_WIDTH" in _fab_codes(_rib(t=45e-9))
    assert "FAB_MIN_SPINE_WIDTH" in _fab_codes(_rib(s=40e-9))
    assert "FAB_MIN_RIB_ARM" in _fab_codes(_rib(w=340e-9))
    assert "FAB_MIN_GAP" in _fab_codes(_rib(t=530e-9))
    assert "FAB_MIN_THICKNESS" in _fab_codes(_rib(th=40e-9))
    assert _fab_codes(_rib(th=1000e-9)) == ["FAB_ETCH_ASPECT"]
    assert _fab_codes(_rib(t=70e-9)) == ["FAB_RIB_SLENDERNESS"]
    assert _fab_codes(_rib(th=60e-9)) == ["FAB_RIB_OVERHANG"]
    assert _fab_codes(_rib(s=45e-9, t=600e-9, a=900e-9)) == [
        "FAB_MIN_SPINE_WIDTH", "FAB_SOLID_ASPECT"]
    # thresholds are configurable; null switches a rule off
    assert _fab_codes(_rib(t=70e-9), max_rib_slenderness=None) == []
    assert _fab_codes(_rib(), max_release_width=300e-9) == ["FAB_RELEASE_WIDTH"]
    assert _fab_codes(_rib(), min_gap=200e-9) == ["FAB_MIN_GAP"]
    # the hole cell has no rules here
    assert check_fabricability(u_to_geometry([0.5, 0.6, 0.5, 0.6])) == (True, [])


def test_hole_cell_unchanged_by_rib_support():
    g = u_to_geometry([0.5, 0.6, 0.5, 0.6])
    assert set(g.as_dict()) == {"a", "w", "t", "hx", "hy"}
    rec = evaluate_candidate([0.5, 0.6, 0.5, 0.6],
                             optical_backend="surrogate",
                             mech_backend="surrogate_stub")
    assert "celltype" not in rec and set(rec["params"]) == set(g.as_dict())


def _fake_mech_bands():
    k = np.linspace(0, 1, 9)
    sym = np.column_stack([5e9 + 0.5e9 * k, 9e9 - 0.5e9 * k])
    anti = np.column_stack([4e9 + 0 * k, 7e9 + 0.2e9 * k, 12e9 + 0 * k])
    return k, sym, anti


def test_interval_gap_single_and_union():
    _, sym, anti = _fake_mech_bands()
    g = interval_gap([sym], 8e9)
    assert g.found and abs(g.f_lower - 5.5e9) < 1 and abs(g.f_upper - 8.5e9) < 1
    g = interval_gap([sym, anti], 8e9)       # 5.5-7.0 (24 %) beats 7.2-8.5
    assert g.found and abs(g.f_lower - 5.5e9) < 1 and abs(g.f_upper - 7.0e9) < 1
    assert trusted_window([sym, anti]) == (5.5e9, 8.5e9)
    missing = sym.copy()
    missing[3, :] = np.nan                   # a k-point with no modes
    assert not interval_gap([missing], 8e9).found
    assert not interval_gap([], 8e9).found


def _fake_optical_bands(k_frac):
    """6 'modes' per k: pseudo-mode, two guided bands below a 175-210 THz gap,
    an air band above it, two radiation-like modes above the light line."""
    from comsol_optics import C0
    k = np.asarray(k_frac, dtype=float)
    x = (k - k[0]) / (1.0 - k[0])
    thz = 1e12
    rad = C0 * k / (2 * 570e-9) * 1.05
    return np.column_stack([np.full_like(k, 2 * thz), (120 + 20 * x) * thz,
                            (150 + 25 * x ** 2) * thz, (230 - 20 * x ** 2) * thz,
                            rad, 1.2 * rad])


def test_guided_interval_gap_on_synthetic_bands():
    from comsol_optics import guided_interval_gap, rib_k_grid, optical_gap_tracked
    assert callable(optical_gap_tracked)     # hole function, moved here
    a = 570e-9
    k = rib_k_grid(a, 13)
    assert 0.4 < k[0] < 0.5 and k[-1] == 1.0
    assert abs(rib_k_grid(300e-9, 13)[0] - 0.244) < 0.01    # small a: start lower
    bands = _fake_optical_bands(k)
    g = guided_interval_gap(k, bands, a)
    assert g.found and abs(g.f_lower - 175e12) < 1e6 and abs(g.f_upper - 210e12) < 1e6
    assert abs(g.normalized_gap - 35.0 / 192.5) < 1e-9
    # a steep band crossing the gap leaves only unresolvable intervals
    x = (k - k[0]) / (1.0 - k[0])
    steep = np.column_stack([bands, (130 + 110 * x) * 1e12])
    assert not guided_interval_gap(k, steep, a).found
    # solver stopped below the light line at X: upper side untrusted
    cut = bands.copy()
    cut[-1, 3:] = np.nan
    assert not guided_interval_gap(k, cut, a).found
    # target above the zone-edge light line (a = 900 nm): no guided gap
    assert not guided_interval_gap(rib_k_grid(900e-9, 13), bands, 900e-9).found


def test_rib_objective_gates_and_no_solver():
    kw = dict(celltype="rib", optical_backend="none", mech_backend="surrogate_stub")
    rec = evaluate_candidate(_rib_u0(), **kw)
    assert rec["status"] == "no_solver" and rec["celltype"] == "rib"
    assert rec["optical_gap"] is None and rec["score"] == 0.0
    assert rec["mech_gap_mode"] == "complete"
    names = rib_search_vars()
    # t = a: the template cannot build it
    u_bad = phys_to_u({**RIB_CELL, "t": RIB_CELL["a"]}, celltype="rib")
    rec = evaluate_candidate(u_bad, **kw)
    assert rec["status"] == "infeasible" and rec["score"] == -10.0
    assert any(r.startswith("GEOM_") for r in rec["reasons"])
    # buildable but too slender for the shipped fabrication limits (if any)
    u_fab = phys_to_u({**RIB_CELL, "t": 100e-9, "w": 2900e-9}, celltype="rib")
    rec = evaluate_candidate(u_fab, **kw)
    if rec["status"] == "unfabricable":      # depends on bounds.yaml thresholds
        assert rec["score"] == -10.0 and rec["fab_failures"]
        assert all(f["code"].startswith("FAB_") for f in rec["fab_failures"])
        assert len(rec["reasons"]) == len(rec["fab_failures"])
    assert len(rec["u"]) == len(names)
    for backend in ("surrogate", "mpb"):     # hole-only optical backends
        try:
            evaluate_candidate(_rib_u0(), celltype="rib",
                               optical_backend=backend,
                               mech_backend="surrogate_stub")
        except ValueError:
            pass
        else:
            raise AssertionError(f"{backend} accepted for the rib cell")


def test_rib_objective_with_fake_comsol():
    import acoustic_comsol
    import objective_rib
    k, sym, anti = _fake_mech_bands()
    bands = {"mech sym": sym, "mech antisym": anti}
    calls = []

    def fake_mech(g, *, n_k=15, n_bands=12, template=None, study="mech sym", **kw):
        calls.append((study, os.path.basename(template), n_bands,
                      type(g).__name__))
        return dict(freqs_hz=bands[study], k_frac=k, a=g.a)

    def fake_opt(g, study, k_frac, n_bands, f_target, **kw):
        # kw: xsect / info, added with the cross-section switch
        calls.append((study, len(k_frac), n_bands))
        return _fake_optical_bands(k_frac)

    real_mech = acoustic_comsol.run_mechanical_comsol
    real_opt = objective_rib._solve_optical_bands
    acoustic_comsol.run_mechanical_comsol = fake_mech
    objective_rib._solve_optical_bands = fake_opt
    try:
        rec = evaluate_candidate(_rib_u0(), celltype="rib",
                                 optical_backend="comsol", mech_backend="comsol")
        rec_sym = evaluate_candidate(_rib_u0(), celltype="rib",
                                     optical_backend="none", mech_backend="comsol",
                                     rib_options=dict(mech_gap_mode="sym"))
    finally:
        acoustic_comsol.run_mechanical_comsol = real_mech
        objective_rib._solve_optical_bands = real_opt

    rib = ("omc_unitcell_rib.mph", 20, "RibGeometry")
    assert calls == [("opt TE", 13, 10), ("mech sym",) + rib,
                     ("mech antisym",) + rib, ("mech sym",) + rib]
    assert rec["status"] == "success"
    assert abs(rec["mechanical_gap"] - 0.24) < 1e-9           # complete gap
    assert sorted(rec["mech_gaps"]) == ["antisym", "complete", "sym"]
    assert abs(rec["optical_gap"] - 35.0 / 192.5) < 1e-6
    # score version 4: G_o + G_m - penalties. Optical gap 175-210 THz (18.2 %,
    # centre 192.5 THz): size penalty 10*(0.2 - 0.1818)^2, flat-top detuning
    # 9*r/(1 + r), r = (0.914/5)^8 (~1e-5). Mechanical gap 24 % centred at
    # 6.25 GHz: inside the 5-10 GHz window, and no 8 GHz centre term.
    g_o, f_t = 35.0 / 192.5, 299_792_458.0 / 1550e-9
    r = (abs(192.5e12 - f_t) / 5e12) ** 8
    lof = __import__("yaml").safe_load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "configs", "targets.yaml")))["scoring_rib"]["lambda_optical_freq"]   # shipped weight
    pens = 10.0 * (0.20 - g_o) ** 2 + lof * r / (1 + r)
    assert abs(rec["score"] - (g_o + 0.24 - pens)) < 1e-9
    assert rec["pen_window_m"] == 0.0 and rec["pen_lightcone_o"] == 0.0
    assert rec["pen_center_m"] == 0.0
    assert rec["score_version"] == 4 and rec_sym["score_version"] == 4
    assert rec_sym["optical_gap"] is None
    assert abs(rec_sym["mechanical_gap"] - 3.0 / 7.0) < 1e-9
    assert rec["id"] != rec_sym["id"]
    json.dumps(rec, allow_nan=False)                           # strict JSON


def test_optimizer_n_dim():
    from optimizer import RandomSampler
    assert len(RandomSampler().ask()) == 5
    assert len(RandomSampler(n_dim=4).ask()) == 4


def test_rib_results_use_their_own_database():
    import database
    assert database.db_path("hole") == database._DB
    assert database.db_path("rib") == database._DB_RIB != database._DB
    if "OMC_DB_PATH_RIB" not in os.environ:
        assert os.path.basename(database.db_path("rib")) == "runs_rib.sqlite3"
    rib = evaluate_candidate(_rib_u0(), celltype="rib", optical_backend="none",
                             mech_backend="surrogate_stub")
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "runs_rib.sqlite3")
        database.save_result(rib, path)
        loaded = database.load_completed_results(path)
        assert [r["id"] for r in loaded] == [rib["id"]]
        assert loaded[0]["celltype"] == "rib"
        c = sqlite3.connect(path)
        cols = [row[1] for row in c.execute("PRAGMA table_info(candidates)")]
        c.close()
        assert "celltype" not in cols and len(cols) == 13      # schema unchanged


# ---- rib optical scoring, score version 2: no centre window, Gaussian weight ----
F_T = 299_792_458.0 / 1550e-9                 # 193.414 THz


def _two_gap_bands(k_frac, a=570e-9, upper=(215.0, 240.0)):
    """Guided bands with resolvable gaps 130-150, 150-185 THz (centre 167.5)
    and upper[0]-upper[1] THz; flat bands, so each band is one frequency."""
    from comsol_optics import C0
    k = np.asarray(k_frac, dtype=float)
    cols = [130.0, 150.0, 185.0, upper[0], upper[1]]
    rad = C0 * k / (2 * a) * 1.05              # one mode above the light line
    return np.column_stack([np.full_like(k, f * 1e12) for f in cols] + [rad])


def test_freq_penalty_numbers():
    from comsol_optics import freq_penalty
    assert freq_penalty(F_T, F_T, 2e12) == 1.0                       # on target
    assert abs(freq_penalty(F_T + 2e12, F_T, 2e12) - np.exp(-1)) < 1e-15
    assert abs(freq_penalty(F_T - 2e12, F_T, 2e12) - np.exp(-1)) < 1e-15
    assert abs(freq_penalty(F_T + 4e12, F_T, 2e12) - np.exp(-4)) < 1e-15
    assert abs(freq_penalty(F_T + 1e12, F_T, 2e12) - np.exp(-0.25)) < 1e-15
    assert freq_penalty(0.0, F_T, 2e12) == 0.0                       # no gap
    for bad in (0.0, -1.0, float("nan")):
        try:
            freq_penalty(F_T, F_T, bad)
        except ValueError:
            pass
        else:
            raise AssertionError(f"tolerance {bad} accepted")


def test_gap_centre_window_is_gone_and_best_weighted_gap_is_chosen():
    from comsol_optics import (guided_interval_gap, guided_interval_gaps,
                               rib_k_grid, select_gap_by_penalized_size)
    a = 570e-9
    k = rib_k_grid(a, 13)
    # 1) gaps far from the target only: found now, weight ~ 0
    far = _two_gap_bands(k, upper=(186.0, 187.0))      # 185-186-187: unresolvable
    gaps = guided_interval_gaps(k, far, a)
    assert [(round(g.f_lower / 1e12), round(g.f_upper / 1e12)) for g in gaps] == [
        (130, 150), (150, 185)]
    gp, pen, cands = select_gap_by_penalized_size(gaps, F_T, 2e12)
    assert gp.found and pen < 1e-30 and len(cands) == 2
    # ... the windowed function is unchanged: found only inside its window
    assert guided_interval_gap(k, far, a, rel_tol=0.30).found
    assert not guided_interval_gap(k, far, a, rel_tol=0.05).found
    # 2) the other rules stay: wider than the resolvable step (11.4 THz here)
    assert all(g.gap_size > 11e12 for g in gaps)
    # 3) two gaps: the WIDER one (150-185, 20.9 %) loses to the narrower one
    #    near the target (188-200, 6.2 %, centre 194 THz) because of the weight
    two = _two_gap_bands(k, upper=(188.0, 200.0))
    gaps = guided_interval_gaps(k, two, a)
    widest = max(gaps, key=lambda g: g.normalized_gap)
    assert round(widest.f_center / 1e12, 1) == 167.5
    gp, pen, cands = select_gap_by_penalized_size(gaps, F_T, 2e12)
    assert (round(gp.f_lower / 1e12), round(gp.f_upper / 1e12)) == (188, 200)
    assert abs(pen - np.exp(-((194e12 - F_T) / 2e12) ** 2)) < 1e-12
    assert [c["chosen"] for c in cands] == [True] + [False] * (len(cands) - 1)
    assert cands[0]["penalized_gap"] == max(c["penalized_gap"] for c in cands)
    assert abs(cands[0]["penalized_gap"] - gp.normalized_gap * pen) < 1e-15
    # a very wide tolerance gives back "the widest gap"
    wide, pen_w, _ = select_gap_by_penalized_size(gaps, F_T, 1e15)
    assert round(wide.f_center / 1e12, 1) == 167.5 and pen_w > 0.99
    # no gap at all
    gp, pen, cands = select_gap_by_penalized_size([], F_T, 2e12)
    assert not gp.found and pen == 0.0 and cands == []


def _rib_with_fakes(optical_bands, **kw):
    """evaluate_candidate (rib, optical comsol) on fake solvers."""
    import acoustic_comsol
    import comsol_client
    import objective_rib
    k, sym, anti = _fake_mech_bands()
    bands = {"mech sym": sym, "mech antisym": anti}
    real = (acoustic_comsol.run_mechanical_comsol, objective_rib._solve_optical_bands,
            comsol_client.template_path)
    acoustic_comsol.run_mechanical_comsol = (
        lambda g, *, n_k=15, n_bands=12, template=None, study="mech sym", **o:
        dict(freqs_hz=bands[study], k_frac=k, a=g.a))
    objective_rib._solve_optical_bands = (
        lambda g, study, k_frac, n_bands, f_target, **o: optical_bands(k_frac))
    comsol_client.template_path = lambda *a, **o: "omc_unitcell_rib.mph"
    try:
        return evaluate_candidate(_rib_u0(), celltype="rib",
                                  **{"optical_backend": "comsol",
                                     "mech_backend": "comsol", **kw})
    finally:
        (acoustic_comsol.run_mechanical_comsol, objective_rib._solve_optical_bands,
         comsol_client.template_path) = real


def test_rib_score_v4_terms_and_sum():
    """Score version 4: G_o + G_m minus five separate penalties (flat-top
    detuning, no 8 GHz centre term); version-3 weights still score as v3."""
    import objective_rib
    targets = dict(optical=dict(min_gap=0.20), mechanical=dict(min_gap=0.20),
                   scoring=dict(lambda_optical=10.0, lambda_mech=10.0,
                                lambda_optical_freq=1.0, lambda_mech_freq=1.0))
    w = objective_rib.rib_score_weights(targets)
    assert w == dict(gmin_o=0.2, gmin_m=0.2, lambda_optical=10.0, lambda_mech=10.0,
                     lambda_optical_freq=9.0, optical_freq_tol_THz=5.0,
                     optical_freq_power=8.0,
                     lambda_light_cone=2000.0, lambda_mech_window=2000.0,
                     mech_window_GHz=[5.0, 10.0])          # rib defaults; hole's lof = 1 unused
    assert "lambda_mech_freq" not in w                     # no 8 GHz centre term
    assert objective_rib.SCORE_VERSION == 4
    w3 = objective_rib.rib_score_weights(targets, version=3)   # an older record's set
    assert w3 == dict(gmin_o=0.2, gmin_m=0.2, lambda_optical=10.0, lambda_mech=10.0,
                      lambda_mech_freq=1.0, lambda_optical_freq=9.0,
                      lambda_light_cone=2000.0, lambda_mech_window=2000.0,
                      mech_window_GHz=[5.0, 10.0])
    a = 570e-9                                             # light line at X: 263 THz
    kw = dict(a=a, f_o_target=F_T, f_m_target=8e9, weights=w)
    score = lambda *args: objective_rib.rib_score(*args, **kw)   # noqa: E731

    # the two gaps ADD (versions 1 and 2 took the smaller one)
    s, terms = score(0.30, F_T, True, 0.25, 8e9, True)
    assert abs(s - 0.55) < 1e-15 and all(v == 0.0 for v in terms.values())
    assert s > min(0.30, 0.25)
    # size penalties, each on its own gap
    s, terms = score(0.10, F_T, True, 0.15, 8e9, True)
    assert abs(terms["pen_size_o"] - 10 * 0.10 ** 2) < 1e-15
    assert abs(terms["pen_size_m"] - 10 * 0.05 ** 2) < 1e-15
    assert abs(s - (0.25 - 0.1 - 0.025)) < 1e-15
    # detuning: flat-top, subtracted outside the gap term
    #   lof * [1 - 1/(1 + (|df|/f_tol)^8)], lof = 9, f_tol = 5 THz
    det = lambda df: score(0.30, F_T + df, True, 0.25, 8e9, True)[1]["pen_detune_o"]  # noqa: E731
    assert det(0.0) == 0.0
    assert det(1e12) < 3e-5 and det(2.5e12) < 0.04         # flat inside the tolerance
    assert abs(det(5e12) - 4.5) < 1e-9                     # lof/2 at f_tol
    assert abs(det(10e12) - 9.0 * (1 - 1 / 257.0)) < 1e-9  # saturated: 8.965
    assert abs(det(4e12) - 9.0 * (1 - 1 / (1 + 0.8 ** 8))) < 1e-9
    assert abs(det(100e12) - 9.0) < 1e-8 and det(100e12) <= 9.0
    for df in (0.5e12, 3e12, 5e12, 7e12, 20e12):           # symmetric in +/- df
        assert abs(det(df) - det(-df)) < 1e-9
    xs = [det(i * 0.25e12) for i in range(120)]
    assert all(b >= a_ for a_, b in zip(xs, xs[1:]))       # monotonic in |df|
    s, terms = score(0.30, F_T + 10e12, True, 0.25, 8e9, True)
    assert abs(s - (0.55 - terms["pen_detune_o"])) < 1e-12
    w2thz = dict(w, optical_freq_tol_THz=2.0)              # the tolerance is a weight
    assert abs(objective_rib.optical_terms(0.3, F_T - 2e12, F_T, a, w2thz)["pen_detune_o"]
               - 4.5) < 1e-9
    # version-3 weights: the quadratic of that version
    assert abs(objective_rib.optical_terms(0.3, F_T + 10e12, F_T, a, w3)["pen_detune_o"]
               - 9.0 * (10e12 / F_T) ** 2) < 1e-15
    # light cone: centre above c/2a
    ll = 299_792_458.0 / (2 * a)
    _, terms = score(0.30, 1.05 * ll, True, 0.25, 8e9, True)
    assert abs(terms["pen_lightcone_o"] - 2000 * 0.05 ** 2) < 1e-9          # = 5
    assert score(0.30, ll, True, 0.25, 8e9, True)[1]["pen_lightcone_o"] == 0.0
    assert score(0.30, 0.9 * ll, True, 0.25, 8e9, True)[1]["pen_lightcone_o"] == 0.0
    # mechanical window [5, 10] GHz: quadratic in the fractional excess
    win = lambda f: score(0.30, F_T, True, 0.25, f, True)[1]["pen_window_m"]   # noqa: E731
    assert win(5e9) == 0.0 and win(7.3e9) == 0.0 and win(10e9) == 0.0
    assert abs(win(4e9) - 2000 * 0.2 ** 2) < 1e-9          # (5-4)/5  -> 80
    assert abs(win(12e9) - 2000 * 0.2 ** 2) < 1e-9         # (12-10)/10 -> 80
    assert abs(win(4.5e9) - 2000 * 0.1 ** 2) < 1e-9 and abs(win(11e9) - 2000 * 0.01) < 1e-9
    # no 8 GHz centre term: anywhere in the window scores the same,
    # whatever mechanical.target_frequency_GHz says
    for f_m in (5e9, 6e9, 8e9, 10e9):
        for f_m_t in (8e9, 6e9):
            s, terms = objective_rib.rib_score(0.30, F_T, True, 0.25, f_m, True, a=a,
                                               f_o_target=F_T, f_m_target=f_m_t, weights=w)
            assert terms["pen_center_m"] == 0.0 and abs(s - 0.55) < 1e-15
    # ... while a version-3 record's weights still give that term
    s3, t3 = objective_rib.rib_score(0.30, F_T, True, 0.25, 6e9, True, a=a,
                                     f_o_target=F_T, f_m_target=8e9, weights=w3)
    assert abs(t3["pen_center_m"] - 0.25 ** 2) < 1e-15 and abs(s3 - (0.55 - 0.0625)) < 1e-15
    # a gap that was searched for but not found
    s, terms = score(0.0, 0.0, False, 0.25, 8e9, True)     # optical
    assert abs(terms["pen_size_o"] - 0.4) < 1e-15 and terms["pen_detune_o"] == 0.0
    assert terms["pen_lightcone_o"] == 0.0 and abs(s - (0.25 - 0.4)) < 1e-15
    big = dict(kw, a=1000e-9)                              # target above c/2a = 150 THz
    t2 = objective_rib.rib_score(0.0, 0.0, False, 0.25, 8e9, True, **big)[1]
    assert abs(t2["pen_lightcone_o"] - 2000 * ((F_T - 149.896229e12) / 149.896229e12) ** 2) < 1e-3
    s, terms = score(0.30, F_T, True, 0.0, 0.0, False)     # mechanical
    assert abs(terms["pen_size_m"] - 0.4) < 1e-15 and terms["pen_window_m"] == 0.0
    assert terms["pen_center_m"] == 0.0 and abs(s - (0.30 - 0.4)) < 1e-15
    # physics that was not solved: only the other gap's terms
    nan = float("nan")
    s, terms = score(0.30, F_T, True, nan, nan, False)
    assert abs(s - 0.30) < 1e-15 and terms["pen_size_m"] is None and terms["pen_window_m"] is None
    s, terms = score(nan, nan, False, 0.25, 4e9, True)
    assert abs(s - (0.25 - 80)) < 1e-9 and terms["pen_detune_o"] is None
    assert score(nan, nan, False, nan, nan, False) == (0.0, dict.fromkeys(terms))

    # the same light-cone and window numbers as scripts/run_opt_comsol.py
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
    import matplotlib
    matplotlib.use("Agg")
    import run_opt_comsol as hole
    assert hole.LAMBDA_LIGHTCONE == 2000.0
    assert (hole.MECH_F_MIN, hole.MECH_F_MAX) == (5e9, 10e9)
    for f_c, aa in ((F_T + 10e12, 570e-9), (F_T - 25e12, 700e-9), (240e12, 700e-9),
                    (200e12, 900e-9)):
        o = objective_rib.optical_terms(0.30, f_c, F_T, aa, w)
        ref_lc = hole.LAMBDA_LIGHTCONE * max(
            0.0, (f_c - 299_792_458.0 / (2 * aa)) / (299_792_458.0 / (2 * aa))) ** 2
        assert abs(o["pen_lightcone_o"] - ref_lc) < 1e-12
    # on target the whole score is the hole loop's (both detuning terms are
    # 0 there; its size penalties are not triggered here)
    for f_m in (5.5e9, 8e9, 9.5e9):           # in the window (its weight there is 0)
        ref = hole.score_result(0.30, 0.25, hole.OPT_F_TARGET, f_m, a=570e-9,
                                g_min_mech_ghz=None)      # the ratio G_m
        mine = objective_rib.rib_score(0.30, F_T, True, 0.25, f_m, True, a=570e-9,
                                       f_o_target=F_T, f_m_target=8e9, weights=w)[0]
        assert abs(mine - ref) < 1e-9, f_m
    # weights: the rib block of targets.yaml, validated
    t2 = dict(targets, scoring_rib=dict(lambda_optical_freq=3.0, mech_window_GHz=[6, 9]))
    w2 = objective_rib.rib_score_weights(t2)
    assert w2["lambda_optical_freq"] == 3.0 and w2["mech_window_GHz"] == [6.0, 9.0]
    assert w2["lambda_light_cone"] == 2000.0 and w2["optical_freq_tol_THz"] == 5.0
    t3 = dict(targets, scoring_rib=dict(optical_freq_tol_THz=3.0))
    assert objective_rib.rib_score_weights(t3)["optical_freq_tol_THz"] == 3.0
    for bad in (dict(lambda_optcal_freq=1.0), dict(mech_window_GHz=[10, 5]),
                dict(lambda_light_cone=-1.0), dict(optical_freq_tol_THz=0.0)):
        try:
            objective_rib.rib_score_weights(dict(targets, scoring_rib=bad))
        except ValueError:
            pass
        else:
            raise AssertionError(f"scoring_rib {bad} accepted")
    import yaml
    with open(os.path.join(os.path.dirname(__file__), "..", "configs", "targets.yaml")) as fh:
        shipped = yaml.safe_load(fh)
    # every rib key is spelled out there (the values are the user's to tune)
    assert set(shipped["scoring_rib"]) == set(objective_rib.RIB_SCORING_DEFAULTS)
    objective_rib.rib_score_weights(shipped)
    assert shipped["scoring"]["lambda_optical_freq"] == 1.0          # hole: untouched


def test_rib_gap_choice_and_record_under_v4():
    """The candidate with the largest optical score contribution is scored;
    the record carries the terms."""
    import objective_rib
    from comsol_optics import guided_interval_gaps, rib_k_grid, select_gap_by_value
    a = 570e-9
    k = rib_k_grid(a, 13)
    import objective as obj
    w = objective_rib.rib_score_weights(obj._load("targets.yaml"))
    value = lambda gp: objective_rib.optical_terms(   # noqa: E731
        gp.normalized_gap, gp.f_center, F_T, a, w)["value"]
    # 150-185 THz (20.9 %, 26 THz below target) against 188-200 THz (6.2 %, on target)
    gaps = guided_interval_gaps(k, _two_gap_bands(k, upper=(188.0, 200.0)), a)
    gp, cands = select_gap_by_value(gaps, value, F_T)
    lof = w["lambda_optical_freq"]                                   # shipped weight
    flat = lambda df, lof=lof: lof * (1 - 1 / (1 + (abs(df) / 5e12) ** 8))   # noqa: E731
    v_wide = 35 / 167.5 - flat(167.5e12 - F_T)                         # 0.209 - lof
    v_near = 12 / 194.0 - 10 * (0.2 - 12 / 194.0) ** 2 - flat(194e12 - F_T)
    assert abs(cands[0]["value"] - max(v_wide, v_near)) < 1e-12
    assert v_near > v_wide                # the on-target gap wins: flat-top penalty
    assert abs(flat(167.5e12 - F_T) - lof) < 1e-4 and flat(194e12 - F_T) < 1e-6
    assert round(gp.f_center / 1e12, 1) == 194.0 and cands[0]["chosen"]
    assert [c["chosen"] for c in cands] == [True, False, False]
    assert all("value" in c and "freq_penalty" not in c for c in cands)
    # with a weak detuning weight the wide off-target gap is chosen instead
    w_weak = dict(w, lambda_optical_freq=0.05)
    gp9, _ = select_gap_by_value(gaps, lambda g_: objective_rib.optical_terms(
        g_.normalized_gap, g_.f_center, F_T, a, w_weak)["value"], F_T)
    assert round(gp9.f_center / 1e12, 1) == 167.5
    # ... as with the weights of a version-3 record (quadratic detuning)
    w3 = objective_rib.rib_score_weights(obj._load("targets.yaml"), version=3)
    gp3, _ = select_gap_by_value(gaps, lambda g_: objective_rib.optical_terms(
        g_.normalized_gap, g_.f_center, F_T, a, w3)["value"], F_T)
    assert round(gp3.f_center / 1e12, 1) == 167.5
    assert select_gap_by_value([], value, F_T)[1] == []

    rec = _rib_with_fakes(lambda kk: _two_gap_bands(kk, upper=(188.0, 200.0)))
    assert rec["status"] == "success", rec.get("error")
    assert rec["score_version"] == 4 and rec["score_weights"] == w
    assert abs(rec["optical_center_frequency"] - 194e12) < 1.0
    assert abs(rec["optical_gap"] - 12 / 194.0) < 1e-12
    assert rec["optical_gap_effective"] == rec["optical_gap"] == rec["optical_gap_unpenalized"]
    det = flat(194e12 - F_T)
    assert abs(rec["pen_detune_o"] - det) < 1e-12 and rec["optical_freq_penalty"] == rec["pen_detune_o"]
    size = 10 * (0.2 - 12 / 194.0) ** 2
    assert abs(rec["pen_size_o"] - size) < 1e-12 and rec["pen_lightcone_o"] == 0.0
    # mechanics of the fake: complete gap 5.5-7.0 GHz (24 %), centre 6.25 GHz:
    # in the window, and no penalty for being 1.75 GHz from 8 GHz
    assert rec["pen_size_m"] == 0.0 and rec["pen_window_m"] == 0.0
    assert rec["pen_center_m"] == 0.0
    assert abs(rec["score"] - (12 / 194.0 + 0.24 - size - det)) < 1e-9
    assert rec["optical_tol_thz"] is None and rec["optical_rel_tol"] is None
    assert len(rec["optical_gap_candidates"]) == 3
    json.dumps(rec, allow_nan=False)
    # no optical gap at all: size penalty only (centre taken as the target)
    none = _rib_with_fakes(lambda kk: _two_gap_bands(kk)[:, :1])   # one band only
    assert none["optical_gap"] == 0.0 and abs(none["pen_size_o"] - 0.4) < 1e-12
    assert none["pen_detune_o"] == 0.0 and none["pen_lightcone_o"] == 0.0
    # mechanics only: the window term applies there too
    mech = _rib_with_fakes(lambda kk: None, optical_backend="none")
    assert mech["optical_gap"] is None and mech["pen_size_o"] is None
    assert mech["score_version"] == 4
    assert abs(mech["score"] - 0.24) < 1e-9


def test_deprecated_rib_options_warn_and_are_ignored():
    import warnings
    near = lambda k: _two_gap_bands(k, upper=(188.0, 200.0))     # noqa: E731
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        ref = _rib_with_fakes(near)
    assert not [w for w in seen if "deprecated" in str(w.message)]
    for name, val in (("optical_tol_thz", 2.0), ("optical_tol_thz", 500.0),
                      ("optical_rel_tol", 0.001)):
        with warnings.catch_warnings(record=True) as seen:
            warnings.simplefilter("always")
            old = _rib_with_fakes(near, rib_options={name: val})
        assert any(issubclass(w.category, FutureWarning) and name in str(w.message)
                   and "ignored" in str(w.message) for w in seen), name
        # ignored: same id, same gap, same score
        assert old["id"] == ref["id"] and old["score"] == ref["score"], name
        assert old["optical_center_frequency"] == ref["optical_center_frequency"]
        assert old["optical_tol_thz"] is None
    # the loop script still accepts both keys in a config
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
    import matplotlib
    matplotlib.use("Agg")
    import run_opt_comsol_rib as loop
    assert loop._rib_options(dict(rib=dict(optical_rel_tol=0.3, optical_tol_thz=5.0,
                                           n_k=9)))["n_k"] == 9
    # the shipped rib configs carry neither key any more
    import yaml
    cfg_dir = os.path.join(os.path.dirname(__file__), "..", "configs")
    for name in ("run_one_rib", "run_loop_rib", "run_opt_comsol_rib", "run_batch_rib",
                 "run_one_rib_tidy3d", "run_opt_comsol_rib_tidy3d"):
        with open(os.path.join(cfg_dir, name + ".yaml")) as fh:
            rib = yaml.safe_load(fh)["rib"]
        assert "optical_tol_thz" not in rib and "optical_rel_tol" not in rib, name


def test_score_version_keeps_ids_and_warm_starts_apart():
    import objective_rib
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
    import matplotlib
    matplotlib.use("Agg")
    import run_opt_comsol_rib as loop
    assert objective_rib.score_version("none") == objective_rib.score_version("comsol") == 4
    rec = _rib_with_fakes(lambda k: _two_gap_bands(k, upper=(188.0, 200.0)))
    base = ("comsol", "comsol", "complete", 15, 20, "opt TE", 13, 10, 0.30,
            "n=2.3860|xsect=rect|z=even")
    v1, v2 = objective_rib._rib_id(_rib_u0(), base), objective_rib._rib_id(
        _rib_u0(), base + ("score=v2|otol=2THz",))
    v3 = objective_rib._rib_id(_rib_u0(), base + ("score=v3",))
    assert rec["id"] not in (v1, v2, v3)                   # never replaces v1 / v2 / v3
    assert rec["id"] == objective_rib._rib_id(_rib_u0(), base + ("score=v4",))
    # mechanics-only records changed score too (window term): new id as well
    none = evaluate_candidate(_rib_u0(), celltype="rib", optical_backend="none",
                              mech_backend="surrogate_stub")
    legacy = ("none", "surrogate_stub", "complete", 15, 20, "opt TE", 13, 10, 0.30)
    assert none["score_version"] == 4
    assert none["id"] == objective_rib._rib_id(_rib_u0(), legacy + ("score=v4",))
    assert none["id"] != objective_rib._rib_id(_rib_u0(), legacy)
    assert none["id"] != objective_rib._rib_id(_rib_u0(), legacy + ("score=v3",))
    # warm start filter: version and weights
    w = rec["score_weights"]
    same = loop._same_scoring
    v1_rec = dict(status="success", score=0.5, params=rec["params"])        # no marker
    v2_rec = dict(v1_rec, score_version=2, optical_tol_thz=5.0, score=0.4)
    import objective as obj
    w3 = objective_rib.rib_score_weights(obj._load("targets.yaml"), version=3)
    v3_rec = dict(rec, score_version=3, score_weights=w3, score=0.3)
    assert same(rec, 4, w) and not same(v1_rec, 4, w) and not same(v2_rec, 4, w)
    assert not same(v3_rec, 4, w) and not same(rec, 3, w3) and same(v3_rec, 3, w3)
    assert not same(dict(v3_rec, score_version=4), 4, w)   # v3 weights are not v4's
    assert same(v1_rec, 1, w) and same(v2_rec, 2, w)
    other = dict(rec, score_weights=dict(w, lambda_optical_freq=1.0))
    assert not same(other, 4, w)                           # other weights: other objective
    assert not same(dict(rec, score_weights=dict(w, optical_freq_tol_THz=2.0)), 4, w)
    assert not same(dict(rec, score_weights=dict(w, optical_freq_power=4.0)), 4, w)
    assert not same(dict(rec, score_weights=None), 4, w)
    assert same(json.loads(json.dumps(rec)), 4, w)         # survives the JSON round trip
    try:
        import optuna  # noqa: F401
    except ImportError:
        print("  (warm-start seeding skipped: optuna not installed)")
        return
    from geometry import load_bounds

    class FakeStudy:
        def __init__(self):
            self.trials = []

        def add_trial(self, trial):
            self.trials.append(trial)

    prior = [dict(rec, score=0.11), dict(other, score=0.12), v1_rec, v2_rec, v3_rec,
             dict(rec, score=0.13, status="infeasible")]
    opt = type("O", (), {})()
    opt.study = FakeStudy()
    n = loop._warm_start(opt, prior, load_bounds(), len(rec["u"]), version=4, weights=w)
    assert n == 1 and [t.value for t in opt.study.trials] == [0.11]


def test_hole_scoring_is_unchanged_by_the_rib_score_change():
    """objective._score and run_opt_comsol.score_result against independent
    re-statements of their formulas, and no rib key in a hole record.
    (run_opt_comsol's detuning penalty is the rib's flat-top one since score
    version 2 of that loop, 2026-12-02; objective._score is unchanged.)"""
    import objective
    targets = objective._load("targets.yaml")
    f_t = 299_792_458.0 / (targets["optical"]["target_wavelength_nm"] * 1e-9)
    s = targets["scoring"]
    assert (s["lambda_optical"], s["lambda_mech"], s["lambda_optical_freq"],
            s["lambda_mech_freq"]) == (10.0, 10.0, 1.0, 1.0)
    rng = np.random.default_rng(7)
    for _ in range(200):
        G_o, G_m = rng.uniform(0, 0.4, 2)
        f_o, f_m = f_t * rng.uniform(0.6, 1.4), 8e9 * rng.uniform(0.3, 2.0)
        ref = (min(G_o, G_m) - 10 * max(0, 0.2 - G_o) ** 2 - 10 * max(0, 0.2 - G_m) ** 2
               - ((f_o - f_t) / f_t) ** 2 - ((f_m - 8e9) / 8e9) ** 2)
        assert abs(objective._score(G_o, G_m, f_o, f_m, f_t, 8e9, targets) - ref) < 1e-12
        ref1 = G_o - 10 * max(0, 0.2 - G_o) ** 2 - ((f_o - f_t) / f_t) ** 2
        assert abs(objective._score(G_o, float("nan"), f_o, f_m, f_t, 8e9, targets) - ref1) < 1e-12
    rec = evaluate_candidate([0.5, 0.6, 0.5, 0.6], optical_backend="surrogate",
                             mech_backend="surrogate_stub")
    for key in ("score_version", "score_weights", "optical_tol_thz", "optical_freq_penalty",
                "optical_gap_effective", "optical_gap_candidates", "pen_size_o",
                "pen_detune_o", "pen_lightcone_o", "pen_size_m", "pen_window_m",
                "pen_center_m"):
        assert key not in rec, key
    # the hole loop: its constants, and the rib's flat-top detuning penalty
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
    import matplotlib
    matplotlib.use("Agg")
    import run_opt_comsol as hole
    assert (hole.G_MIN_OPT, hole.G_MIN_MECH, hole.LAMBDA_OPT, hole.LAMBDA_MECH,
            hole.LAMBDA_OPT_F, hole.LAMBDA_MECH_F, hole.LAMBDA_LIGHTCONE) == (
        0.15, 0.20, 20.0, 5.0, 2000.0, 2000.0, 2000.0)
    assert (hole.OPT_F_TOL_HZ, hole.OPT_F_POWER, hole.G_MIN_MECH_GHZ,
            hole.HOLE_SCORE_VERSION) == (2e12, 8.0, 1.6, 6)
    assert not hasattr(hole, "LAMBDA_OPT_F_TAIL")          # the tail was removed
    assert (hole.hole_score_version(), hole.hole_score_version(None)) == (6, 6)
    # sentinels rank below every real cell: infeasible < failed < floor
    assert hole.INFEASIBLE_SCORE < hole.FAILED_SCORE < hole.REAL_SCORE_FLOOR < -2000 - 2000

    def close(x, y, tol=1e-10):       # the flat top reaches 2000
        return abs(x - y) <= tol * max(1.0, abs(y))
    for _ in range(200):
        G_o, G_m = rng.uniform(0, 0.4, 2)
        f_o, a = f_t * rng.uniform(0.6, 1.4), rng.uniform(500e-9, 900e-9)
        ll = 299_792_458.0 / (2 * a)
        r = (abs(f_o - f_t) / 2e12) ** 8
        ref = (G_o + G_m - 20 * max(0, 0.15 - G_o) ** 2 - 5 * max(0, 0.20 - G_m) ** 2
               - 2000 * r / (1 + r) - 2000 * max(0, (f_o - ll) / ll) ** 2)
        # ratio mechanical term (g_min_mech_ghz=None)
        # (3 GHz is below the 5-10 GHz window: its penalty, off here)
        assert close(hole.score_result(G_o, G_m, f_o, 3e9, a=a, g_min_mech_ghz=None,
                                       lambda_mech_window=0.0), ref)
        # default: the mechanical gap as its width in GHz, and the window
        f_m = rng.uniform(2e9, 15e9)
        df = G_m * f_m * 1e-9
        win = 2000 * (max(0, (5e9 - f_m) / 5e9) ** 2 + max(0, (f_m - 10e9) / 10e9) ** 2)
        ref_ghz = (ref - G_m + 5 * max(0, 0.20 - G_m) ** 2
                   + df - max(0, 1.6 - df) ** 2 / 1.6 - win)
        assert close(hole.score_result(G_o, G_m, f_o, f_m, a=a), ref_ghz)
        assert close(hole.score_result(G_o, G_m, f_o, f_m, a=a, lambda_mech_window=0.0),
                     ref_ghz + win)
        df2 = max(0, 2.0 - df) ** 2 / 2.0
        assert close(hole.score_result(G_o, G_m, f_o, f_m, a=a, g_min_mech_ghz=2.0),
                     ref_ghz + max(0, 1.6 - df) ** 2 / 1.6 - df2)
        # other weights through the keywords
        r2 = (abs(f_o - f_t) / 8e12) ** 8
        ref2 = ref + 2000 * r / (1 + r) - 1.5 * r2 / (1 + r2)
        assert close(hole.score_result(G_o, G_m, f_o, 3e9, a=a, lambda_opt_f=1.5,
                                       opt_f_tol_hz=8e12, g_min_mech_ghz=None,
                                       lambda_mech_window=0.0), ref2)
        # the optical part is optical_value (the gap choice's value)
        ref_o = G_o - 20 * max(0, 0.15 - G_o) ** 2 - 2000 * r / (1 + r) \
            - 2000 * max(0, (f_o - ll) / ll) ** 2
        assert close(hole.optical_value(G_o, f_o, a, g_min_opt=0.15), ref_o)
    assert hole.score_result(float("nan"), 0.2, f_t, 8e9) == hole.FAILED_SCORE
    # the worst plausible real cell (off target, no gaps, f_m far above the
    # window, gap above the light line) still beats a failed cell
    worst = hole.score_result(0.0, 0.01, 260e12, 40e9, a=400e-9)
    assert worst == hole.REAL_SCORE_FLOOR > hole.FAILED_SCORE
    assert hole.score_result(0.0, 0.0, 150e12, 0.0) > -2003     # off target, no gaps
    # no mechanical gap (G_m = 0, f_m = 0) costs g_min_mech_GHz
    assert abs(hole.score_result(0.2, 0.0, f_t, 0.0) - (0.2 - 1.6)) < 1e-12
    # window: 0 inside 5-10 GHz, the rib's values outside, none without a gap
    for f_m, pen in ((8e9, 0.0), (10.5e9, 5.0), (11e9, 20.0), (4.5e9, 20.0)):
        s0 = hole.score_result(0.2, 0.25, f_t, f_m, lambda_mech_window=0.0)
        assert abs(s0 - hole.score_result(0.2, 0.25, f_t, f_m) - pen) < 1e-9, f_m
    assert hole.score_result(0.2, 0.0, f_t, 3e9) == hole.score_result(
        0.2, 0.0, f_t, 3e9, lambda_mech_window=0.0)
    assert hole.mech_gap_ghz(0.25, 5.65e9) == 0.25 * 5.65
    # the same penalty as the rib (objective_rib.optical_terms, version 4),
    # with this loop's height and tolerance
    import objective_rib
    w = dict(objective_rib.rib_score_weights(targets),
             lambda_optical_freq=hole.LAMBDA_OPT_F,
             optical_freq_tol_THz=hole.OPT_F_TOL_HZ * 1e-12)
    for d_thz in (-60, -7.5, -5, -2, 0, 3, 5, 6, 40):
        f_o = f_t + d_thz * 1e12
        assert close(hole.optical_detune_penalty(f_o),
                     objective_rib.optical_terms(0.3, f_o, f_t, 600e-9, w)
                     ["pen_detune_o"], 1e-12), d_thz
    # flat top: ~0 inside the tolerance, half at it, the full height far away
    pen = hole.optical_detune_penalty
    assert pen(hole.OPT_F_TARGET) == 0.0 and pen(f_t) < 1e-9
    assert pen(f_t + 1e12) < 8.0                    # 1 THz (~8 nm): 2000/257
    assert abs(pen(f_t - 2e12) - 1000.0) < 1e-9
    assert abs(pen(f_t + 60e12) - 2000.0) < 1e-6
    f1650, f1874 = 299_792_458.0 / 1650e-9, 299_792_458.0 / 1874e-9
    assert 2000 - 0.01 < pen(f1650) <= pen(f1874) <= 2000      # flat: no tail
    # the removed tail keys are rejected, not silently ignored
    try:
        hole.score_result(0.2, 0.2, f_t, 8e9, lambda_opt_f_tail=1.0)
        raise AssertionError("lambda_opt_f_tail accepted")
    except TypeError:
        pass
    # the hole gap function keeps its centre window by default; the hole loop
    # turns it off (rel_tol=inf) and charges the detuning penalty instead
    from comsol_optics import optical_gap_tracked
    assert not optical_gap_tracked(np.array([[100e12, 120e12]])).found
    assert optical_gap_tracked(np.array([[100e12, 120e12]]),
                               rel_tol=float("inf")).found
    assert optical_gap_tracked(np.array([[170e12, 215e12]])).found


def test_hole_loop_fixed_t():
    """run_opt_comsol fixed_t: the optimizer searches a, w, hx, hy only, u[4]
    is pinned, only same-thickness priors seed it, and a fixed_t outside the
    bounds stops the run before COMSOL starts."""
    import subprocess
    import yaml
    from geometry import load_bounds
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
    import matplotlib
    matplotlib.use("Agg")
    import run_opt_comsol as hole

    bounds = load_bounds()
    tb = bounds["variables"]["t"]
    fixed_t = 0.5 * (tb["min"] + tb["max"])
    u4 = (fixed_t - tb["min"]) / (tb["max"] - tb["min"])
    assert list(hole._search_dims(fixed_t)) == [0, 1, 2, 3]
    assert list(hole._search_dims(None)) == [0, 1, 2, 3, 4]

    # Halton fallback: u[4] is the fixed value (0.5 = mid-range without it)
    halton = ("halton", hole.HaltonSampler(seed=0))
    u, _ = hole.opt_ask(halton, u4)
    assert len(u) == 5 and u[4] == u4
    assert abs(u_to_geometry(u, bounds).t - fixed_t) < 1e-15
    assert hole.opt_ask(halton)[0][4] == 0.5

    p = dict(a=600e-9, w=700e-9, hx=150e-9, hy=200e-9)
    prior = [dict(params=dict(p, t=t), status="success", G_o=0.3, G_m=0.2,
                  optical_center_frequency=193e12)
             for t in (fixed_t, fixed_t + 0.3e-9, fixed_t + 20e-9)]
    # (records without elastic_model are isotropic: seed an iso run)
    from objective import hole_elastic_model
    opt = hole.make_optimizer(2, prior_results=prior, bounds=bounds,
                              fixed_t=fixed_t,
                              elastic_model=hole_elastic_model("iso"))
    if opt[0] == "optuna":              # Optuna installed: 4-D space, 2 seeds
        assert len(opt[1].trials) == 2
        assert all(set(t.params) == {"u0", "u1", "u2", "u3"}
                   for t in opt[1].trials)
        u, trial = hole.opt_ask(opt, u4)
        assert len(u) == 5 and u[4] == u4 and set(trial.params) == {
            "u0", "u1", "u2", "u3"}
        hole.opt_tell(opt, u, 0.1, trial)

    script = os.path.join(os.path.dirname(__file__), "..", "scripts",
                          "run_opt_comsol.py")
    with open(os.path.join(os.path.dirname(__file__), "..", "configs",
                           "run_opt_comsol.yaml")) as fh:
        cfg = yaml.safe_load(fh)
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "cfg.yaml")
        with open(path, "w") as fh:
            yaml.safe_dump(dict(cfg, optical="comsol",
                                fixed_t=tb["max"] + 50e-9), fh)
        proc = subprocess.run([sys.executable, script, "--config", path],
                              capture_output=True, text=True)
    assert proc.returncode == 2 and "outside" in proc.stdout, (
        proc.returncode, proc.stdout[-300:], proc.stderr[-300:])


def _run_one(tmp, **cfg):
    """scripts/run_one.py on a temp config; database and outputs in tmp."""
    import subprocess
    import yaml
    path = os.path.join(tmp, "run_one.yaml")
    with open(path, "w", encoding="utf-8") as fh:
        yaml.safe_dump(dict(dict(optical="surrogate", mech="surrogate_stub",
                                 quiet=False, out_dir=os.path.join(tmp, "out")),
                            **cfg), fh)
    env = dict(os.environ, OMC_DB_PATH=os.path.join(tmp, "runs.sqlite3"),
               PYTHONIOENCODING="utf-8")
    script = os.path.join(os.path.dirname(__file__), "..", "scripts", "run_one.py")
    proc = subprocess.run([sys.executable, script, "--config", path], env=env,
                          capture_output=True, text=True, encoding="utf-8")
    assert proc.returncode == 0, (proc.stdout[-500:], proc.stderr[-1500:])
    return json.loads(proc.stdout), proc.stderr     # stdout is pure JSON


def test_run_one_writes_band_and_gap_files():
    """run_one.py (surrogate / surrogate_stub) leaves gaps.json and the optical
    band files in <out_dir>/<id>/; the database record gains no band arrays;
    an infeasible cell gets gaps.json only."""
    import csv
    with tempfile.TemporaryDirectory() as tmp:
        rec, err = _run_one(tmp, u=[0.5, 0.6, 0.5, 0.6])
        assert rec["status"] == "success"
        run_dir = os.path.join(tmp, "out", rec["id"])
        expected = ["gaps.json", "optical_bands.csv", "optical_bands.npz"]
        if _has_matplotlib():                       # plots on by default
            expected.append("optical_bands.png")
        assert sorted(os.listdir(run_dir)) == expected
        assert os.path.join(run_dir, "optical_bands.npz") in err   # paths on stderr
        with open(os.path.join(run_dir, "gaps.json"), encoding="utf-8") as fh:
            doc = json.load(fh)
        assert doc["id"] == rec["id"] and doc["status"] == "success"
        assert doc["G_o"] == rec["optical_gap"] and doc["G_m"] is None
        assert doc["score"] == rec["score"] and doc["params_m"] == rec["params"]
        o = doc["optical"]
        assert o["found"] and o["f_lower_Hz"] < o["f_center_Hz"] < o["f_upper_Hz"]
        assert abs(o["f_center_Hz"] - rec["optical_center_frequency"]) < 1.0
        assert 1000 < o["center_wavelength_nm"] < 2400
        assert doc["mechanical"]["found"] is False
        assert doc["band_files"]["mechanical"] is None
        assert doc["record"] == rec

        with np.load(os.path.join(run_dir, "optical_bands.npz"),
                     allow_pickle=False) as npz:      # closed: Windows cleanup
            d = dict(npz)
        k, f = d["k_frac"], d["freqs_hz"]
        assert k.ndim == 1 and abs(k[-1] - 1.0) < 1e-12
        assert f.ndim == 2 and f.shape[0] == k.size and f.shape[1] >= 2
        assert np.allclose(f, d["freqs_hz_surrogate"], equal_nan=True)
        assert str(d["sectors"][0]) == "surrogate" and float(d["a"]) == rec["params"]["a"]
        # the scored stop band lies between two bands at X
        at_x = np.sort(f[-1][np.isfinite(f[-1])])
        assert np.any(np.isclose(at_x, o["f_lower_Hz"], rtol=2e-3))
        assert np.any(np.isclose(at_x, o["f_upper_Hz"], rtol=2e-3))
        assert float(d["gap_f_lower_hz"]) == o["f_lower_Hz"]
        with open(os.path.join(run_dir, "optical_bands.csv"), encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        assert list(rows[0]) == ["sector", "k_a_over_pi", "band", "freq_Hz",
                                 "freq_THz", "wavelength_nm"]
        assert len(rows) == f.size
        assert sum(1 for r in rows if r["freq_Hz"]) == int(np.isfinite(f).sum())

        # the saved record is the printed one: no band arrays added
        c = sqlite3.connect(os.path.join(tmp, "runs.sqlite3"))
        saved = json.loads(c.execute("SELECT record FROM candidates WHERE id=?",
                                     (rec["id"],)).fetchone()[0])
        c.close()
        assert saved == rec and not any(key.startswith("_") for key in saved)

        bad, _ = _run_one(tmp, u=[0.0, 0.0, 1.0, 1.0], quiet=True)
        assert bad["status"] == "infeasible"
        bad_dir = os.path.join(tmp, "out", bad["id"])
        assert os.listdir(bad_dir) == ["gaps.json"]
        with open(os.path.join(bad_dir, "gaps.json"), encoding="utf-8") as fh:
            doc = json.load(fh)
        assert doc["status"] == "infeasible" and doc["reasons"] == bad["reasons"]
        assert doc["band_files"] == dict(optical=None, mechanical=None)
        assert doc["optical"]["f_center_Hz"] is None


def test_run_outputs_from_record_arrays_and_failures():
    """Rib-style records (arrays in _k_o/_freqs_o/_k_m/_freqs_m, None = no
    mode), a mech_failed record (stale mechanical files removed), and an
    unwritable folder (reported, not raised)."""
    from run_outputs import write_run_outputs, resolve_out_dir, run_dir_for
    assert resolve_out_dir(None).endswith(os.path.join("results", "run_one"))
    assert run_dir_for("/x", dict(id="cand_a/b")) == os.path.join("/x", "cand_a_b")
    k = [0.5, 0.75, 1.0]
    sym = [[7e9, 9e9], [7.5e9, None], [7.8e9, 9.2e9]]
    anti = [[6e9], [6.5e9], [6.9e9]]
    gap = dict(found=True, normalized_gap=0.164, f_lower=7.8e9, f_upper=9.2e9,
               f_center=8.5e9)
    rec = dict(id="cand_rib", status="success", celltype="rib",
               params=dict(a=570e-9, w=1.7e-6), optical_backend="tidy3d",
               mech_backend="comsol", optical_gap=0.2, mechanical_gap=0.164,
               optical_center_frequency=195e12, mechanical_center_frequency=8.5e9,
               score=0.3, mech_gap_mode="complete", mech_gaps=dict(complete=gap),
               optical_gap_detail=dict(found=True, normalized_gap=0.2,
                                       f_lower=175.5e12, f_upper=214.5e12,
                                       f_center=195e12),
               _k_o=[0.9, 1.0], _freqs_o=[[170e12, None], [175.5e12, 214.5e12]],
               _k_m=k, _freqs_m=dict(sym=sym, antisym=anti))
    with tempfile.TemporaryDirectory() as tmp:
        paths, errors = write_run_outputs(rec, tmp)
        assert errors == [] and len(paths) == 5
        with np.load(os.path.join(tmp, "mechanical_bands.npz"),
                     allow_pickle=False) as npz:
            m = dict(npz)
        assert list(m["sectors"]) == ["sym", "antisym"]
        assert m["freqs_hz"].shape == (3, 3) and np.isnan(m["freqs_hz_sym"][1, 1])
        with open(os.path.join(tmp, "gaps.json"), encoding="utf-8") as fh:
            doc = json.load(fh)
        assert abs(doc["mechanical_gap_GHz"] - 1.4) < 1e-9
        assert doc["mechanical"]["gaps"]["complete"]["f_upper"] == 9.2e9
        assert doc["optical"]["f_lower_Hz"] == 175.5e12
        assert "_freqs_m" not in doc["record"]

        failed = {key: v for key, v in rec.items() if key not in ("_k_m", "_freqs_m",
                                                                  "mech_gaps")}
        failed.update(status="mech_failed", error="COMSOL down",
                      mechanical_gap=0.0, mechanical_center_frequency=0.0)
        paths, errors = write_run_outputs(failed, tmp)
        assert errors == [] and sorted(os.listdir(tmp)) == [
            "gaps.json", "optical_bands.csv", "optical_bands.npz"]
        with open(os.path.join(tmp, "gaps.json"), encoding="utf-8") as fh:
            doc = json.load(fh)
        assert doc["status"] == "mech_failed" and doc["error"] == "COMSOL down"
        assert doc["mechanical"]["f_center_Hz"] is None

        blocker = os.path.join(tmp, "a_file")
        with open(blocker, "w") as fh:
            fh.write("x")
        paths, errors = write_run_outputs(rec, os.path.join(blocker, "sub"))
        assert paths == [] and len(errors) == 1



def _has_matplotlib():
    try:
        import matplotlib  # noqa: F401
    except ImportError:
        return False
    return True


def test_run_outputs_band_plots():
    """plots=True adds a valid PNG per domain with bands, listed in gaps.json;
    a domain without bands loses a stale PNG; plots=False writes none and
    removes earlier ones."""
    from run_outputs import write_run_outputs, plot_targets
    if not _has_matplotlib():
        print("  (skipped: matplotlib not installed)")
        return
    assert abs(plot_targets()["mechanical"] - 8e9) < 1.0
    k = [0.5, 0.75, 1.0]
    gap = dict(found=True, normalized_gap=0.164, f_lower=7.8e9, f_upper=9.2e9,
               f_center=8.5e9)
    rec = dict(id="cand_plot", status="success", celltype="rib",
               params=dict(a=570e-9), optical_backend="tidy3d",
               mech_backend="comsol", optical_gap=0.2, mechanical_gap=0.164,
               optical_center_frequency=195e12, mechanical_center_frequency=8.5e9,
               mech_gap_mode="complete", mech_gaps=dict(complete=gap),
               optical_gap_detail=dict(found=True, normalized_gap=0.2,
                                       f_lower=175.5e12, f_upper=214.5e12,
                                       f_center=195e12),
               _k_o=[0.9, 1.0], _freqs_o=[[170e12, None], [175.5e12, 214.5e12]],
               _k_m=k, _freqs_m=dict(sym=[[7e9, 9e9], [7.5e9, None], [7.8e9, 9.2e9]],
                                     antisym=[[6e9], [6.5e9], [6.9e9]]))
    with tempfile.TemporaryDirectory() as tmp:
        paths, errors = write_run_outputs(rec, tmp, plots=True)
        assert errors == [] and len(paths) == 7
        for stage in ("optical", "mechanical"):
            with open(os.path.join(tmp, stage + "_bands.png"), "rb") as fh:
                assert fh.read(8) == b"\x89PNG\r\n\x1a\n"
        with open(os.path.join(tmp, "gaps.json"), encoding="utf-8") as fh:
            doc = json.load(fh)
        assert doc["band_files"]["mechanical"]["files"] == [
            "mechanical_bands.npz", "mechanical_bands.csv", "mechanical_bands.png"]

        failed = {key: v for key, v in rec.items() if key not in ("_k_m", "_freqs_m",
                                                                  "mech_gaps")}
        failed.update(status="mech_failed", mechanical_gap=0.0,
                      mechanical_center_frequency=0.0)
        paths, errors = write_run_outputs(failed, tmp, plots=True)
        assert errors == [] and sorted(os.listdir(tmp)) == [
            "gaps.json", "optical_bands.csv", "optical_bands.npz",
            "optical_bands.png"]
        paths, errors = write_run_outputs(failed, tmp)        # plots off
        assert errors == [] and "optical_bands.png" not in os.listdir(tmp)

# ---- rib2 cell (celltype="rib2": elliptical edge notches, mechanics only) ----
RIB2_CELL = dict(a=500e-9, w=700e-9, t=250e-9, hx=150e-9, hy=250e-9)
RIB2_U0 = [0.444444, 0.2, 0.423077, 0.444444]      # configs/run_one_rib2.yaml


def _rib2(**change):
    from geometry import Rib2Geometry
    return Rib2Geometry(**{**RIB2_CELL, **change})


def _rib2_fab_codes(g, **limits):
    fab = dict(min_feature=40e-9, min_gap=40e-9, min_thickness=40e-9,
               min_tip_radius=None, max_etch_aspect=None,
               max_tooth_slenderness=None)
    ok, failures = check_fabricability(g, {"rib2": {"fabrication": {**fab, **limits}}})
    assert ok == (len(failures) == 0)
    return [f["code"] for f in failures]


def _rib2_with_fakes(u=None, bands=None, raise_in=None, calls=None, **kw):
    """evaluate_candidate (rib2, mech comsol) on a fake COMSOL mechanics."""
    import acoustic_comsol
    import objective_rib
    k, sym, anti = _fake_mech_bands()
    bands = bands or {"mech sym": sym, "mech antisym": anti}
    calls = [] if calls is None else calls

    def fake(g, *, n_k=15, n_bands=12, template=None, study="mech sym", **o):
        calls.append(dict(g=g, n_k=n_k, n_bands=n_bands, template=template,
                          study=study, **o))
        if raise_in is not None:
            raise RuntimeError(raise_in)
        return dict(freqs_hz=bands[study], k_frac=k, a=g.a)
    real = (acoustic_comsol.run_mechanical_comsol, objective_rib.rib2_template)
    acoustic_comsol.run_mechanical_comsol = fake
    objective_rib.rib2_template = lambda: "omc_unitcell_rib2.mph"
    try:
        return evaluate_candidate(RIB2_U0 if u is None else u, celltype="rib2",
                                  **{"optical_backend": "none",
                                     "mech_backend": "comsol", **kw})
    finally:
        acoustic_comsol.run_mechanical_comsol, objective_rib.rib2_template = real


def test_rib2_geometry_mapping_feasibility_fabricability():
    import geometry as G
    b = G.load_bounds()
    assert G.CELLTYPES == ("hole", "rib", "rib2")
    assert G.search_vars("rib2", b) == ["a", "w", "hx", "hy"]
    assert n_dim("rib2") == 4 and n_dim("rib") == len(rib_search_vars())
    assert b["rib2"]["fixed"] == {"t": 0.25e-6}                # 250 nm default
    fab = b["rib2"]["fabrication"]
    assert fab["min_feature"] == fab["min_gap"] == fab["min_thickness"] == 0.04e-6
    g = u_to_geometry(RIB2_U0, celltype="rib2")
    assert isinstance(g, G.Rib2Geometry) and g.celltype == "rib2"
    # (u has 6 decimals: about 0.2 nm off the round values)
    assert all(abs(g.as_dict()[k] - RIB2_CELL[k]) < 1e-12 for k in RIB2_CELL)
    assert list(g.as_dict()) == ["a", "w", "t", "hx", "hy"]   # template names
    u = phys_to_u(RIB2_CELL, celltype="rib2")
    assert np.allclose(u, RIB2_U0, atol=1e-6)
    d = _rib2().derived()
    assert abs(d["core_width"] - 200e-9) < 1e-15 and abs(d["tooth_width"] - 200e-9) < 1e-15
    assert abs(d["notch_opening"] - 300e-9) < 1e-15
    assert abs(d["notch_tip_radius"] - 90e-9) < 1e-15
    # thickness override: a copy, and only for a fixed parameter
    b3 = G.with_fixed(b, "rib2", t=0.3e-6)
    assert b["rib2"]["fixed"]["t"] == 0.25e-6
    assert u_to_geometry(RIB2_U0, b3, celltype="rib2").t == 0.3e-6
    for bad in (dict(a=0.3e-6), dict(q=1e-7), dict(t=0.0), dict(t=-1e-7),
                dict(t="thick"), dict(t=float("nan"))):
        try:
            G.with_fixed(b, "rib2", **bad)
        except ValueError:
            pass
        else:
            raise AssertionError(f"with_fixed accepted {bad}")
    # buildability (template topology)
    assert check_feasibility(g, xsect="rect") == (True, [])
    for change, code in ((dict(hy=350e-9), "GEOM_CORE_CUT"),
                         (dict(hx=250e-9), "GEOM_NOTCHES_MERGE"),
                         (dict(t=0.0), "GEOM_NONPOSITIVE"),
                         (dict(hx=float("nan")), "GEOM_NONPOSITIVE")):
        ok, reasons = check_feasibility(_rib2(**change))
        assert not ok and reasons[0].startswith(code), (change, reasons)
    try:
        check_feasibility(g, xsect="wedge")
    except ValueError:
        pass
    else:
        raise AssertionError("rib2 wedge accepted")
    # fabrication, 40 nm
    assert _rib2_fab_codes(g) == []
    assert check_fabricability(g) == (True, [])                # bounds.yaml
    assert _rib2_fab_codes(_rib2(hy=335e-9)) == ["FAB_MIN_CORE"]     # core 30 nm
    assert _rib2_fab_codes(_rib2(hy=329e-9)) == []                   # core 42 nm
    assert _rib2_fab_codes(_rib2(hx=235e-9)) == ["FAB_MIN_TOOTH"]    # tooth 30 nm
    assert _rib2_fab_codes(_rib2(hx=15e-9, hy=100e-9)) == ["FAB_MIN_NOTCH_GAP"]
    assert _rib2_fab_codes(_rib2(t=30e-9)) == ["FAB_MIN_THICKNESS"]
    assert _rib2_fab_codes(g, min_tip_radius=100e-9) == ["FAB_MIN_TIP_RADIUS"]
    assert _rib2_fab_codes(g, max_etch_aspect=0.5) == ["FAB_ETCH_ASPECT"]
    assert _rib2_fab_codes(g, max_tooth_slenderness=1.0) == ["FAB_TOOTH_SLENDERNESS"]
    # the hole and rib cells are untouched by the rib2 rules
    assert check_fabricability(u_to_geometry([0.5] * 5)) == (True, [])
    # outline: closed, w wide, notch bottoms at w/2 - hy
    z, y = G.rib2_outline(_rib2(), n_periods=3)
    assert (z[0], y[0]) == (z[-1], y[-1])
    assert abs(max(y) - 350e-9) < 1e-15 and abs(min(y) + 350e-9) < 1e-15
    assert abs(min(abs(v) for v in y) - 100e-9) < 1e-12
    assert abs(min(z) + 750e-9) < 1e-15 and abs(max(z) - 750e-9) < 1e-15


def test_rib2_objective_with_fake_comsol():
    """Complete gap of both studies, cubic elasticity requested, score rib2-v1,
    and the record / band files run_one writes."""
    import objective_rib
    calls = []
    rec = _rib2_with_fakes(calls=calls)
    assert rec["status"] == "success" and rec["celltype"] == "rib2"
    assert rec["id"].startswith("rib2_") and len(rec["id"]) == 17
    assert [c["study"] for c in calls] == ["mech sym", "mech antisym"]
    for c in calls:
        assert c["elastic"] == "cubic" and c["n_bands"] == 12 and c["n_k"] == 15
        assert c["template"] == "omc_unitcell_rib2.mph" and c["rxtal_deg"] == 0.0
        assert c["g"].celltype == "rib2" and abs(c["g"].t - 250e-9) < 1e-15
    assert rec["mech_gap_mode"] == "complete"
    assert sorted(rec["mech_gaps"]) == ["antisym", "complete", "sym"]
    gc = rec["mech_gaps"]["complete"]                      # 5.5-7.0 GHz
    assert abs(gc["f_lower"] - 5.5e9) < 1 and abs(gc["f_upper"] - 7.0e9) < 1
    assert abs(rec["mechanical_gap"] - 1.5 / 6.25) < 1e-12
    assert abs(rec["mechanical_center_frequency"] - 6.25e9) < 1
    assert abs(rec["mechanical_gap_GHz"] - 1.5) < 1e-9
    # S = df - (g_min - df)^2 / g_min, inside the 5-10 GHz window
    assert abs(rec["score"] - (1.5 - 0.1 ** 2 / 1.6)) < 1e-12
    assert rec["pen_window_m"] == 0.0 and rec["score_raw"] == rec["score"]
    assert rec["score_name"] == "rib2-v1" and rec["score_version"] == 1
    assert rec["score_weights"] == dict(g_min_mech_GHz=1.6,
                                        mech_window_GHz=[5.0, 10.0],
                                        lambda_mech_window=2000.0,
                                        real_score_floor=-9000.0)
    em = rec["elastic_model"]
    assert em["kind"] == "cubic" and em["C11_GPa"] == 1076.0
    assert em["C12_GPa"] == 125.0 and em["C44_GPa"] == 577.0
    assert em["density_kg_m3"] == 3515.0 and em["rxtal_deg"] == 0.0
    assert rec["template"] == "omc_unitcell_rib2.mph"
    assert rec["optical_backend"] == "none" and rec["optical_gap"] is None
    assert rec["xsect"] == "rect" and abs(rec["fixed_t"] - 250e-9) < 1e-15
    assert abs(rec["geometry_derived"]["core_width"] - 200e-9) < 1e-12
    assert sorted(rec["_freqs_m"]) == ["antisym", "sym"] and len(rec["_k_m"]) == 9
    json.dumps(rec)                                        # valid JSON
    # sym only: one study, its own id
    calls2 = []
    sym = _rib2_with_fakes(calls=calls2, rib_options=dict(mech_gap_mode="sym"))
    assert [c["study"] for c in calls2] == ["mech sym"] and sym["id"] != rec["id"]
    assert sorted(sym["mech_gaps"]) == ["sym"]
    # run_one's band / gap files from the record (mechanical only)
    from run_outputs import write_run_outputs
    with tempfile.TemporaryDirectory() as tmp:
        paths, errors = write_run_outputs(rec, tmp)
        assert errors == []
        assert sorted(os.listdir(tmp)) == ["gaps.json", "mechanical_bands.csv",
                                           "mechanical_bands.npz"]
        with open(os.path.join(tmp, "gaps.json"), encoding="utf-8") as fh:
            doc = json.load(fh)
        assert doc["celltype"] == "rib2" and doc["id"] == rec["id"]
        assert doc["mechanical"]["gaps"]["complete"]["f_upper"] == gc["f_upper"]
        assert abs(doc["mechanical_gap_GHz"] - 1.5) < 1e-9
        with np.load(os.path.join(tmp, "mechanical_bands.npz"),
                     allow_pickle=False) as npz:
            m = dict(npz)
        assert list(m["sectors"]) == ["sym", "antisym"]
    assert objective_rib.RIB2_OPTIONS == ("mech_gap_mode", "n_k", "n_bands_mech",
                                          "rxtal_deg", "fixed_t")


def test_rib2_ids_depend_on_thickness_and_never_collide():
    stub = dict(optical_backend="none", mech_backend="surrogate_stub")
    r250 = evaluate_candidate(RIB2_U0, celltype="rib2", **stub)
    r250b = evaluate_candidate(RIB2_U0, celltype="rib2",
                               rib_options=dict(fixed_t=0.25e-6), **stub)
    r300 = evaluate_candidate(RIB2_U0, celltype="rib2",
                              rib_options=dict(fixed_t=0.3e-6), **stub)
    assert r250["id"] == r250b["id"] != r300["id"]
    assert r300["params"]["t"] == 0.3e-6 and r300["fixed_t"] == 0.3e-6
    assert r250["params"]["t"] == 0.25e-6
    full = _rib2_with_fakes()
    full300 = _rib2_with_fakes(rib_options=dict(fixed_t=0.3e-6))
    assert full["id"] != full300["id"] != r300["id"] and full["id"] != r250["id"]
    # settings in the id: rotation, k points, gap mode
    ids = {full["id"]}
    for opts in (dict(rxtal_deg=45), dict(n_k=9), dict(mech_gap_mode="antisym"),
                 dict(n_bands_mech=10)):
        ids.add(_rib2_with_fakes(rib_options=opts)["id"])
    assert len(ids) == 5
    # the same rib2 geometry as a hole cell (same parameter names) or a rib
    hole = evaluate_candidate(phys_to_u(RIB2_CELL), optical_backend="surrogate",
                              mech_backend="surrogate_stub")
    rib = evaluate_candidate(_rib_u0(), celltype="rib", **stub)
    assert hole["id"].startswith("cand_") and rib["id"].startswith("cand_")
    assert not any(r["id"].startswith("cand_") for r in (r250, r300, full))
    # the cache is keyed by the id
    cache = {}
    a = evaluate_candidate(RIB2_U0, celltype="rib2", cache=cache, **stub)
    assert cache[a["id"]] is a
    assert evaluate_candidate(RIB2_U0, celltype="rib2", cache=cache, **stub) is a


def test_rib2_sentinels_and_score_floor():
    import objective_rib as R
    stub = dict(optical_backend="none", mech_backend="surrogate_stub")
    assert (R.RIB2_INFEASIBLE_SCORE, R.RIB2_FAILED_SCORE,
            R.RIB2_REAL_SCORE_FLOOR) == (-10000.0, -9500.0, -9000.0)
    # infeasible: notches meet (2*hy >= w)
    bad = evaluate_candidate(phys_to_u(dict(RIB2_CELL, w=500e-9, hy=300e-9),
                                       celltype="rib2"), celltype="rib2", **stub)
    assert bad["status"] == "infeasible" and bad["score"] == -10000.0
    assert bad["reasons"][0].startswith("GEOM_CORE_CUT")
    # unfabricable: core 30 nm
    fab = evaluate_candidate(phys_to_u(dict(RIB2_CELL, hy=335e-9), celltype="rib2"),
                             celltype="rib2", **stub)
    assert fab["status"] == "unfabricable" and fab["score"] == -10000.0
    assert [f["code"] for f in fab["fab_failures"]] == ["FAB_MIN_CORE"]
    # nothing solved
    nos = evaluate_candidate(RIB2_U0, celltype="rib2", **stub)
    assert nos["status"] == "no_solver" and nos["score"] == -9500.0
    # solver failure
    calls = []
    failed = _rib2_with_fakes(raise_in="COMSOL down", calls=calls)
    assert failed["status"] == "mech_failed" and failed["score"] == -9500.0
    assert "COMSOL down" in failed["error"] and len(calls) == 1
    for r in (bad, fab, nos, failed):
        assert r["mechanical_gap"] == 0.0 and r["celltype"] == "rib2"
        json.dumps(r)
    # the formula
    w = R.rib2_score_weights({})                        # defaults
    s, t = R.rib2_score(0.0, 0.0, False, w)            # no gap
    assert abs(s + 1.6) < 1e-12 and t["mechanical_gap_GHz"] == 0.0
    assert t["pen_window_m"] == 0.0
    s, t = R.rib2_score(0.25, 8e9, True, w)            # 2 GHz wide at 8 GHz
    assert abs(s - 2.0) < 1e-12 and t["pen_size_m"] == 0.0
    s, t = R.rib2_score(0.1, 12e9, True, w)            # 1.2 GHz, above 10 GHz
    pen_w = 2000.0 * ((12e9 - 10e9) / 10e9) ** 2
    assert abs(t["pen_window_m"] - pen_w) < 1e-9
    assert abs(s - (1.2 - 0.4 ** 2 / 1.6 - pen_w)) < 1e-9
    s, t = R.rib2_score(0.1, 4e9, True, w)             # below 5 GHz
    assert abs(t["pen_window_m"] - 2000.0 * 0.2 ** 2) < 1e-9
    s, t = R.rib2_score(0.5, 1e12, True, w)            # far outside: floored
    assert s == -9000.0 and t["score_raw"] < -9000.0
    # weights: unknown key, bad window, override
    for bad_w in (dict(lambda_mech=1.0), dict(mech_window_GHz=[10, 5]),
                  dict(g_min_mech_GHz=0.0), dict(lambda_mech_window=-1.0)):
        try:
            R.rib2_score_weights(dict(scoring_rib2=bad_w))
        except ValueError:
            pass
        else:
            raise AssertionError(f"scoring_rib2 {bad_w} accepted")
    t2 = R.merge_scoring_rib2(dict(scoring_rib2=dict(g_min_mech_GHz=1.6)),
                              dict(lambda_mech_window=10.0))
    assert R.rib2_score_weights(t2)["lambda_mech_window"] == 10.0
    assert R.rib2_score_weights(t2)["g_min_mech_GHz"] == 1.6
    # targets.yaml holds the block, equal to the defaults
    from objective import _load
    assert R.rib2_score_weights(_load("targets.yaml")) == w


def test_rib2_refuses_optics_and_unknown_options():
    for optical in ("comsol", "tidy3d", "surrogate", "mpb"):
        try:
            evaluate_candidate(RIB2_U0, celltype="rib2", optical_backend=optical,
                               mech_backend="surrogate_stub")
        except ValueError as e:
            assert "mechanics-only" in str(e)
        else:
            raise AssertionError(f"rib2 accepted optical {optical!r}")
    for kw in (dict(xsect="wedge"), dict(rib_options=dict(optical_study="opt TE")),
               dict(rib_options=dict(mech_gap_mode="both")),
               dict(tidy3d_options=dict(allow_cloud=False))):
        try:
            evaluate_candidate(RIB2_U0, celltype="rib2", optical_backend="none",
                               mech_backend="surrogate_stub", **kw)
        except ValueError:
            pass
        else:
            raise AssertionError(f"rib2 accepted {kw}")
    try:
        evaluate_candidate(RIB2_U0, celltype="rib3")
    except ValueError:
        pass
    else:
        raise AssertionError("unknown celltype accepted")


def test_rib_ids_and_scores_unchanged_by_rib2():
    """Golden ids of the rib cell, computed before rib2 existed."""
    u = _rib_u0()
    stub = dict(optical_backend="none", mech_backend="surrogate_stub")
    gold = {
        "cand_c23212d0bf00": dict(),
        "cand_0d9e6b5bf373": dict(rib_options=dict(mech_gap_mode="sym")),
        "cand_aef8b66cee6c": dict(rib_options=dict(rxtal_deg=45)),
        "cand_dcf5188576b7": dict(xsect="wedge"),
    }
    for cid, kw in gold.items():
        r = evaluate_candidate(u, celltype="rib", **stub, **kw)
        assert r["id"] == cid and r["status"] == "no_solver" and r["score"] == 0.0, (
            cid, r["id"])
        assert r["score_version"] == 4 and "score_name" not in r
    r = _rib_with_fakes(lambda k: _two_gap_bands(k, upper=(188.0, 200.0)))
    assert r["id"] == "cand_a54ee0b35477" and r["status"] == "success"
    assert abs(r["score"] - 0.111017097132) < 1e-11
    # infeasible / failed rib sentinels are the rib's own
    import objective_rib
    assert objective_rib.SCORE_VERSION == 4


def test_rib2_database_and_template_identity():
    import zipfile
    import database
    import comsol_client as cc
    assert database.db_path("rib2") == database._DB_RIB2
    assert len({database.db_path(c) for c in ("hole", "rib", "rib2")}) == 3
    if "OMC_DB_PATH_RIB2" not in os.environ:
        assert os.path.basename(database.db_path("rib2")) == "runs_rib2.sqlite3"
    assert cc.TEMPLATES[("rib2", "rect")] == "omc_unitcell_rib2.mph"
    assert ("rib2", "wedge") not in cc.TEMPLATES
    assert cc.THICKNESS_PARAM["rib2"] == "t" and cc.LEGACY_XSECT["rib2"] == "rect"
    with tempfile.TemporaryDirectory() as tmp:
        good, hole, junk = (os.path.join(tmp, n) for n in ("g.mph", "h.mph", "j.mph"))
        with zipfile.ZipFile(good, "w") as z:
            z.writestr("dmodel.xml", "<model label='omc_unitcell_rib2.mph'/>")
        with zipfile.ZipFile(hole, "w") as z:
            z.writestr("dmodel.xml", "<model label='omc_unitcell.mph'/>")
            z.writestr("smodel.json", "{}")
        with open(junk, "w") as fh:
            fh.write("not a zip")
        assert cc.template_is_kind(good, "rib2")
        assert not cc.template_is_kind(hole, "rib2")
        assert not cc.template_is_kind(junk, "rib2")
        assert not cc.template_is_kind(os.path.join(tmp, "none.mph"), "rib2")
        assert cc.template_is_kind(hole, "hole")              # no marker: True
        assert cc.require_template_kind(good, "rib2") == good
        try:
            cc.require_template_kind(hole, "rib2")
        except RuntimeError as e:
            assert "omc_unitcell_rib2" in str(e)
        else:
            raise AssertionError("hole template accepted as rib2")
    # a rib2 record goes to its own file, schema unchanged
    rec = evaluate_candidate(RIB2_U0, celltype="rib2", optical_backend="none",
                             mech_backend="surrogate_stub")
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "runs_rib2.sqlite3")
        database.save_result(rec, path)
        loaded = database.load_completed_results(path)
        assert [r["id"] for r in loaded] == [rec["id"]]
        c = sqlite3.connect(path)
        cols = [row[1] for row in c.execute("PRAGMA table_info(candidates)")]
        c.close()
        assert len(cols) == 13


class _FakeJavaGroupList:
    def __init__(self, mat):
        self.mat = mat

    def tags(self):
        return list(self.mat.groups)

    def create(self, tag, name):
        self.mat.groups[tag] = {}
        self.mat.created.append((tag, name))


class _FakeJavaMaterial:
    def __init__(self, label):
        self._label = label
        self.groups = {"def": {}, "Enu": {}}
        self.created = []

    def label(self):
        return self._label

    def propertyGroup(self, tag=None):
        if tag is None:
            return _FakeJavaGroupList(self)
        mat = self

        class G:
            def set(self, key, value):
                mat.groups[tag][key] = value
        return G()


class _FakeCubicModel:
    """Just enough of an MPh model + its Java tree for set_cubic_elasticity."""
    def __init__(self, params=None, fail=False):
        self.params = dict(params or {})
        self.mats = {"mat1": _FakeJavaMaterial("Diamond (100)"),
                     "mat2": _FakeJavaMaterial("Perfect vacuum")}
        self.lemm = {}
        self.fail = fail
        outer = self

        class Feature:
            def set(self, key, value):
                if outer.fail:
                    raise RuntimeError("no such property")
                outer.lemm[key] = value

        class Physics:
            def feature(self, tag):
                assert tag == "lemm1"
                return Feature()

        class MatList:
            def tags(self):
                return list(outer.mats)

        class Comp:
            def material(self, tag=None):
                return MatList() if tag is None else outer.mats[tag]

            def physics(self, tag):
                assert tag == "solid"
                return Physics()

        class Java:
            def component(self, tag):
                assert tag == "comp1"
                return Comp()
        self.java = Java()

    def parameters(self):
        return dict(self.params)

    def parameter(self, name, value=None):
        if value is None:
            return self.params[name]
        self.params[name] = value


def test_set_cubic_elasticity_on_a_fake_model():
    import comsol_client as cc
    m = _FakeCubicModel(params=dict(a="500[nm]", t="220[nm]"))
    c = cc.set_cubic_elasticity(m)
    assert c == dict(C11_GPa=1076.0, C12_GPa=125.0, C44_GPa=577.0,
                     density_kg_m3=3515.0)
    p = m.params
    assert p["C11"] == "1076.0[GPa]" and p["C12"] == "125.0[GPa]"
    assert p["C44"] == "577.0[GPa]" and p["rxt"] == "0[deg]"
    assert p["Cani"] == "C11-C12-2*C44" and p["dCrot"] == "Cani/2*sin(2*rxt)^2"
    assert p["gCrot"] == "Cani/4*sin(4*rxt)"
    d = m.mats["mat1"]
    assert d.created == [("AnisotropicVoGrp", "Anisotropic, Voigt notation")]
    dvo = [str(x) for x in d.groups["AnisotropicVoGrp"]["DVo"]]
    assert dvo == cc.CUBIC_DVO and len(dvo) == 21
    assert dvo[0] == "C11" and dvo[2] == "C11-dCrot" and dvo[-1] == "C44"
    assert d.groups["def"]["density"] == "3515.0[kg/m^3]"
    assert m.mats["mat2"].groups == {"def": {}, "Enu": {}}       # vacuum untouched
    assert m.lemm == dict(SolidModel="Anisotropic", AnisotropicOption="AnisotropicVo",
                          DVo_mat="from_mat")
    # idempotent: no second group, a rotation already set is kept
    m.params["rxt"] = "45[deg]"
    cc.set_cubic_elasticity(m, dict(C11_GPa=1000, C12_GPa=100, C44_GPa=500,
                                    density_kg_m3=3500))
    assert d.created == [("AnisotropicVoGrp", "Anisotropic, Voigt notation")]
    assert m.params["rxt"] == "45[deg]" and m.params["C11"] == "1000.0[GPa]"
    # rotation after it works on a template that had no rxt
    assert cc.set_crystal_rotation(m, 45) == 45.0 and m.params["rxt"] == "45[deg]"
    # a failure is never silent
    try:
        cc.set_cubic_elasticity(_FakeCubicModel(fail=True))
    except RuntimeError as e:
        assert "isotropic" in str(e)
    else:
        raise AssertionError("failure to set the cubic tensor was silent")


def test_set_isotropic_elasticity_undoes_cubic_on_a_fake_model():
    import comsol_client as cc
    m = _FakeCubicModel()
    cc.set_cubic_elasticity(m)
    assert m.lemm["SolidModel"] == "Anisotropic"
    cc.set_isotropic_elasticity(m)
    assert m.lemm["SolidModel"] == "Isotropic" and m.lemm["IsotropicOption"] == "Enu"
    assert m.lemm["E_mat"] == m.lemm["nu_mat"] == "from_mat"
    assert m.mats["mat1"].groups["Enu"] == {}             # material untouched
    # no isotropic group (a template built cubic): refused, never silent
    m2 = _FakeCubicModel()
    del m2.mats["mat1"].groups["Enu"]
    try:
        cc.set_isotropic_elasticity(m2)
    except RuntimeError as e:
        assert "isotropic" in str(e)
    else:
        raise AssertionError("iso without an Enu group was accepted")
    assert m2.lemm == {}


def _hole_mech_run(calls, **kw):
    """evaluate_candidate of one hole cell, surrogate optics, fake COMSOL
    mechanics (records the kwargs of run_mechanical_comsol)."""
    import acoustic_comsol
    import comsol_client

    def fake_mech(g, *, template=None, **mkw):
        calls.append(dict(mkw, template=os.path.basename(template)))
        k = np.linspace(0, 1, 5)
        return dict(freqs_hz=np.column_stack([5e9 + 0 * k, 9e9 + 0 * k]),
                    k_frac=k, a=g.a)

    real = (acoustic_comsol.run_mechanical_comsol, comsol_client.template_path)
    acoustic_comsol.run_mechanical_comsol = fake_mech
    comsol_client.template_path = (
        lambda celltype="hole", xsect="rect", must_exist=False:
        os.path.join("comsol", comsol_client.TEMPLATES[celltype, xsect]))
    try:
        return evaluate_candidate([0.5, 0.6, 0.5, 0.6, 0.5],
                                  optical_backend="surrogate", **kw)
    finally:
        acoustic_comsol.run_mechanical_comsol, comsol_client.template_path = real


def test_hole_mechanics_is_cubic_by_default_with_its_own_id():
    import objective as O
    u = [0.5, 0.6, 0.5, 0.6, 0.5]
    calls = []
    cubic = _hole_mech_run(calls, mech_backend="comsol")
    assert cubic["status"] == "success", cubic
    assert calls[-1] == dict(rxtal_deg=0.0, elastic="cubic",
                             template="omc_unitcell.mph")
    em = cubic["elastic_model"]
    assert em["kind"] == "cubic" and em["rxtal_deg"] == 0.0
    assert (em["C11_GPa"], em["C12_GPa"], em["C44_GPa"],
            em["density_kg_m3"]) == (1076.0, 125.0, 577.0, 3515.0)
    assert cubic["rxtal_deg"] == 0.0
    # iso: the old physics and the old id (= every record made before)
    iso = _hole_mech_run(calls, mech_backend="comsol", elastic="iso")
    assert calls[-1]["elastic"] == "iso" and calls[-1]["rxtal_deg"] == 0.0
    legacy = O._hash_u(u, ("surrogate", "comsol",
                           O.physics_id_tag("surrogate", "rect")))
    assert iso["id"] == legacy != cubic["id"]
    assert iso["elastic_model"]["kind"] == "iso"
    assert iso["elastic_model"]["E_GPa"] == 1050.0 and iso["elastic_model"]["nu"] == 0.1
    # rotation: 45 has its own id, 90 is 0
    r45 = _hole_mech_run(calls, mech_backend="comsol", rxtal_deg=45)
    assert calls[-1] == dict(rxtal_deg=45.0, elastic="cubic",
                             template="omc_unitcell.mph")
    r90 = _hole_mech_run(calls, mech_backend="comsol", rxtal_deg=90)
    assert r45["id"] not in (cubic["id"], iso["id"]) and r90["id"] == cubic["id"]
    assert r45["elastic_model"]["rxtal_deg"] == r45["rxtal_deg"] == 45.0
    # no COMSOL mechanics: nothing recorded, id unchanged
    stub = evaluate_candidate(u, optical_backend="surrogate",
                              mech_backend="surrogate_stub")
    assert stub["elastic_model"] is None and stub["rxtal_deg"] is None
    assert stub["id"] == O._hash_u(u, ("surrogate", "surrogate_stub",
                                       O.physics_id_tag("surrogate", "rect")))
    # bad requests fail before any solve
    n = len(calls)
    for bad in (dict(elastic="ortho"), dict(elastic="iso", rxtal_deg=45),
                dict(rxtal_deg=30)):
        try:
            _hole_mech_run(calls, mech_backend="comsol", **bad)
        except ValueError:
            pass
        else:
            raise AssertionError(f"accepted {bad}")
    assert len(calls) == n
    for kw in (dict(elastic="cubic"), dict(rxtal_deg=0)):
        try:
            evaluate_candidate([0.4, 0.55, 0.36, 0.22], celltype="rib",
                               optical_backend="none",
                               mech_backend="surrogate_stub", **kw)
        except ValueError as e:
            assert "hole-cell" in str(e)
        else:
            raise AssertionError(f"rib accepted the hole key {kw}")


def test_hole_cache_never_returns_iso_for_cubic():
    calls, cache = [], {}
    iso = _hole_mech_run(calls, mech_backend="comsol", elastic="iso", cache=cache)
    cubic = _hole_mech_run(calls, mech_backend="comsol", cache=cache)
    assert len(calls) == 2 and [c["elastic"] for c in calls] == ["iso", "cubic"]
    assert cubic is not iso and cubic["elastic_model"]["kind"] == "cubic"
    again = _hole_mech_run(calls, mech_backend="comsol", cache=cache)
    assert again is cubic and len(calls) == 2            # cached, not re-solved
    assert set(cache) == {iso["id"], cubic["id"]}


def test_hole_tidy3d_folder_is_the_optics_id():
    # a cubic run reuses the Tidy3D download of the same cell (no new charge)
    import optical_tidy3d as ot
    import bandgap
    seen = []

    def fake_run(g, *, celltype, eval_id, **kw):
        seen.append(eval_id)
        gp = bandgap.Gap(180e12, 220e12, 200e12, 40e12, 0.2, 0, True)
        return dict(gap=gp, k_frac=[1.0], freqs_hz=[[180e12, 220e12]],
                    record=dict(optical_tidy3d_detail={}))
    real = ot.run_optical_tidy3d
    ot.run_optical_tidy3d = fake_run
    try:
        calls = []
        import acoustic_comsol
        import comsol_client
        rm, rt = acoustic_comsol.run_mechanical_comsol, comsol_client.template_path

        def fake_mech(g, **kw):
            k = np.linspace(0, 1, 5)
            calls.append(kw.get("elastic"))
            return dict(freqs_hz=np.column_stack([5e9 + 0 * k, 9e9 + 0 * k]),
                        k_frac=k, a=g.a)
        acoustic_comsol.run_mechanical_comsol = fake_mech
        comsol_client.template_path = lambda *a, **k: "comsol/omc_unitcell.mph"
        try:
            recs = [evaluate_candidate([0.5, 0.6, 0.5, 0.6, 0.5],
                                       optical_backend="tidy3d",
                                       mech_backend="comsol", elastic=e)
                    for e in ("iso", "cubic")]
        finally:
            acoustic_comsol.run_mechanical_comsol, comsol_client.template_path = rm, rt
    finally:
        ot.run_optical_tidy3d = real
    assert calls == ["iso", "cubic"], [r.get("error") for r in recs]
    assert seen == [recs[0]["id"], recs[0]["id"]] and recs[1]["id"] != recs[0]["id"]


def test_hole_run_configs_default_to_cubic_100():
    import yaml
    from objective import resolve_hole_elastic
    root = os.path.join(os.path.dirname(__file__), "..", "configs")
    for name in ("run_one", "run_one_tidy3d", "run_loop"):
        with open(os.path.join(root, name + ".yaml"), encoding="utf-8") as fh:
            cfg = yaml.safe_load(fh)
        assert "celltype" not in cfg, name                 # hole configs
        assert (cfg["elastic"], cfg["rxtal_deg"]) == ("cubic", 0), name
    assert resolve_hole_elastic() == ("cubic", 0.0)
    assert resolve_hole_elastic("iso", 0) == ("iso", 0.0)


def test_hole_templates_frame_and_saved_material():
    """The hole templates as the cubic override assumes them: thickness x,
    width y, beam z (so the rib rotation about x applies), material mat1
    'Diamond (100)' with the isotropic E / nu of HOLE_TEMPLATE_ISO, and
    lemm1 of the 'solid' interface. Read from dmodel.xml, no COMSOL; a
    template that is not on disk (.mph files are not committed) is skipped."""
    import re
    import zipfile
    import comsol_client as cc
    from objective import HOLE_TEMPLATE_ISO
    for xs in ("rect", "wedge"):
        path = os.path.join(cc._COMSOL_DIR, cc.TEMPLATES["hole", xs])
        if not os.path.exists(path):
            print(f"  (skipped: {os.path.basename(path)} not on disk)")
            continue
        x = zipfile.ZipFile(path).read("dmodel.xml").decode("utf-8", "replace")
        sizes = re.findall(r'feature/blk1"\)\) m\(s\("set"\)\) s\("size"\) '
                           r'sa\(s\("(\w+)"\),s\("(\w+)"\),s\("(\w+)"\)\)', x)
        assert sizes[-1] == ("t", "w", "a"), sizes[-1]     # (x, y, z)
        cyl = re.findall(r'feature/cyl1"\)\) m\(s\("set"\)\) s\("axistype"\) '
                         r's\("(\w)"\)', x)
        assert cyl[-1] == "x"                               # holes through t
        assert "param=\"kFloquet\" value=\"3|1,'0'|1,'0'|1,'kF'\"" in x
        assert re.search(r'tag="mat1" name="Diamond \(100\)"', x)
        assert "param=\"E\" value=\"1|1,'105e10[Pa]'\"" in x
        assert "param=\"nu\" value=\"1|1,'0.1'\"" in x
        assert HOLE_TEMPLATE_ISO == dict(E_GPa=1050.0, nu=0.1, density_kg_m3=3515.0)
        assert "param=\"density\" value=\"1|1,'3515[kg/m^3]'\"" in x
        assert re.search(r'tag="solid"', x) and re.search(r'tag="lemm1"', x)
        assert "param=\"SolidModel\" value=\"1|1,'Isotropic'\"" in x




def test_set_elasticity_on_a_fake_model():
    import comsol_client as cc
    m = _FakeCubicModel()
    assert cc.set_elasticity(m, "cubic", 45) == 45.0
    assert m.lemm["SolidModel"] == "Anisotropic" and m.params["rxt"] == "45[deg]"
    assert cc.set_elasticity(m, "iso", 0) == 0.0          # shared model: undone
    assert m.lemm["SolidModel"] == "Isotropic" and m.params["rxt"] == "0[deg]"
    m2 = _FakeCubicModel()
    assert cc.set_elasticity(m2, None, 0) == 0.0 and m2.lemm == {}
    for bad in (("ortho", 0), ("cubic", 30)):
        try:
            cc.set_elasticity(_FakeCubicModel(), *bad)
        except ValueError:
            pass
        else:
            raise AssertionError(f"set_elasticity accepted {bad}")

def _hole_loop():
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
    import matplotlib
    matplotlib.use("Agg")
    import run_opt_comsol
    return run_opt_comsol


def _old_loop_id(params, xsect, index):
    """run_opt_comsol._make_id as it was before the elastic tag (iso ids
    must stay byte-for-byte these)."""
    import hashlib
    key = {k: round(v * 1e9, 2) for k, v in sorted(params.items())}
    if xsect is not None and xsect != "wedge":
        key["xsect"] = xsect
    if index is not None and abs(index - 2.40) > 1e-9:
        key["n_diamond"] = round(float(index), 6)
    key = json.dumps(key, sort_keys=True)
    return "opt_" + hashlib.sha1(key.encode()).hexdigest()[:12]


def test_hole_loop_and_run_one_solve_and_tag_the_same_elastic_model():
    from unittest import mock
    import objective as O
    from geometry import diamond_index
    loop = _hole_loop()
    u = [0.5, 0.6, 0.5, 0.6, 0.5]
    g = u_to_geometry(u)
    n = diamond_index()
    order = []

    def fake_opt_sweep(model, g_, study, n_k, n_bands, min_THz=10.0,
                       z_family=None, thickness=None, info=None):
        order.append("opt")
        return np.array([1.0]), np.array([[170e12, 215e12]])

    def fake_mech_sweep(model, g_, study, n_k, n_bands, compute_fy=True):
        order.append("mech")
        k = np.linspace(0, 1, 3)
        f = np.column_stack([5e9 + 0 * k, 9e9 + 0 * k])
        return k, f, np.ones_like(f)

    real = (loop._opt_sweep, loop._mech_sweep, loop.set_elasticity)
    loop._opt_sweep, loop._mech_sweep = fake_opt_sweep, fake_mech_sweep
    loop.set_elasticity = lambda m, e, r: order.append(("elastic", e, r))
    try:
        for elastic, rxtal in (("cubic", 0), ("cubic", 45), ("iso", 0)):
            order.clear()
            rl = loop.evaluate(mock.MagicMock(), u, g, n_k=3, n_bands_mech=2,
                               n_bands_opt=2, study_mech="mech sym",
                               study_opt="opt TE", xsect="rect",
                               elastic=elastic, rxtal_deg=rxtal)
            ro = _hole_mech_run([], mech_backend="comsol", elastic=elastic,
                                rxtal_deg=rxtal)
            # set on every evaluation, right before the mechanical sweep
            assert order[:2] == [("elastic", elastic, float(rxtal)), "mech"], order
            assert rl["elastic_model"] == ro["elastic_model"], (elastic, rxtal)
            assert rl["rxtal_deg"] == ro["rxtal_deg"] == float(rxtal)
            tag = O.record_elastic_tag(rl)
            assert tag == O.record_elastic_tag(ro)
            assert rl["id"] == loop._make_id(g.as_dict(), "rect", n, None, tag)
            if elastic == "iso":
                assert tag is None
                assert rl["id"] == _old_loop_id(g.as_dict(), "rect", n)
            else:
                assert tag.startswith("elastic=cubic:1076/125/577/3515")
                assert rl["id"] != _old_loop_id(g.as_dict(), "rect", n)
        # the default is cubic at 0 deg, and the eval_* scripts' dedup id
        # (wedge template, repo index) is the one evaluate() gives
        rd = loop.evaluate(mock.MagicMock(), u, g, n_k=3, n_bands_mech=2,
                           n_bands_opt=2, study_mech="mech sym",
                           study_opt="opt TE")
        etag = O.hole_elastic_tag(O.hole_elastic_model("cubic", 0.0))
        assert rd["elastic_model"]["kind"] == "cubic" and rd["rxtal_deg"] == 0.0
        assert rd["id"] == loop._make_id(g.as_dict(), "wedge", n, None, etag)
        for bad in (dict(elastic="iso", rxtal_deg=45), dict(rxtal_deg=30),
                    dict(elastic="ortho")):
            try:
                loop.evaluate(mock.MagicMock(), u, g, n_k=3, n_bands_mech=2,
                              n_bands_opt=2, study_mech="mech sym",
                              study_opt="opt TE", **bad)
            except ValueError:
                pass
            else:
                raise AssertionError(f"evaluate accepted {bad}")
    finally:
        loop._opt_sweep, loop._mech_sweep, loop.set_elasticity = real


def test_hole_loop_warm_start_uses_one_elastic_model():
    import objective as O
    from geometry import load_bounds
    loop = _hole_loop()
    iso, cub0 = O.hole_elastic_model("iso"), O.hole_elastic_model("cubic", 0)
    cub45 = O.hole_elastic_model("cubic", 45)
    other = O.hole_elastic_model("cubic", 0, dict(C11_GPa=1000, C12_GPa=125,
                                                  C44_GPa=577,
                                                  density_kg_m3=3515))
    p = dict(a=600e-9, w=700e-9, t=250e-9, hx=150e-9, hy=200e-9)
    prior = [dict(params=dict(p, a=p["a"] + i * 1e-9), status="success",
                  G_o=0.3, G_m=0.2, optical_center_frequency=193e12, **extra)
             for i, extra in enumerate([{}, dict(elastic_model=iso),
                                        dict(elastic_model=cub0),
                                        dict(elastic_model=cub45),
                                        dict(elastic_model=other)])]
    for em, n in ((None, 1), (cub0, 1), (iso, 2), (cub45, 1), (other, 1)):
        opt = loop.make_optimizer(2, prior_results=prior, bounds=load_bounds(),
                                  elastic_model=em)
        if opt[0] != "optuna":
            print("  (skipped: optuna not installed)")
            return
        assert len(opt[1].trials) == n, (em and em["kind"], len(opt[1].trials))
    # what was seeded under the default is the cubic 0 deg record
    opt = loop.make_optimizer(2, prior_results=prior, bounds=load_bounds())
    from geometry import phys_to_u
    assert abs(opt[1].trials[0].params["u0"]
               - phys_to_u(prior[2]["params"])[0]) < 1e-12


def test_hole_loop_refuses_a_bad_elastic_config_before_comsol():
    import subprocess
    import yaml
    script = os.path.join(os.path.dirname(__file__), "..", "scripts",
                          "run_opt_comsol.py")
    with open(os.path.join(os.path.dirname(__file__), "..", "configs",
                           "run_opt_comsol.yaml"), encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)
    assert (cfg["elastic"], cfg["rxtal_deg"]) == ("cubic", 0)
    for bad in (dict(elastic="iso", rxtal_deg=45), dict(elastic="ortho"),
                dict(rxtal_deg=30)):
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "cfg.yaml")
            with open(path, "w", encoding="utf-8") as fh:
                yaml.safe_dump(dict(cfg, optical="comsol", **bad), fh)
            proc = subprocess.run([sys.executable, script, "--config", path],
                                  capture_output=True, text=True)
        assert proc.returncode == 2 and "elastic / rxtal_deg" in proc.stdout, (
            bad, proc.returncode, proc.stdout[-300:], proc.stderr[-300:])


def test_record_hole_elastic_for_re_solves():
    import objective as O
    em45 = O.hole_elastic_model("cubic", 45)
    assert O.record_hole_elastic(dict(elastic_model=em45)) == ("cubic", 45.0)
    assert O.record_hole_elastic(dict(elastic_model=O.hole_elastic_model("iso"))) \
        == ("iso", 0.0)
    assert O.record_hole_elastic({}) == ("iso", 0.0)          # legacy record
    assert O.record_hole_elastic({}, ("cubic", 0)) == ("cubic", 0.0)
    # the record wins over the fallback
    assert O.record_hole_elastic(dict(elastic_model=em45), ("iso", 0)) \
        == ("cubic", 45.0)
    assert O.record_elastic_tag({}) is None
    assert O.record_elastic_tag(dict(elastic_model=em45)).endswith("|rxtal=45")


def test_eval_t_sweep_ids_keep_the_old_form_for_iso():
    import hashlib
    _hole_loop()
    import eval_t_sweep as ts
    old = "ts_" + hashlib.sha1(json.dumps(
        [900.0, 850.0, 315.0, 250.0, 220, "t_sweep"]).encode()).hexdigest()[:12]
    assert ts._make_id_phys(900.0, 850.0, 315.0, 250.0, 220) == old
    assert ts._make_id_phys(900.0, 850.0, 315.0, 250.0, 220, None) == old
    assert ts._make_id_phys(900.0, 850.0, 315.0, 250.0, 220, "elastic=cubic:x") != old


def test_comsol_batch_refuses_isotropic_mechanics():
    import zipfile
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
    import comsol_batch as cb

    def mph(path, solid_model):
        with zipfile.ZipFile(path, "w") as z:
            if solid_model:
                z.writestr("dmodel.xml", '<x><param T="33" param="SolidModel" '
                           "value=\"1|1,'%s'\"></param></x>" % solid_model)
        return path

    with tempfile.TemporaryDirectory() as tmp:
        iso = mph(os.path.join(tmp, "iso.mph"), "Isotropic")
        cub = mph(os.path.join(tmp, "cub.mph"), "Anisotropic")
        unk = mph(os.path.join(tmp, "unk.mph"), None)
        assert cb.template_elasticity(iso) == "iso"
        assert cb.template_elasticity(cub) == "cubic"
        assert cb.template_elasticity(unk) is None
        try:
            cb.elasticity_note(iso, {}, ["std1"], {}, False)
        except cb.BatchError as e:
            assert e.code == 2 and "--keep-template-elasticity" in str(e)
        else:
            raise AssertionError("isotropic mechanics accepted")
        from unittest import mock
        with mock.patch("sys.stderr"):
            assert cb.elasticity_note(iso, {}, ["std1"], {}, True).startswith(
                "TEMPLATE VALUE KEPT")
            assert cb.elasticity_note(unk, {}, ["std3"], {}, False).startswith(
                "UNKNOWN")
        assert "not used" in cb.elasticity_note(iso, {}, ["std2", "std4"], {}, False)
        over = {}
        tp = {"C11": ("1076[GPa]", 1.076e12), "C12": ("125[GPa]", 1.25e11),
              "C44": ("577[GPa]", 5.77e11), "rxt": ("0[deg]", 0.0)}
        note = cb.elasticity_note(cub, tp, ["std1"], over, False)
        assert over == {"C11": "1076.0[GPa]", "C12": "125.0[GPa]",
                        "C44": "577.0[GPa]"} and note.startswith("cubic")
        over = {"C11": "1000[GPa]"}
        cb.elasticity_note(cub, tp, ["std1"], over, False)
        assert over["C11"] == "1000[GPa]"                     # -p wins
    assert cb.repo_cubic_constants() == dict(C11=1076.0, C12=125.0, C44=577.0)
    # the shipped templates, when on disk: hole + rib2 refused, rib passes
    for name, kind in (("omc_unitcell.mph", "iso"), ("omc_unitcell_iso.mph", "iso"),
                       ("omc_unitcell_rib.mph", "cubic"),
                       ("omc_unitcell_rib2.mph", "iso")):
        path = os.path.join(cb.ROOT, "comsol", name)
        if os.path.exists(path):
            assert cb.template_elasticity(path) == kind, name


def test_plot_mech_bands_labels_the_elastic_model():
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
    import plot_mech_bands as pmb
    import objective as O
    assert pmb.elastic_text({}, "hole").startswith("isotropic")
    assert pmb.elastic_text(dict(rxtal_deg=45), "rib") == "cubic (template), rxtal 45 deg"
    t = pmb.elastic_text(dict(elastic_model=O.hole_elastic_model("cubic", 45)), "hole")
    assert t == "cubic 1076/125/577 GPa, rxtal 45 deg"
    assert "elastic" in pmb.INDEX_COLS


def test_run_mechanical_comsol_sets_cubic_before_rotation():
    import acoustic_comsol as ac
    order = []

    class M:
        def parameter(self, name, value):
            order.append(("param", name))

        def solve(self, study):
            order.append(("solve", study))

        def datasets(self):
            return ["mech sym//Solution 1"]

        def evaluate(self, expr, dataset=None):
            return np.array([9e9, 7e9, 8e9])
    names = ("_HAVE_MPH", "_get_model", "_set_geometry", "_set_cubic_elasticity",
             "_set_crystal_rotation")
    real = [getattr(ac, n) for n in names]
    ac._HAVE_MPH = True
    ac._get_model = lambda t: M()
    ac._set_geometry = lambda model, g: order.append(("geometry",))
    ac._set_cubic_elasticity = lambda model: order.append(("cubic",))
    ac._set_crystal_rotation = lambda model, r: order.append(("rxt", r))
    try:
        d = ac.run_mechanical_comsol(_rib2(), n_k=2, n_bands=2, template=__file__,
                                     rxtal_deg=45, elastic="cubic")
        assert order[:3] == [("geometry",), ("cubic",), ("rxt", 45)]
        assert np.allclose(d["freqs_hz"], [[7e9, 8e9], [7e9, 8e9]])
        order.clear()
        ac.run_mechanical_comsol(_rib2(), n_k=2, n_bands=2, template=__file__)
        assert ("cubic",) not in order                  # None: template's own
        try:
            ac.run_mechanical_comsol(_rib2(), n_k=2, template=__file__,
                                     elastic="ortho")
        except ValueError:
            pass
        else:
            raise AssertionError("elastic='ortho' accepted")
    finally:
        for n, v in zip(names, real):
            setattr(ac, n, v)


def test_run_mechanical_comsol_iso_restores_the_template_material():
    import acoustic_comsol as ac
    order = []

    class M:
        def parameter(self, name, value):
            order.append(("param", name))

        def solve(self, study):
            order.append(("solve", study))

        def datasets(self):
            return ["mech sym//Solution 1"]

        def evaluate(self, expr, dataset=None):
            return np.array([9e9, 7e9, 8e9])
    names = ("_HAVE_MPH", "_get_model", "_set_geometry", "_set_cubic_elasticity",
             "_set_isotropic_elasticity", "_set_crystal_rotation")
    real = [getattr(ac, n) for n in names]
    ac._HAVE_MPH = True
    ac._get_model = lambda t: M()
    ac._set_geometry = lambda model, g: order.append(("geometry",))
    ac._set_cubic_elasticity = lambda model: order.append(("cubic",))
    ac._set_isotropic_elasticity = lambda model: order.append(("iso",))
    ac._set_crystal_rotation = lambda model, r: order.append(("rxt", r))
    try:
        ac.run_mechanical_comsol(_rib2(), n_k=2, n_bands=2, template=__file__,
                                 elastic="iso")
        assert order[:3] == [("geometry",), ("iso",), ("rxt", 0.0)]
        assert ("cubic",) not in order
    finally:
        for n, v in zip(names, real):
            setattr(ac, n, v)


def test_rib2_loop_helpers_and_stub_run():
    import types
    import yaml
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
    import run_opt_comsol_rib as loop
    import objective_rib as R
    with open(os.path.join(os.path.dirname(__file__), "..", "configs",
                           "run_opt_comsol_rib2.yaml"), encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)
    assert cfg["celltype"] == "rib2" and cfg["optical"] == "none"
    assert cfg["rib2"]["mech_gap_mode"] == "complete"
    assert cfg["rib2"]["fixed_t"] == 0.25e-6
    with open(os.path.join(os.path.dirname(__file__), "..", "configs",
                           "run_one_rib2.yaml"), encoding="utf-8") as fh:
        one = yaml.safe_load(fh)
    assert one["rib2"]["mech_gap_mode"] == "complete" and len(one["u"]) == 4
    assert "tidy3d" not in cfg and "tidy3d" not in one
    bounds, targets, opts = loop._rib2_setup(dict(cfg, rib2=dict(cfg["rib2"],
                                                                 fixed_t=0.3e-6)))
    assert bounds["rib2"]["fixed"]["t"] == 0.3e-6
    for bad in (dict(optical="comsol"), dict(optical="tidy3d"), dict(xsect="wedge"),
                dict(rib2=dict(optical_study="opt TE"))):
        try:
            loop._rib2_setup(dict(cfg, **bad))
        except ValueError:
            pass
        else:
            raise AssertionError(f"rib2 loop accepted {bad}")
    w = R.rib2_score_weights(targets)
    rec = _rib2_with_fakes()
    kw = dict(t=0.25e-6, rxtal=0.0, mech_gap_mode="complete", weights=w)
    assert loop._rib2_match(rec, **kw)
    assert not loop._rib2_match(rec, **dict(kw, t=0.3e-6))
    assert loop._rib2_match(rec, **dict(kw, t=0.25e-6 + 0.4e-9))     # within 0.5 nm
    assert not loop._rib2_match(rec, **dict(kw, rxtal=45.0))
    assert not loop._rib2_match(rec, **dict(kw, mech_gap_mode="sym"))
    assert not loop._rib2_match(rec, **dict(kw, weights=dict(w, lambda_mech_window=1.0)))
    assert not loop._rib2_match(dict(rec, celltype="rib"), **kw)
    assert not loop._rib2_match(dict(rec, status="mech_failed"), **kw)
    # warm start through a stand-in for optuna (not needed to be installed)
    added = []
    fake_optuna = types.SimpleNamespace(
        distributions=types.SimpleNamespace(FloatDistribution=lambda lo, hi: (lo, hi)),
        trial=types.SimpleNamespace(create_trial=lambda **k: k))
    real_optuna = sys.modules.get("optuna")
    sys.modules["optuna"] = fake_optuna
    try:
        opt = types.SimpleNamespace(study=types.SimpleNamespace(add_trial=added.append))
        n = loop._warm_start_rib2(opt, [rec, dict(rec, status="infeasible")],
                                  bounds, 4, lambda r: loop._rib2_match(r, **kw))
    finally:
        if real_optuna is None:
            del sys.modules["optuna"]
        else:
            sys.modules["optuna"] = real_optuna
    assert n == 1 and added[0]["value"] == rec["score"]
    assert np.allclose([added[0]["params"][f"u{i}"] for i in range(4)], RIB2_U0,
                       atol=1e-6)
    # a short loop without COMSOL (mech: surrogate_stub, random sampler)
    with tempfile.TemporaryDirectory() as tmp:
        run = dict(cfg, mech="surrogate_stub", backend="random", n_init=2,
                   n_iter=3, out_json=os.path.join(tmp, "o.json"),
                   out_fig=os.path.join(tmp, "f", "p.png"),
                   progress_file=os.path.join(tmp, "progress.txt"),
                   db_path=os.path.join(tmp, "runs_rib2.sqlite3"))
        loop.main_rib2(run, os.path.join(tmp, "cfg.yaml"))
        with open(run["out_json"], encoding="utf-8") as fh:
            saved = json.load(fh)
        assert len(saved) == 3 and all(r["celltype"] == "rib2" for r in saved)
        assert all(r["score"] in (-10000.0, -9500.0) for r in saved)
        assert all(r["id"].startswith("rib2_") for r in saved)
        assert os.path.exists(run["out_fig"]) and os.path.exists(run["progress_file"])
        import database
        assert len(database.load_completed_results(run["db_path"])) == len(
            {r["id"] for r in saved})


def test_run_opt_comsol_rejects_unknown_celltype_and_rib2_optics():
    import subprocess
    import yaml
    script = os.path.join(os.path.dirname(__file__), "..", "scripts",
                          "run_opt_comsol.py")
    with open(os.path.join(os.path.dirname(__file__), "..", "configs",
                           "run_opt_comsol_rib2.yaml"), encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)
    with tempfile.TemporaryDirectory() as tmp:
        for change, needle in ((dict(celltype="rib3"), "not known"),
                               (dict(optical="comsol"), "mechanics-only")):
            path = os.path.join(tmp, "cfg.yaml")
            with open(path, "w", encoding="utf-8") as fh:
                yaml.safe_dump(dict(cfg, out_json=os.path.join(tmp, "o.json"),
                                    **change), fh)
            proc = subprocess.run([sys.executable, script, "--config", path],
                                  capture_output=True, text=True,
                                  env=dict(os.environ, PYTHONIOENCODING="utf-8"))
            assert proc.returncode == 2 and needle in proc.stdout, (
                change, proc.returncode, proc.stdout[-300:], proc.stderr[-500:])


def test_run_one_rib2_stub_and_override():
    """run_one.py with celltype rib2 (no COMSOL): own database, thickness and
    scoring override in the record, gaps.json written."""
    import subprocess
    import yaml
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "run_one.yaml")
        with open(path, "w", encoding="utf-8") as fh:
            yaml.safe_dump(dict(celltype="rib2", u=RIB2_U0, optical="none",
                                mech="surrogate_stub", xsect="rect", quiet=True,
                                out_dir=os.path.join(tmp, "out"),
                                rib2=dict(mech_gap_mode="complete",
                                          fixed_t=0.3e-6),
                                scoring_rib2=dict(lambda_mech_window=10.0)), fh)
        env = dict(os.environ, OMC_DB_PATH_RIB2=os.path.join(tmp, "r2.sqlite3"),
                   OMC_DB_PATH=os.path.join(tmp, "hole.sqlite3"),
                   PYTHONIOENCODING="utf-8")
        script = os.path.join(os.path.dirname(__file__), "..", "scripts", "run_one.py")
        proc = subprocess.run([sys.executable, script, "--config", path], env=env,
                              capture_output=True, text=True, encoding="utf-8")
        assert proc.returncode == 0, proc.stderr[-1500:]
        rec = json.loads(proc.stdout)
        assert rec["celltype"] == "rib2" and rec["status"] == "no_solver"
        assert rec["params"]["t"] == 0.3e-6 and rec["score"] == -9500.0
        assert rec["score_weights"]["lambda_mech_window"] == 10.0
        assert os.path.exists(os.path.join(tmp, "r2.sqlite3"))
        assert not os.path.exists(os.path.join(tmp, "hole.sqlite3"))
        assert os.listdir(os.path.join(tmp, "out", rec["id"])) == ["gaps.json"]
        # optics for rib2: an error, nothing saved
        with open(path, "w", encoding="utf-8") as fh:
            yaml.safe_dump(dict(celltype="rib2", u=RIB2_U0, optical="comsol",
                                mech="surrogate_stub", quiet=True), fh)
        proc = subprocess.run([sys.executable, script, "--config", path], env=env,
                              capture_output=True, text=True, encoding="utf-8")
        assert proc.returncode != 0 and "mechanics-only" in proc.stderr


if __name__ == "__main__":
    test_geometry_mapping_and_bounds()
    test_feasibility_rejects_oversized_hole()
    test_largest_gap_detects_clean_gap()
    test_surrogate_returns_telecom_gap()
    test_objective_end_to_end_surrogate()
    test_rib_u_mapping_roundtrip()
    test_rib_template_validity_rules()
    test_rib_fabricability_rules()
    test_hole_cell_unchanged_by_rib_support()
    test_interval_gap_single_and_union()
    test_guided_interval_gap_on_synthetic_bands()
    test_rib_objective_gates_and_no_solver()
    test_rib_objective_with_fake_comsol()
    test_optimizer_n_dim()
    test_rib_results_use_their_own_database()
    test_freq_penalty_numbers()
    test_gap_centre_window_is_gone_and_best_weighted_gap_is_chosen()
    test_rib_score_v4_terms_and_sum()
    test_rib_gap_choice_and_record_under_v4()
    test_deprecated_rib_options_warn_and_are_ignored()
    test_score_version_keeps_ids_and_warm_starts_apart()
    test_hole_scoring_is_unchanged_by_the_rib_score_change()
    test_hole_loop_fixed_t()
    test_run_one_writes_band_and_gap_files()
    test_run_outputs_from_record_arrays_and_failures()
    test_run_outputs_band_plots()
    test_rib2_geometry_mapping_feasibility_fabricability()
    test_rib2_objective_with_fake_comsol()
    test_rib2_ids_depend_on_thickness_and_never_collide()
    test_rib2_sentinels_and_score_floor()
    test_rib2_refuses_optics_and_unknown_options()
    test_rib_ids_and_scores_unchanged_by_rib2()
    test_rib2_database_and_template_identity()
    test_set_cubic_elasticity_on_a_fake_model()
    test_run_mechanical_comsol_sets_cubic_before_rotation()
    test_run_mechanical_comsol_iso_restores_the_template_material()
    test_set_isotropic_elasticity_undoes_cubic_on_a_fake_model()
    test_hole_mechanics_is_cubic_by_default_with_its_own_id()
    test_hole_cache_never_returns_iso_for_cubic()
    test_hole_tidy3d_folder_is_the_optics_id()
    test_hole_run_configs_default_to_cubic_100()
    test_hole_templates_frame_and_saved_material()
    test_set_elasticity_on_a_fake_model()
    test_hole_loop_and_run_one_solve_and_tag_the_same_elastic_model()
    test_hole_loop_warm_start_uses_one_elastic_model()
    test_hole_loop_refuses_a_bad_elastic_config_before_comsol()
    test_record_hole_elastic_for_re_solves()
    test_eval_t_sweep_ids_keep_the_old_form_for_iso()
    test_comsol_batch_refuses_isotropic_mechanics()
    test_plot_mech_bands_labels_the_elastic_model()
    test_rib2_loop_helpers_and_stub_run()
    test_run_opt_comsol_rejects_unknown_celltype_and_rib2_optics()
    test_run_one_rib2_stub_and_override()
    print("all tests passed")
