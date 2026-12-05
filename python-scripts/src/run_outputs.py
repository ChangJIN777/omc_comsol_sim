"""Band-structure and bandgap files of one evaluation (scripts/run_one.py).

write_run_outputs(rec, run_dir, bands) writes into run_dir (normally
results/run_one/<record id>/, see run_dir_for):

  gaps.json               ALWAYS, whatever the status: id, status (+ error /
                          reasons), backends, cross-section, u, params (m and
                          nm), score, G_o / G_m, and per domain the gap edges
                          and centre in Hz (+ THz / nm or GHz) when they are
                          known, the band files written, and the full record
                          without its `_`-prefixed band arrays.
  optical_bands.npz       when an optical band structure exists:
  mechanical_bands.npz      k_frac [n_k]            k_z*a/pi (X at 1)
                            freqs_hz [n_k, n_b]     Hz, NaN = no mode; every
                                                    sector side by side, so
                                                    scripts/plot_bands.py
                                                    (kind optical/mechanical)
                                                    reads it as it is
                            freqs_hz_<sector>       Hz, one per sector
                            sectors                 sector names (str)
                            a                       lattice constant, m
                            gap_f_lower_hz, gap_f_upper_hz, gap_f_center_hz,
                            gap_normalized          the scored gap (NaN if
                                                    unknown)
                            record_id, backend, units (str)
  optical_bands.csv       the same bands in long form, one row per (sector,
                          k, band), empty freq = no mode:
                          sector,k_a_over_pi,band,freq_Hz,freq_THz,wavelength_nm
  mechanical_bands.csv    sector,k_a_over_pi,band,freq_Hz,freq_GHz
                          (band is 0-based, as in plot_mech_bands' bands.csv)
  optical_bands.png       with plots=True (run_one: config `plots`, default
  mechanical_bands.png      on): band diagram, one colour per sector, the
                            scored gap of gaps.json shaded, the target of
                            configs/targets.yaml dashed, light cone (optics)

The band arrays come from `bands` (evaluate_candidate(bands_out=...), hole
cell) or else from the record's own _k_o/_freqs_o, _k_m/_freqs_m (rib cell,
Tidy3D). A stage that did not run has no band file. Every file is written on
its own: a failure is returned in the error list (and noted in gaps.json),
never raised, so a finished evaluation is never lost to it. Band files of an
earlier run of the same id that this run does not produce are removed, so a
folder always describes one evaluation.
"""
from __future__ import annotations

import csv
import json
import math
import os
import re

import numpy as np

_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
C0 = 299_792_458.0

DEFAULT_OUT_DIR = os.path.join("results", "run_one")
GAPS_NAME = "gaps.json"
STAGES = ("optical", "mechanical")
_REC_KEYS = dict(optical=("_k_o", "_freqs_o"), mechanical=("_k_m", "_freqs_m"))
# display unit of each domain: (csv column, scale from Hz)
_UNIT = dict(optical=("freq_THz", 1e-12), mechanical=("freq_GHz", 1e-9))
UNITS = dict(k_frac="k_z*a/pi (Gamma at 0, X at 1)", freqs_hz="Hz",
             a="m", params_m="m", params_nm="nm",
             normalized_gap="(f_upper - f_lower) / f_center")


def resolve_out_dir(value=None) -> str:
    """Root folder of the per-run folders: `out_dir` of the config, relative
    paths taken from python-scripts/ (like tidy3d.results_dir); None ->
    results/run_one."""
    value = os.path.expanduser(str(value)) if value else DEFAULT_OUT_DIR
    return os.path.normpath(value if os.path.isabs(value)
                            else os.path.join(_ROOT, value))


def run_dir_for(out_root, rec) -> str:
    """<out_root>/<record id> (characters unsafe in a file name replaced)."""
    name = re.sub(r"[^\w.-]", "_", str(rec.get("id") or "no_id"))
    return os.path.join(out_root, name)


# ---- band arrays ---------------------------------------------------------------

def _vec(x):
    a = np.asarray(x, dtype=float).ravel()
    return a if a.size else None


def _mat(x):
    """[n_k][n_b] (lists with None, or an array) -> float 2-D array, or None."""
    try:
        a = np.array(x, dtype=float)    # None -> NaN
    except (TypeError, ValueError):     # ragged
        return None
    return a if a.ndim == 2 else None


def band_sets(rec, bands=None):
    """{stage: entry or None}; entry = dict(k_frac, sectors {name: [n_k, n_b]
    Hz}, a, gap, gap_method, source). `bands` (evaluate_candidate's
    bands_out) is preferred to the record's _-prefixed arrays."""
    bands = bands or {}
    a_rec = (rec.get("params") or {}).get("a")
    out = {}
    for stage in STAGES:
        e = bands.get(stage)
        kk, fk = _REC_KEYS[stage]
        if e is not None:
            k, raw = e.get("k_frac"), {e.get("sector") or "bands": e.get("freqs_hz")}
            entry = dict(a=e.get("a", a_rec), gap=e.get("gap"),
                         gap_method=e.get("gap_method"),
                         source="evaluate_candidate")
        elif rec.get(kk) is not None and rec.get(fk) is not None:
            fm = rec[fk]
            k = rec[kk]
            raw = (dict(fm) if isinstance(fm, dict) else {"bands": fm})
            entry = dict(a=a_rec, gap=None, gap_method=None,
                         source="record %s/%s" % (kk, fk))
        else:
            out[stage] = None
            continue
        k = _vec(k) if k is not None else None
        sectors = {}
        for name, f in raw.items():
            m = _mat(f) if f is not None else None
            if k is not None and m is not None and m.shape[0] == k.size:
                sectors[str(name)] = m
        out[stage] = (dict(entry, k_frac=k, sectors=sectors)
                      if sectors else None)
    return out


def _num(x):
    try:
        x = float(x)
    except (TypeError, ValueError):
        return float("nan")
    return x


def _write_npz(path, stage, entry, rec):
    k, sectors = entry["k_frac"], entry["sectors"]
    gap = entry.get("gap") or {}
    arrays = {"freqs_hz_" + re.sub(r"\W", "_", s): b for s, b in sectors.items()}
    np.savez(path, k_frac=k,
             freqs_hz=np.concatenate(list(sectors.values()), axis=1),
             sectors=np.array(list(sectors), dtype=str),
             a=_num(entry.get("a")),
             gap_f_lower_hz=_num(gap.get("f_lower")),
             gap_f_upper_hz=_num(gap.get("f_upper")),
             gap_f_center_hz=_num(gap.get("f_center")),
             gap_normalized=_num(gap.get("normalized_gap")),
             record_id=np.array(str(rec.get("id"))),
             backend=np.array(str(rec.get("optical_backend" if stage == "optical"
                                          else "mech_backend"))),
             units=np.array("k_frac: k_z*a/pi (X at 1); freqs_hz*: Hz; a: m; "
                            "gap_*_hz: Hz; NaN = no mode / unknown"),
             **arrays)


def _write_csv(path, stage, entry):
    col, scale = _UNIT[stage]
    head = ["sector", "k_a_over_pi", "band", "freq_Hz", col]
    if stage == "optical":
        head.append("wavelength_nm")
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(head)
        for s, b in entry["sectors"].items():
            for i, kk in enumerate(entry["k_frac"]):
                for j in range(b.shape[1]):
                    f = b[i, j]
                    ok = bool(np.isfinite(f))
                    row = [s, "%.6g" % kk, j, "%.9g" % f if ok else "",
                           "%.9g" % (f * scale) if ok else ""]
                    if stage == "optical":
                        row.append("%.6g" % (C0 / f * 1e9) if ok and f > 0 else "")
                    w.writerow(row)


# ---- band plots ----------------------------------------------------------------

# display unit of each domain for the plots: (scale from Hz, axis label)
_PLOT_UNIT = dict(optical=(1e-12, "Frequency [THz]"),
                  mechanical=(1e-9, "Frequency [GHz]"))
# one colour per sector (rib: sym / antisym, ...)
_SECTOR_COLORS = ("#1f5fa6", "#d1495b", "#2a9d8f", "#e9a23b", "#6a4c93",
                  "#577590")


def plot_targets():
    """{stage: target frequency in Hz} from configs/targets.yaml, for the
    dashed reference line of the plots; a stage is left out if unreadable."""
    out = {}
    try:
        import yaml
        with open(os.path.join(_ROOT, "configs", "targets.yaml"),
                  encoding="utf-8") as fh:
            t = yaml.safe_load(fh) or {}
        nm = _finite((t.get("optical") or {}).get("target_wavelength_nm"))
        ghz = _finite((t.get("mechanical") or {}).get("target_frequency_GHz"))
        if nm and nm > 0:
            out["optical"] = C0 / (nm * 1e-9)
        if ghz and ghz > 0:
            out["mechanical"] = ghz * 1e9
    except Exception:
        pass
    return out


def _write_png(path, stage, entry, gap, rec, target_hz=None):
    """Band diagram of one domain: every band of every sector (one colour per
    sector), the scored gap of gaps.json shaded, the light cone (optics) and
    the target frequency (dashed). matplotlib's object API only: no pyplot,
    so no global backend or open figures are left behind."""
    from matplotlib.figure import Figure     # ImportError -> reported by caller
    scale, ylabel = _PLOT_UNIT[stage]
    k = entry["k_frac"]
    fig = Figure(figsize=(6.4, 5.0))
    ax = fig.add_subplot()
    multi = len(entry["sectors"]) > 1
    for i, (name, b) in enumerate(entry["sectors"].items()):
        color = _SECTOR_COLORS[i % len(_SECTOR_COLORS)]
        # columns as the backend stored them (ascending per k there); a
        # re-sort would shift a band into the next column wherever one is NaN
        f = b * scale
        for j in range(f.shape[1]):
            ax.plot(k, f[:, j], "-o", color=color, lw=1.4, ms=2.5,
                    label=name if multi and j == 0 else None)
    x_lo, x_hi = min(0.0, float(np.nanmin(k))), max(1.0, float(np.nanmax(k)))
    ax.set_xlim(x_lo, x_hi)
    y_lo, y_hi = ax.get_ylim()

    # the scored gap, exactly as gaps.json reports it
    G, fc = gap.get("normalized_gap"), gap.get("f_center_Hz")
    lo, hi = gap.get("f_lower_Hz"), gap.get("f_upper_Hz")
    if gap.get("found") and (lo is None or hi is None) and G and fc:
        lo, hi = fc * (1 - G / 2), fc * (1 + G / 2)
    if gap.get("found") and lo is not None and hi is not None and hi > lo:
        ax.axhspan(lo * scale, hi * scale, color="#ffd27f", alpha=0.55,
                   zorder=0, label="scored gap")
        y_lo, y_hi = min(y_lo, lo * scale), max(y_hi, hi * scale)

    if target_hz:
        t_lbl = ("target %.0f nm" % (C0 / target_hz * 1e9) if stage == "optical"
                 else "target %g GHz" % (target_hz * 1e-9))
        ax.axhline(target_hz * scale, ls="--", color="grey", lw=1, label=t_lbl)

    # light cone of a 1D-periodic beam in air: f > c*k/(2*pi), k = k_frac*pi/a
    a = _finite(entry.get("a"))
    if stage == "optical" and a and a > 0:
        kk = np.linspace(x_lo, x_hi, 200)
        ax.fill_between(kk, C0 * kk / (2 * a) * scale, y_hi,
                        color="0.6", alpha=0.25, lw=0, zorder=0,
                        label="light cone")
    ax.set_ylim(y_lo, y_hi)

    if G is not None and G > 0 and fc:
        where = ("%.0f nm" % (C0 / fc * 1e9) if stage == "optical"
                 else "%.3g GHz" % (fc * 1e-9))
        g_txt = "gap %.1f%% at %s" % (100 * G, where)
    else:
        g_txt = "no gap"
    method = gap.get("gap_method")
    backend = rec.get("optical_backend" if stage == "optical" else "mech_backend")
    method = str(method) if method else ""
    if len(method) > 60:
        method = method[:57] + "..."
    ax.set_title("%s bands (%s)  -  %s\n%s%s" % (
        stage.capitalize(), backend, g_txt, rec.get("id"),
        "  |  %s" % method if method else ""), fontsize=9)
    ax.set_xlabel(r"Bloch wavevector  $k_z a/\pi$   ($\Gamma$ = 0, X = 1)")
    ax.set_ylabel(ylabel)
    ax.grid(alpha=0.3)
    if ax.get_legend_handles_labels()[1]:
        ax.legend(loc="best", fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=150)


# ---- gap summary ---------------------------------------------------------------

def _finite(x):
    try:
        x = float(x)
    except (TypeError, ValueError):
        return None
    return x if math.isfinite(x) else None


def _gap_edges(rec, stage, entry):
    """(gap dict with f_lower/f_upper/f_center/found or None, method)."""
    if entry is not None and entry.get("gap"):
        return entry["gap"], entry.get("gap_method")
    if stage == "optical" and isinstance(rec.get("optical_gap_detail"), dict):
        method = (rec.get("optical_tidy3d_detail") or {}).get("gap_method")
        return rec["optical_gap_detail"], method
    if stage == "mechanical" and isinstance(rec.get("mech_gaps"), dict):
        mode = rec.get("mech_gap_mode")
        if isinstance(rec["mech_gaps"].get(mode), dict):
            return rec["mech_gaps"][mode], "interval_gap (%s)" % mode
    return None, None


def gap_summary(rec, stage, entry):
    """Gap of one domain: the record's G and centre, plus the edges when known."""
    G = _finite(rec.get("optical_gap" if stage == "optical" else "mechanical_gap"))
    fc = _finite(rec.get("optical_center_frequency" if stage == "optical"
                         else "mechanical_center_frequency"))
    gap, method = _gap_edges(rec, stage, entry)
    gap = gap or {}
    f_lo, f_hi = _finite(gap.get("f_lower")), _finite(gap.get("f_upper"))
    found = gap.get("found")
    if found is False:              # an empty gap has no edges
        f_lo = f_hi = None
    if fc is None or fc <= 0:
        fc = _finite(gap.get("f_center")) if found else None
    fc = fc if fc and fc > 0 else None
    out = dict(normalized_gap=G, found=(bool(found) if found is not None
                                         else (G is not None and G > 0)),
               f_lower_Hz=f_lo, f_upper_Hz=f_hi, f_center_Hz=fc,
               gap_method=method)
    width = (f_hi - f_lo if f_lo is not None and f_hi is not None
             else G * fc if G is not None and fc is not None else None)
    if stage == "optical":
        out.update(f_center_THz=fc * 1e-12 if fc else None,
                   center_wavelength_nm=C0 / fc * 1e9 if fc else None,
                   gap_width_THz=width * 1e-12 if width is not None else None)
    else:
        out.update(f_center_GHz=fc * 1e-9 if fc else None,
                   mechanical_gap_GHz=width * 1e-9 if width is not None else None)
        if isinstance(rec.get("mech_gaps"), dict):
            out["gaps"] = rec["mech_gaps"]          # rib: every sector
    return out


def _clean(x):
    """JSON-safe copy: NaN/inf -> None, numpy -> Python."""
    if isinstance(x, dict):
        return {str(k): _clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_clean(v) for v in x]
    if isinstance(x, np.ndarray):
        return _clean(x.tolist())
    if isinstance(x, np.generic):
        x = x.item()
    if isinstance(x, float) and not math.isfinite(x):
        return None
    return x


def gaps_document(rec, sets, band_files, errors):
    params = rec.get("params") or {}
    opt = gap_summary(rec, "optical", sets.get("optical"))
    mech = gap_summary(rec, "mechanical", sets.get("mechanical"))
    doc = dict(
        id=rec.get("id"), status=rec.get("status"),
        celltype=rec.get("celltype", "hole"),
        error=rec.get("error"), reasons=rec.get("reasons"),
        optical_backend=rec.get("optical_backend"),
        mech_backend=rec.get("mech_backend"), xsect=rec.get("xsect"),
        u=rec.get("u"), params_m=params,
        params_nm={k: (v * 1e9 if isinstance(v, (int, float)) else v)
                   for k, v in params.items()},
        score=rec.get("score"),
        G_o=opt["normalized_gap"], G_m=mech["normalized_gap"],
        mechanical_gap_GHz=mech["mechanical_gap_GHz"],
        optical=opt, mechanical=mech,
        band_files=band_files, units=UNITS,
        record={k: v for k, v in rec.items() if not str(k).startswith("_")})
    if errors:
        doc["write_errors"] = list(errors)
    return _clean(doc)


# ---- entry point ---------------------------------------------------------------

def write_run_outputs(rec, run_dir, bands=None, plots=False):
    """Write gaps.json and the band files of one record into run_dir; with
    plots=True also <stage>_bands.png (needs matplotlib; shades the gap
    gaps.json reports).

    Returns (paths written, error messages). Never raises for a file that
    cannot be written; only an unusable run_dir is reported the same way.
    """
    paths, errors = [], []
    try:
        os.makedirs(run_dir, exist_ok=True)
    except OSError as e:
        return paths, ["%s: %s" % (run_dir, e)]
    try:
        sets = band_sets(rec, bands)
    except Exception as e:      # malformed arrays: still write gaps.json
        sets, errors = {s: None for s in STAGES}, ["band arrays: %r" % e]
    targets = plot_targets() if plots else {}
    band_files = {}
    for stage in STAGES:
        entry = sets.get(stage)
        written = []
        png = None
        if plots:
            def png(p, stage=stage, entry=entry):
                _write_png(p, stage, entry, gap_summary(rec, stage, entry),
                           rec, targets.get(stage))
        for ext, writer in (("npz", lambda p: _write_npz(p, stage, entry, rec)),
                            ("csv", lambda p: _write_csv(p, stage, entry)),
                            ("png", png)):
            path = os.path.join(run_dir, "%s_bands.%s" % (stage, ext))
            try:
                if entry is None or writer is None:  # stale file of an earlier run
                    if os.path.exists(path):
                        os.remove(path)
                    continue
                writer(path)
                written.append(os.path.basename(path))
                paths.append(path)
            except Exception as e:
                errors.append("%s: %r" % (os.path.basename(path), e))
        band_files[stage] = (dict(files=written, source=entry["source"],
                                  sectors=list(entry["sectors"]),
                                  n_k=int(entry["k_frac"].size),
                                  n_bands={s: int(b.shape[1]) for s, b
                                           in entry["sectors"].items()})
                             if entry is not None else None)
    path = os.path.join(run_dir, GAPS_NAME)
    try:
        doc = gaps_document(rec, sets, band_files, errors)
        text = json.dumps(doc, indent=2, allow_nan=False, default=str)
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(text + "\n")
        paths.insert(0, path)
    except Exception as e:
        errors.append("%s: %r" % (GAPS_NAME, e))
    return paths, errors
