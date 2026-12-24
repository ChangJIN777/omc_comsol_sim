#!/usr/bin/env python3
"""Evaluate ONE candidate and save the result.

Usage:
    python scripts/run_one.py                             # uses configs/run_one.yaml
    python scripts/run_one.py --config path/to/run_one.yaml

All settings live in the YAML config (default: configs/run_one.yaml). The `u`
key takes 5 normalized values (ua, uw, uhx, uhy, ut), each in [0,1], mapping to
(a, w, hx, hy, t) via src/geometry.py:u_to_geometry -- see configs/bounds.yaml
for the physical ranges. A legacy 4-value `u` is still accepted for
backward compatibility and pins thickness t to its minimum (t=t_min).

Stage progress (feasibility / optical / mechanical / score) is printed to
stderr as each stage starts and finishes, so stdout stays pure JSON even when
redirected to a file. With `optical: tidy3d` the Tidy3D web progress (upload,
task status and progress bars, estimated cost, download) and the engine's own
steps (building, uploading, running, analyzing) are shown on stderr as well.
Set `quiet: true` in the config to suppress all of it (errors remain).

Besides the database record, every run writes its band structure and gaps to
<out_dir>/<record id>/ (config key `out_dir`, default results/run_one,
relative to python-scripts/; see src/run_outputs.py for the formats):
  gaps.json                              always, whatever the status
  optical_bands.npz, optical_bands.csv   when optics ran (k, every band, Hz)
  mechanical_bands.npz, .csv             when mechanics ran
  optical_bands.png, mechanical_bands.png  band diagrams with the scored gap
                                         (the one in gaps.json) shaded; on by
                                         default, `plots: false` turns them off
The .npz files have the k_frac / freqs_hz keys of scripts/plot_bands.py. The
paths are printed to stderr (unless quiet); a file that cannot be written
(e.g. a plot without matplotlib) is reported there and never stops the run.
"""
import argparse
import json
import os
import sys
import time

import yaml

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from objective import evaluate_candidate          # noqa: E402
from geometry import n_dim                        # noqa: E402
from database import save_result, db_path         # noqa: E402
from cli_progress import make_stderr_reporter, _fmt_time  # noqa: E402
from run_outputs import resolve_out_dir, run_dir_for, write_run_outputs  # noqa: E402


_DEFAULT_CONFIG = os.path.join(os.path.dirname(__file__), "..", "configs",
                               "run_one.yaml")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", default=_DEFAULT_CONFIG,
                    help="Path to the YAML config (default: configs/run_one.yaml)")
    args = ap.parse_args()

    with open(args.config, encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)

    u = [float(x) for x in cfg["u"]]
    optical = cfg["optical"]
    mech = cfg["mech"]
    quiet = cfg["quiet"]
    # Optional keys, absent from hole configs: cell type and the rib options
    # (see configs/run_one_rib.yaml); rib2 reads its own `rib2:` section and
    # an optional `scoring_rib2:` override (configs/run_one_rib2.yaml).
    celltype = cfg.get("celltype", "hole")
    rib_options = cfg.get("rib2" if celltype == "rib2" else "rib") or None
    targets = None
    if celltype == "rib2" and cfg.get("scoring_rib2"):
        from objective import _load
        from objective_rib import merge_scoring_rib2
        targets = merge_scoring_rib2(_load("targets.yaml"), cfg["scoring_rib2"])
    # `tidy3d:` section, read by optical: tidy3d only (cloud opt-in and credit
    # budget; see configs/run_one_tidy3d.yaml and src/optical_tidy3d.py).
    tidy3d_options = cfg.get("tidy3d") if optical == "tidy3d" else None
    # Cross-section: rect (default) | wedge. Selects the COMSOL template and
    # the Tidy3D geometry; rect keeps only thickness-even optical modes.
    xsect = cfg.get("xsect")
    # Hole cell only, optional: elasticity of the COMSOL mechanics, cubic
    # (default: C11/C12/C44 of configs/materials.yaml) | iso (the template's
    # E = 1050 GPa, nu = 0.1), and the crystal rotation about the thickness
    # axis, 0 (beam along <100>, default) | 45 (<110>; cubic only). The rib
    # cells refuse these keys (rotation: rib.rxtal_deg / rib2.rxtal_deg).
    elastic = cfg.get("elastic")
    rxtal_deg = cfg.get("rxtal_deg")
    # Optional: root of the per-run band/gap folders (absent = results/run_one).
    out_root = resolve_out_dir(cfg.get("out_dir"))
    # Optional: band-diagram PNGs next to the band files (absent = on).
    plots = bool(cfg.get("plots", True))

    if celltype == "hole":
        if len(u) not in (4, 5):
            ap.error(f"config `u` takes 4 (legacy) or 5 values (ua uw uhx uhy [ut]), got {len(u)}")
    elif len(u) != n_dim(celltype):
        ap.error(f"config `u` takes {n_dim(celltype)} values for celltype "
                 f"{celltype!r}, got {len(u)}")

    on_stage = None if quiet else make_stderr_reporter()

    # band arrays the hole record does not keep (rib records hold their own)
    bands = {}
    rec = evaluate_candidate(u, optical_backend=optical,
                             mech_backend=mech, on_stage=on_stage,
                             celltype=celltype, rib_options=rib_options,
                             tidy3d_options=tidy3d_options, xsect=xsect,
                             verbose=not quiet, bands_out=bands,
                             targets=targets, elastic=elastic,
                             rxtal_deg=rxtal_deg)

    if not quiet:
        t0 = time.time()
        print("[saving] writing result record ... running", file=sys.stderr)
    save_result(rec, db_path(celltype))
    if not quiet:
        print(f"[saving] writing result record ... done ({_fmt_time(time.time()-t0)})",
              file=sys.stderr)

    # band structure + gap files; the record is saved already, so nothing
    # here may stop the run
    try:
        paths, errors = write_run_outputs(rec, run_dir_for(out_root, rec), bands,
                                          plots=plots)
    except Exception as e:  # pragma: no cover - write_run_outputs catches its own
        paths, errors = [], [repr(e)]
    if not quiet:
        for p in paths:
            print(f"[saving] {p}", file=sys.stderr)
    for err in bands.get("errors", []):
        print(f"[saving] WARNING: band data not collected: {err}", file=sys.stderr)
    for err in errors:
        print(f"[saving] WARNING: band/gap file not written: {err}",
              file=sys.stderr)

    print(json.dumps(rec, indent=2))


if __name__ == "__main__":
    main()
