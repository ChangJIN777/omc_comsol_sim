"""Standalone characterization of the best result from opt_results_t5d.json.

Usage:
    python scripts/characterize_best.py [--mph PATH] [--json PATH] [--n-k N]
                                        [--elastic cubic|iso] [--rxtal-deg 0|45]

Elasticity: the mechanical sweeps are re-solved with the elastic model of
the chosen record (its `elastic_model`; records without one were solved with
the isotropic template). --elastic / --rxtal-deg pick the best record OF
THAT elastic model (run_opt_comsol.py passes its own), so a cubic run is
never characterized with an isotropic record or the reverse.
"""
import argparse, json, sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import mph

# Import characterization internals from the optimizer script
from scripts.run_opt_comsol import _run_characterization
from objective import (resolve_hole_elastic, hole_elastic_model,   # noqa: E402
                       hole_elastic_tag, record_elastic_tag)

DEFAULT_MPH  = "comsol/omc_unitcell_iso.mph"     # xsect wedge
RECT_MPH     = "comsol/omc_unitcell.mph"         # xsect rect
DEFAULT_JSON = "results/opt_results_t5d_iso.json"
DEFAULT_OUT  = "results/figures"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mph",    default=None,
                    help="template; default by --xsect "
                         f"(wedge: {DEFAULT_MPH}, rect: {RECT_MPH})")
    ap.add_argument("--xsect",  default="wedge", choices=("rect", "wedge"),
                    help="cross-section of the optimization (default wedge, "
                         "what run_opt_comsol.py has always used). rect: only "
                         "the thickness-parity family of each optical study "
                         "is plotted and scored")
    ap.add_argument("--json",   default=DEFAULT_JSON)
    ap.add_argument("--out-dir", default=DEFAULT_OUT)
    ap.add_argument("--n-k",    type=int, default=7)
    ap.add_argument("--n-bands-opt", type=int, default=4)
    ap.add_argument("--study-opt",   default="opt TE")
    ap.add_argument("--study-mech",  default="mech sym")
    ap.add_argument("--no-fy",    action="store_true")
    ap.add_argument("--no-cache", action="store_true",
                    help="Force fresh COMSOL sweeps, ignoring any cached NPZ data")
    ap.add_argument("--opt-mode-solnum", type=int, default=None,
                    help="Force this 1-based eigenmode index for the plotted "
                         "TE mode profile, instead of the 'highest mode below "
                         "the gap' heuristic. Inspect "
                         "results/mode_exports/*_all_modes_manifest.txt "
                         "(dumped automatically every run) to find which "
                         "solnum is the real physical dielectric-band mode "
                         "vs. a spurious scattering-boundary artifact.")
    ap.add_argument("--elastic", default=None, choices=("cubic", "iso"),
                    help="only records of this elastic model are candidates "
                         "(default: any; the chosen record's own model is "
                         "used for the re-solve)")
    ap.add_argument("--rxtal-deg", type=float, default=None,
                    help="crystal rotation of --elastic cubic: 0 (default, "
                         "beam along <100>) or 45 (<110>)")
    args = ap.parse_args()
    want_tag = None
    if args.elastic is not None or args.rxtal_deg is not None:
        try:
            el, rx = resolve_hole_elastic(args.elastic, args.rxtal_deg)
        except ValueError as err:
            ap.error(str(err))
        args.elastic, args.rxtal_deg = el, rx
        want_tag = hole_elastic_tag(hole_elastic_model(el, rx))
    if args.mph is None:
        args.mph = RECT_MPH if args.xsect == "rect" else DEFAULT_MPH

    # Allow relative paths from repo root
    root = os.path.join(os.path.dirname(__file__), "..")
    mph_path  = args.mph  if os.path.isabs(args.mph)  else os.path.join(root, args.mph)
    json_path = args.json if os.path.isabs(args.json) else os.path.join(root, args.json)
    out_dir   = args.out_dir if os.path.isabs(args.out_dir) else os.path.join(root, args.out_dir)
    os.makedirs(out_dir, exist_ok=True)

    # Fake args namespace for _run_characterization
    args.out_fig = os.path.join(out_dir, "opt_progress.png")
    args.skip_characterization = False

    # Load best result
    with open(json_path, encoding="utf-8") as f:
        data = json.load(f)
    succ = [r for r in data if r.get("status") == "success" and r.get("G_o", 0) > 0]
    if args.elastic is not None:
        n_all = len(succ)
        succ = [r for r in succ if record_elastic_tag(r) == want_tag]
        print(f"Elastic model {args.elastic} (rxtal {args.rxtal_deg:g} deg): "
              f"{len(succ)} of {n_all} successful records")
    if not succ:
        print("No successful results found in JSON.")
        sys.exit(1)
    best = max(succ, key=lambda r: r.get("score", -99))
    print(f"Best result: G_o={best['G_o']*100:.1f}%  G_m={best['G_m']*100:.1f}%  "
          f"score={best['score']:+.4f}")

    # Start COMSOL and load model
    print(f"Starting COMSOL... loading {mph_path}")
    client = mph.start()
    model  = client.load(mph_path)

    try:
        out_path = _run_characterization(model, best, args, out_dir=out_dir,
                                         no_cache=args.no_cache)
        print(f"\nFigure saved to: {out_path}")
    finally:
        client.clear()


if __name__ == "__main__":
    main()
