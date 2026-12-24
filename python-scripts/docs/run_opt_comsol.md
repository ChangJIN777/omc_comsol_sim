# `run_opt_comsol.py` — COMSOL co-optimization driver

Co-optimizes the optical **and** mechanical bandgaps of a 1D diamond OMC unit
cell by driving COMSOL directly, iteration by iteration, with a Bayesian
optimizer (Optuna TPE, or a Halton random-search fallback). The optical gap can
come from COMSOL (default) or from **Tidy3D** FDTD on the cloud
(`optical: tidy3d`, see [Tidy3D optics](#tidy3d-optics)); mechanics is always
COMSOL.

- **Optical target:** TE bandgap ≥ 20%, center near 1550 nm.
- **Mechanical target:** breathing-mode (`fy > 0.5`) gap ≥ 20%, center in 5–10 GHz.

This is the **production driver** for the hole-cell campaign. It is a
self-contained program: unlike `run_loop.py` (which composes `src/objective.py`,
`src/optimizer.py`, and the `src/*_comsol.py` backends), `run_opt_comsol.py`
carries its own inline candidate evaluator, scoring function, optimizer wrapper,
COMSOL band sweeps, gap detectors, and plotting. The two are **parallel
pipelines targeting the same physics problem**, not layered components — see
[Relationship to `run_loop.py`](#relationship-to-run_looppy). A config with
`celltype: rib` is handed to `scripts/run_opt_comsol_rib.py` instead.

---

## Prerequisites

- **COMSOL 6.x + MPh** reachable from Python (`comsol_client.get_model`).
  Runs on the user's Mac where COMSOL LiveLink is available.
- **The `.mph` template**, chosen by `xsect`: `comsol/omc_unitcell_iso.mph`
  (wedge, the default) or `comsol/omc_unitcell.mph` (`xsect: rect`). It must
  expose the studies named by `study_mech` / `study_opt` (defaults `mech sym`,
  `opt TE`) and geometry parameters `a, w, t, hx, hy`. The script exits early
  if the template is missing.
- **Optuna** (optional). If importable, TPE is used; otherwise the script falls
  back to a built-in Halton sampler. No code change needed either way.
- **matplotlib** (progress figures), **numpy**.
- **Tidy3D** (only for `optical: tidy3d`): the `tidy3d` package, a Flexcompute
  API key, and FlexCredits.

---

## Quick start

```bash
# From the python-scripts/ directory:
python scripts/run_opt_comsol.py                                   # configs/run_opt_comsol.yaml
python scripts/run_opt_comsol.py --config configs/my_campaign.yaml
```

`--config` is the **only** command-line flag. Every setting (iteration budget,
sweep resolution, studies, scoring toggles, output paths, optics engine) is a
key in the YAML file; for a quick smoke test copy the default config and lower
`n_iter` / `n_k`, and set `skip_characterization: true`.

The run **auto-resumes** from any existing `out_json`.

---

## How it works

Each candidate is a **5-D normalized vector** `u ∈ [0,1]⁵` mapping to physical
`(a, w, hx, hy, t)` via `src/geometry.py:u_to_geometry` (ranges in
`configs/bounds.yaml`). The main loop runs **`n_iter` total iterations**:

```
for it in range(n_iter):
    u        = opt_ask(optimizer)          # Optuna TPE or Halton
    g        = u_to_geometry(u)
    ok       = check_feasibility(g)        # min feature size, before any solve
    if not ok: save infeasible record; continue
    rec      = evaluate(g):
                 [optical: tidy3d] run_optical_tidy3d   # optics FIRST
                 _mech_sweep + breathing_gap             # COMSOL mechanics
                 [optical: comsol] _opt_sweep + optical_gap_tracked
                 score_result(...)
    save_result(rec)                       # → SQLite (+ JSONL fallback)
    opt_tell(optimizer, u, score)          # feed the optimizer
    _save_json / _plot_progress / _save_progress   # every iteration
# end of run:
characterize_best.py (fresh subprocess)    # unless skip_characterization
```

**Fixed thickness.** Set `fixed_t` (meters, within `bounds.yaml`'s `t` range)
to hold `t` instead of searching it. The optimizer then searches `a, w, hx, hy`
only (Optuna space `u0..u3`); `u[4]` is pinned to the value that maps to
`fixed_t`, and `params.t` is set to `fixed_t` exactly. Records keep a 5-D `u`
and gain a `fixed_t` field. Only prior results with `t` within 0.5 nm of
`fixed_t` seed the warm start, so use a new `out_json` per thickness. A
`fixed_t` outside the bounds exits with code 2 before COMSOL starts.

**`n_init` is a subset of `n_iter`, not additive.** With `n_iter: 30`,
`n_init: 8` you get **30** total recorded evaluations, the first ~8 being
random/Halton startup asks before TPE's model takes over. (This differs from
`run_loop.py`, whose total is `n_init + n_iter`.)

**All trials are recorded** — startup asks, TPE asks, and infeasible/failed
candidates alike. Infeasible candidates get `status="infeasible"`,
`score=-10000` (`INFEASIBLE_SCORE`); caught solver exceptions get
`status="failed"`, `score=-9500` (`FAILED_SCORE`). Since score version 6
(2026-12-02) both rank below every real cell, whose score is floored at
`REAL_SCORE_FLOOR = -9000`. With the old sentinels (-10, -5) an off-target
real cell (about -2000 under the flat top) ranked below an unbuildable one,
and TPE steered into the infeasible region (v3 run: 95 of 98 infeasible).

**Resume / warm-start.** On startup, prior results in `out_json` are replayed
into the optimizer: `u` is recomputed from the stored physical params with the
*current* bounds, the score is recomputed with the *current* constants and this
run's `require_*` settings, and the trial is added with `add_trial`. Only
records solved with the **same optics engine** are used (records without
`optical_engine` count as COMSOL). The replay is **not** re-saved. Set
`fresh_start: true` to discard prior results (the old JSON is backed up to
`<file>.bak` first).

**Record ids** hash the physical geometry (nm-rounded), plus the cross-section
and diamond index when they differ from the legacy wedge / n = 2.40, plus the
Tidy3D settings for `optical: tidy3d`. So a rect record never replaces a wedge
one, and a Tidy3D record never replaces a COMSOL one of the same cell.

---

## Tidy3D optics

Set `optical: tidy3d` to compute the optical gap with Tidy3D FDTD
(`src/optical_tidy3d.py`, `diamond_bandStructure_sim.py`) on the Flexcompute
cloud. **This costs FlexCredits.** Mechanics stays in COMSOL.

```yaml
optical: tidy3d
tidy3d:
  allow_cloud: true       # must be true to upload anything
  mode: run               # run | dry_run (local build, free) | estimate (price only, free)
  max_credits: 1.0        # budget of this whole loop
  k_mode: x_only          # x_only: 1 simulation at X | sweep: n_k simulations
  # n_k: 7
  results_dir: results/tidy3d
  folder_name: omc_unitcell
  reuse_results: true     # a cell already downloaded is re-analyzed, not paid again
  keep_hdf5: best         # all | best | none
```

The section is read only when `optical: tidy3d`, and is validated before COMSOL
starts: an unknown key, a bad value, or a `study_opt` other than `opt TE` /
`opt TM` exits with code 2. Every option is documented in
`configs/run_one_tidy3d.yaml`.

- **Optics runs before mechanics.** If Tidy3D refuses a candidate — cloud not
  allowed, `mode: dry_run` or `estimate`, `max_credits` missing or used up —
  nothing is charged and COMSOL is not touched. The record is saved with
  `status="optical_not_run"`, `optical_tidy3d_stop=<kind>` and an id suffixed
  with the kind (so it never overwrites a paid result), and **the loop stops**.
  The optimizer is not told about that candidate.
- **Cost.** One hole cell with `k_mode: x_only` has cost about 0.025 credits.
  `k_mode: sweep` costs `n_k` times that. Every started batch is logged in
  `results/tidy3d/credit_ledger.jsonl`; `max_credits_total` caps the ledger
  total across runs. The end-of-run summary prints the credits used.
- **Scoring.** `x_only` scores the fundamental gap at X; COMSOL tracks the gap
  over k = 0.5–1 (π/a). Use `k_mode: sweep` to match the COMSOL sweep. The
  score function is the same for both engines.
- **Files.** Each cell gets `results/tidy3d/hole/<record id>/` with
  `plan.json`, `params.json`, `bands.csv`, `evaluation.json` and the downloaded
  `.hdf5` files. With `keep_hdf5: best` only the best cell keeps its `.hdf5`.
  Plot a cell with `scripts/plot_tidy3d_bands.py <record id>`.
- **Confirmation.** The end-of-run characterization re-solves the best cell in
  COMSOL, i.e. confirms the Tidy3D finalist with the other engine. It is skipped
  if the loop stopped before any evaluation.
- **Use separate output files** (`out_json`, `progress_file`, `out_fig`) for a
  Tidy3D campaign. The warm start already ignores the other engine, but the
  progress plot and the "overall best" read the whole file.

---

## Scoring

The optimizer **maximizes** `score_result()` (higher = better). In the default
co-optimized mode (both gaps required):

```
score = G_o + Δf_m[GHz]                                  # Δf_m = G_m · f_m (gap width)
        − 20.0 · max(0, g_min_opt  − G_o)²                 # optical gap shortfall
        − max(0, 1.6 − Δf_m)² / 1.6                        # mechanical gap shortfall [GHz]
        − 2000 · r / (1 + r),  r = (|f_o_c − f_1550| / 2 THz)⁸   # optical center off 1550 nm (flat top)
        − 2000 · max(0, (f_o_c − c/2a) / (c/2a))²          # light-cone penalty
        − 2000 · (max(0, (5 GHz − f_m)/5 GHz)² + max(0, (f_m − 10 GHz)/10 GHz)²)  # mech window
```

- **Base** is the *sum* of the optical gap ratio `G_o` and the mechanical gap
  **width in GHz** `Δf_m = G_m · f_m` (score version 4, since 2026-12-02), at
  weight 1 per GHz. A 1.5 GHz mechanical gap adds 1.5, while `G_o` is about
  0.2, so the mechanics dominates the score. The width also grows with the
  gap's centre frequency, which the mechanical window penalty below keeps in
  check.
- **Gap shortfalls** are one-sided quadratics that only bite below the minimum
  (`g_min_opt`, default 0.15; `g_min_mech_GHz`, default 1.6 GHz = 20 % of
  8 GHz). The mechanical one is `max(0, g − Δf_m)² / g`, so no gap costs `g`,
  the same shape as the ratio version had (`5 = 1/0.20`).
- **Ratio mode:** `g_min_mech_GHz: null` restores the old ratio term,
  `G_m − 5 · max(0, g_min_mech − G_m)²` (score version 3). Records carry
  `mechanical_gap_GHz` and `g_min_mech_GHz`.
- **Optical center penalty** is the rib cell's flat-top detuning penalty
  (`objective_rib.optical_terms`, score version 4), measured from
  `OPT_F_TARGET` = c / 1550 nm ≈ 193.4 THz. Its half-width is 2 THz since
  2026-12-02 (the rib uses 5 THz), and its height is 2000 (the rib uses 0.4):
  about 0 within ±1 THz (±8 nm), 1000 at ±2 THz (1534–1566 nm), and the full
  2000 beyond about ±3 THz (±25 nm). At that height it is effectively a hard
  window: a gap centred outside it scores about −2000 (still above the
  infeasible sentinel, −10000, since score version 6).
  It is flat outside the window, so it gives no pull toward 1550 nm for a gap
  far off. A tail for that (`4 · δ²`, version 3; then `cosh`) was tried and
  removed (score version 5 has none). Set the height and half-width with
  `lambda_optical_freq` and `optical_freq_tol_THz`; the old tail keys are
  rejected.
- **Which optical gap counts** (score version 2, since 2026-12-02): the
  fundamental gap at the zone edge, *wherever it is centred*, in both engines
  and in the characterization. Version 1 used `9 · δ²` and dropped a gap
  centred more than ±30 % from 1550 nm, recording it as "no gap". Records carry
  `score_version` (missing = 1; 2 = flat top, 3 = flat top + `δ²` tail,
  5 = flat top only, GHz mechanical gap and window, 6 = as 5 with the
  sentinels below every real score and real scores floored at −9000),
  `lambda_optical_freq`, `optical_freq_tol_THz` and `pen_detune_o`.
- **No gap** gets the shortfall penalty in full and no detuning penalty
  (its centre is taken as 1550 nm, as in the rib loop).
- **Light-cone penalty** discourages an optical gap sitting *above* the
  zone-edge light line `c/(2a)` (not a true guided-mode gap). Weight is large
  (2000) because it's quadratic in a small fractional excess. Applies whenever
  the optical gap is required.
- **Mechanical window penalty** (on since 2026-12-02, the rib's form): when
  there is a mechanical gap, 2000 × the squared fractional distance of its
  centre outside 5–10 GHz (`MECH_F_MIN` / `MECH_F_MAX`). 10.5 GHz costs 5,
  11 GHz 20, 4.5 GHz 20, so the window is close to a hard limit. There is no
  penalty without a gap. `lambda_mech_window` sets the weight; 0 turns it off.
  There is still no pull toward 8 GHz inside the window.
- **Optical-only mode** (`require_mech: false`) drops `G_m` and its penalty and
  instead adds thinness + narrowness rewards (`0.2 · (500 nm − t)/350 nm` and
  `0.2 · (900 nm − w)/600 nm`, favoring smaller `t`/`w`). Mechanical data is
  still computed and recorded, just not optimized for.
- Non-finite gaps return the sentinel `FAILED_SCORE` (−9500; −5 before
  score version 6). Real scores are floored at `REAL_SCORE_FLOOR` (−9000),
  since the light-cone and above-10 GHz window terms have no upper limit.

Constants live at the top of the file and have been hand-tuned (dated comments).
**Scores are not comparable to `run_loop.py`**, which uses a different scoring
function (`min`-based, weights from `targets.yaml`, no light-cone term).

---

## Config reference (`configs/run_opt_comsol.yaml`)

| Key | Default | Meaning |
|---|---|---|
| `n_init` | `6` | Random/Halton startup trials before TPE engages (subset of `n_iter`). |
| `n_iter` | `14` | **Total** iterations, including the init trials. |
| `fixed_t` | `null` | Hold the thickness at this value [m] and search `a, w, hx, hy` only. `null` = search `t` too. |
| `n_k` | `7` | k-points for the optical zone-edge sweep and the mechanical sweep. |
| `n_bands_mech` | `8` | Mechanical bands per k-point. |
| `n_bands_opt` | `6` | Optical bands per k-point (COMSOL optics). |
| `xsect` | *(unset = wedge)* | `rect` (omc_unitcell.mph, thickness-even optical modes) or `wedge` (omc_unitcell_iso.mph, all modes, plus the blind-hole feasibility rule when given explicitly). |
| `elastic` | `cubic` | Elasticity of the mechanical sweep. `cubic`: the tensor C11/C12/C44 + density of `configs/materials.yaml`, written into the loaded template before every candidate (`comsol_client.set_elasticity`); the template's isotropic material is overridden. `iso`: the template's own E = 1050 GPa, nu = 0.1 (the physics and record ids of every run before 2026-12-18). Same key, rules and id tag as `run_one.py` / `run_loop.py`. |
| `rxtal_deg` | `0` | Crystal rotation about the thickness axis x for `elastic: cubic`: `0` = beam (z) along <100>, `45` = <110>. Other angles, and 45 with `iso`, are refused before COMSOL starts. |
| `optical` | `comsol` | Optics engine: `comsol` or `tidy3d`. |
| `tidy3d` | *(section)* | Tidy3D options, read only when `optical: tidy3d`. |
| `study_mech` | `mech sym` | COMSOL study for the mechanical sweep. |
| `study_opt` | `opt TE` | COMSOL study for the optical sweep; with Tidy3D, the polarization (`opt TE` / `opt TM`). |
| `compute_fy` | `true` | Per-mode `fy` field evaluation. `false` saves ~30–50% COMSOL time when `mech sym` BCs already isolate breathing modes. |
| `out_fig` | `results/figures/opt_progress_iso.png` | Progress figure (4-panel). |
| `out_json` | `results/opt_results_t5d_iso.json` | Results JSON (resume source of truth; band arrays stripped). |
| `progress_file` | `results/progress_iso.txt` | Human-readable status snapshot; `tail -f` it. |
| `explore_every` | `0` | Force a random exploration sample every N iterations (0 = off). |
| `resume` | `false` | **Legacy no-op** — prior results always load if `out_json` exists. |
| `fresh_start` | `false` | Discard prior results (backs up the old JSON to `.bak` first). |
| `skip_characterization` | `false` | Skip the end-of-run characterization subprocess. |
| `require_mech` | `true` | Include the mechanical gap in the score. `false` enables the thinness/narrowness rewards. |
| `require_opt` | `true` | Symmetric to `require_mech`, for the optical gap. |
| `g_min_opt` | `0.15` | Minimum optical gap for scoring. |
| `g_min_mech` | `0.20` | Minimum mechanical gap ratio for scoring. Used only when `g_min_mech_GHz` is null. |
| `g_min_mech_GHz` | `1.6` | Minimum mechanical gap **width** in GHz; the score uses the width (1 per GHz). An explicit `null` = the ratio `G_m` instead. |
| `lambda_optical_freq` | `2000.0` | Height of the flat-top optical detuning penalty (the rib uses 0.4); at 2000 a hard ±25 nm window. `null` = default. |
| `optical_freq_tol_THz` | `2.0` | Half-width of its flat top around 1550 nm, in THz (2 THz ≈ ±16 nm). `null` = default. |
| `lambda_mech_window` | `2000.0` | Weight of the mechanical window penalty (gap centre outside 5–10 GHz). `0` = off. `null` = default. |

---

## Outputs

| Data | Default path | Set by | When | Notes |
|---|---|---|---|---|
| Results JSON (resume source of truth) | `results/opt_results_t5d_iso.json` | `out_json` | every iteration | `_`-prefixed band arrays **stripped**. |
| SQLite DB (full record incl. band arrays) | `results/runs.sqlite3` | `OMC_DB_PATH` env var | every iteration | `record` column holds the full dict. |
| JSONL fallback | `results/runs.jsonl` | (DB stem) | on SQLite lock error | safety net for network/FUSE mounts. |
| Progress figure | `results/figures/opt_progress_iso.png` | `out_fig` | every iteration | score history + Pareto + gap-vs-geometry. |
| Progress text | `results/progress_iso.txt` | `progress_file` | every iteration | `tail -f` friendly dashboard. |
| JSON backup | `<out_json>.bak` | `fresh_start` | once, at start | only with `fresh_start: true`. |
| Tidy3D cell folders | `results/tidy3d/hole/<record id>/` | `tidy3d.results_dir` | per Tidy3D cell | plan, bands, evaluation, `.hdf5` (see `keep_hdf5`). |
| Tidy3D credit ledger | `results/tidy3d/credit_ledger.jsonl` | `tidy3d.results_dir` | per started batch | estimated credits of every cloud run. |
| Characterization log / figure / cache | `<out_fig dir>/{char_log.txt, best_characterization.png, best_char_data.npz}` | `out_fig` | once, at end | produced by the `characterize_best.py` subprocess. |
| Mode field exports + manifest | `results/mode_exports/*.txt` | — | once, at end | raw COMSOL field profiles. |

> **Note:** the JSON and the SQLite record are *not* identical — the raw
> band-structure arrays (`_k_m`, `_freqs_m`, `_fy_arr`, `_k_o`, `_freqs_o`)
> survive only in the SQLite `record` column, never in the JSON.

To write to another database, set the environment variable for the run:

```bash
OMC_DB_PATH=results/runs_mycampaign.sqlite3 python scripts/run_opt_comsol.py --config configs/my_campaign.yaml
```

A brand-new filename just starts a fresh DB; the `candidates` table is
auto-created.

---

## Monitoring a run

```bash
# Live text dashboard (updates each iteration):
tail -f results/progress_iso.txt

# Rich polling dashboard in a second terminal (point it at the same JSON):
python scripts/watch_progress.py --file results/opt_results_t5d_iso.json --n-iter 30

# Regenerate the progress figure without touching the running job:
python scripts/replot.py           # defaults to the _iso files
```

---

## Companion scripts

- **`characterize_best.py`** — launched automatically at end of run (unless
  `skip_characterization`) in a fresh subprocess for a clean COMSOL state;
  produces the best-geometry figure, cache, and mode exports. The loop passes
  its `--elastic` / `--rxtal-deg`, so the best record OF THAT elastic model is
  characterized, and its mechanics are re-solved with that model.

**Elasticity and old results.** Records carry `elastic_model` and
`rxtal_deg`; records without them were solved with the isotropic template.
A cubic record's id includes the elastic tag (`objective.hole_elastic_tag`,
the same string as the `cand_*` ids of `run_one.py`), an `iso` record keeps
the old id. Only prior records of the run's elastic model seed TPE (the
count of the others is printed), and the "overall best" and the
characterization use them only, so an existing `out_json` can be resumed
with `elastic: cubic`: its isotropic records stay in the file but do not
steer the search. Tidy3D results folders are keyed by the optics-only id,
so a cubic run reuses the optics already downloaded for the same cell.
- **`watch_progress.py`** — standalone polling dashboard over the results JSON.
- **`replot.py`** — regenerates the progress figure from the JSON.
- **`plot_tidy3d_bands.py`** — band plot of a Tidy3D cell from its folder.
- **`rescore_results.py`** — re-scores stored records with the current
  `score_result`.
- **`migrate_t_bounds.py`** — legacy one-time re-mapping of stored `u[4]`
  (thickness) after changing `t_max`; its scoring is out of date.

---

## Relationship to `run_loop.py`

| | `run_loop.py` | `run_opt_comsol.py` |
|---|---|---|
| Size / role | small modular loop | ~2800-line COMSOL production driver |
| Objective | `src/objective.py` (`min`-based, `targets.yaml`) | inline `score_result` (sum-based + light-cone + geometry rewards) |
| Optimizer | `src/optimizer.py` ask/tell | inline Optuna TPE / Halton, warm-start from JSON |
| Solver access | via `optical_*`/`acoustic_comsol` backends | drives COMSOL directly via `comsol_client`; Tidy3D optics via `optical_tidy3d` |
| Persistence | `database.py` only | JSON (source of truth) **+** SQLite dual-write + figures + progress + characterization |
| `n_init` meaning | added to total (`n_init + n_iter`) | subset of total (`n_iter`) |

Because the scoring functions and weight sources differ, **a numeric score
means different things under each script** — don't compare across them.

---

## Gotchas

- **Study names must match the template.** `study_mech` / `study_opt` must
  exist in the template, or the script exits before the first solve.
- **Bounds changes shift `u`.** The warm start recomputes `u` from physical
  params, so resuming is safe, but a stored `u` means a different cell after
  `configs/bounds.yaml` changes. The thinness/narrowness reward uses hardcoded
  `T_*_BOUND` / `W_*_BOUND` constants, not the YAML. With `fixed_t` the
  thinness reward is a constant offset, so optical-only scores are not
  comparable with runs where `t` varied.
- **Halton fallback (no Optuna)** samples `a, w, hx, hy` only and has always
  held `t` at mid-range (`u[4] = 0.5`), or at `fixed_t` when set.
- **Engines differ.** COMSOL and Tidy3D gaps of the same cell are not equal
  (wedge: an FDTD run only sees the modes its dipoles excite). Confirm Tidy3D
  finalists in COMSOL — the end-of-run characterization does this for the best.
- **Three separate scoring definitions** exist in the repo
  (`run_opt_comsol.py`, `src/objective.py`, `migrate_t_bounds.py`), each with
  its own constants. Keep this in mind when rescoring old records.
- **Score-version-1 records are re-scored as stored.** On resume, the warm
  start re-scores old records with the flat-top penalty, but their optical gap
  was chosen with the ±30 % window: a cell whose gap fell outside it is still
  stored as "no gap". The loop prints how many such seeds it used. For a clean
  campaign, start new output files. Tidy3D cells already solved are re-scored
  for free from their saved analysis (`reuse_results`), so re-running them
  costs no credits.
- **Text files are UTF-8.** The progress file, `char_log.txt`, JSON and the
  YAML config are opened with `encoding="utf-8"`, and the characterization
  subprocess runs with `PYTHONIOENCODING=utf-8`, because the dashboard glyphs
  (`█ ░ → ≥`) crash the Windows default code page (cp1252). Open these files
  as UTF-8 in other tools too.
