# Proposal: single evaluations and Bayesian optimization of the `rib2` unit cell

Date: 2026-12-03. Status: IMPLEMENTED on In_dev (2026-12-03), with the
decisions below. The rest of this document is the proposal as written
before them; where it disagrees with this list, this list holds.

Implementation decisions (user, 2026-12-03):

1. Thickness `t` fixed, 250 nm by default (`bounds.yaml rib2.fixed.t`),
   overridable per run with `rib2: {fixed_t: <m>}` in both YAMLs. It is in
   `params` and in the id, so runs at different thickness never collide; the
   loop's warm start and characterization use records of the same t only.
2. Minimum feature size 40 nm (`bounds.yaml rib2.fabrication`).
3. COMPLETE mechanical gap (`mech sym` + `mech antisym`) in both YAMLs.
4. Scores: infeasible / unfabricable -10000, failed (and `no_solver`) -9500,
   real scores floored at -9000. Rib scores, sentinels and ids unchanged.
5. CUBIC diamond (`materials.yaml` C11 / C12 / C44, density) written into the
   loaded template before every solve (`comsol_client.set_cubic_elasticity`),
   so the result does not depend on the saved `.mph`; recorded as
   `elastic_model` and in the id. The `.m` got the same block, so a re-saved
   template has it too. rxtal 0 or 45 deg works.
6. Mechanics only (`optical: none`; any other backend is an error). Score
   rib2-v1 (`objective_rib.rib2_score`, weights in `targets.yaml scoring_rib2`):
   `S = df - max(0, g_min - df)^2/g_min - lmw*(window excess)^2`,
   `df = G_m*f_m` in GHz, window 5-10 GHz (only when a gap exists), as the
   mechanical term of hole score v6. This replaces section 3.3.
7. `.m`: function renamed `omc_mechanical_livelink_rib2`, model path made
   relative (`fileparts(mfilename('fullpath'))`), cubic block appended.

New files that come with this proposal:

- `configs/run_one_rib2.yaml`: one evaluation with `scripts/run_one.py`
- `configs/run_opt_comsol_rib2.yaml`: the optimization loop, started with
  `scripts/run_opt_comsol.py`

Sources read: `comsol/omc_mechanical_livelink_rib2.m` (923 lines, a COMSOL
6.3 model-history export) and `comsol/omc_unitcell_rib2.mph`. The `.mph` was
inspected with Python `zipfile` (files `smodel.json` and `dmodel.xml`), not in
COMSOL. Also read: the existing rib and hole templates, scripts and modules
listed in section 2.

---

## 0. Summary

**What rib2 is.** A nanobeam of full width `w`, thickness `t` and period `a`.
Each side wall (y = +w/2 and y = -w/2) has one half-elliptical notch per
period, centred on the wall at z = 0. The notch has semi-axis `hx` along the
beam and `hy` across it, so it is `hy` deep and `2*hx` long at the wall. What
is left is a solid core `w - 2*hy` wide, carrying teeth that are `a - 2*hx`
wide at their tips. You can read it as the hole cell with its hole moved onto
the side walls, or as a rib cell whose gaps between ribs are elliptical arcs.

- The template uses the same parameter names as the hole cell: `a, w, t, hx,
  hy, kF`. The meaning differs: `hy` is a notch depth measured from the wall,
  not a hole semi-axis measured from the beam axis.
- The model is the y >= 0 half.
- Physics is Solid Mechanics only, with Floquet periodicity on z = +-a/2.
  There are two studies, `mech sym` (y-even) and `mech antisym` (y-odd), with
  12 eigenfrequencies each around 8 GHz.
- Diamond is isotropic (E = 1050 GPa, nu = 0.1), as in the hole templates.
- The template has **no optical study**: the EWFD physics was removed.

**Recommendation.**

- Add a new cell type `"rib2"` with its own dataclass, its own bounds section,
  its own database file and ids that cannot collide with other cell types. Do
  not make it a variant of `rib` or `hole` selected by a template key.
- Implement it by making the **rib path** cell-type generic:
  `objective_rib.evaluate_rib_candidate` plus `scripts/run_opt_comsol_rib.py`.
- `scripts/run_opt_comsol.py` (the change you asked for) then needs only a
  one-line dispatch change. `scripts/run_one.py` needs about three lines.
- First campaign: mechanics only (`optical: none`), because no optical engine
  can model rib2 today. Score the y-even gap with the rib score formula, but
  rank the sentinel scores below every real score, as hole score version 6
  does.

---

## 1. The rib2 geometry

### 1.1 Provenance

`omc_mechanical_livelink_rib2.m` is **not** a driver like
`omc_mechanical_livelink_rib.m`, and it is not a parametric builder like
`build_omc_unitcell_rib.m`. It is the raw COMSOL history of a GUI session
(`function out = model`, "Model exported on Dec 3 2026, 18:26"). In order, it:

1. Builds the hole template `omc_unitcell.mph`: lines 1-580, label
   `omc_unitcell.mph`, material, EWFD, studies std1 to std4.
2. Solves the EWFD study three times: lines 642-806.
3. Edits the geometry into the notched half beam: lines 814-908.
4. Deletes EWFD and the optical studies: lines 910-915.
5. Meshes, and labels the model `omc_unitcell_rib2.mph`: lines 917-921.

The saved `.mph` (18:22) matches the end state of the `.m` (18:26) in
everything below, with one exception: the Symmetry and Antisymmetry
selections. The `.m` sets them to boundaries [7 10] (lines 582-584), but the
`.mph` stores boundary 7 only. COMSOL re-tracked the entities when the
geometry changed (see 5.3).

Neither file is in git: `*.mph` is gitignored, and the `.m` is untracked.

### 1.2 Parameters (global, from `smodel.json` of the `.mph`)

| name | template value | meaning in rib2 | design variable? |
|---|---|---|---|
| `a`  | 500 nm | period along z (beam axis) | yes |
| `w`  | 700 nm | full outer width along y, tooth tip to tooth tip; the half model draws y = 0..w/2 | yes |
| `t`  | 220 nm | slab thickness along x (same meaning as in the hole cell) | fixed (proposed 250 nm, see 4.2) |
| `hx` | 150 nm | notch semi-axis along z; notch opening at the wall = 2*hx | yes |
| `hy` | 250 nm | notch semi-axis along y = **notch depth** from each wall | yes |
| `kF` | pi/a (saved) | Floquet wavevector along z, set by the driver at every k | no (sweep) |

The descriptions inside the template still say "hole semi-axis" for `hx` and
`hy` (left over from the hole template).

There is no `n_diamond`, `rxt`, `C11/C12/C44` or `air_*` parameter.

### 1.3 Geometry construction (final sequence in `dmodel.xml`)

| feature | settings (template values) |
|---|---|
| `blk1` Block | size (t, w/2, a), centred at (0, w/4, 0): x in [-t/2, t/2], **y in [0, w/2]**, z in [-a/2, a/2] |
| `cyl1` Cylinder | axis x, r = hx, h = t, base at x = -t/2 |
| `sca1` Scale | anisotropic (1, hy/hx, 1) about the origin, giving an ellipse with semi-axes hy (y) and hx (z) |
| `mov1` Move | displacement y = w/2: the ellipse is **centred on the wall** y = w/2 |
| `dif1` Difference | blk1 minus mov1: the half beam with a half-ellipse notch |
| `blk2` Block | air box (5t, 3w, a) centred at (0, 1.5w, 0): the y >= 0 half |
| `fin` | Form Union. Saved topology: 2 domains, 16 faces, 35 edges, 22 points |

Top view of one period (y >= 0 half; the model mirrors at y = 0):

```
 y = w/2   ------+                         +------   <- tooth tips, width a - 2*hx
                  \                       /
                   \      notch (air)    /           notch depth hy
                    '-.               .-'
 y = w/2 - hy           '--.......--'                <- notch bottom (z = 0)
                         solid core
 y = 0     ===========================================  <- sym1 / as1 (y mirror)
         z = -a/2    -hx       0       +hx     z = +a/2
```

The cross-section is rectangular (vertical walls, no wedge). The cutter is
exactly `t` long, so the notch goes through the slab.

Derived quantities (proposed for `geometry.py`):

| quantity | formula | template |
|---|---|---|
| core width | `w - 2*hy` | 200 nm |
| tooth width at the tips | `a - 2*hx` | 200 nm |
| notch opening at the wall | `2*hx` | 300 nm |
| radius of curvature at the notch bottom | `hx^2/hy` | 90 nm |

Corner rule: the ellipse meets the flat wall at 90 degrees, at (z = +-hx,
y = w/2), so the tooth corners are sharp in the model.

Validity: the topology stays the same as long as `2*hy < w` (the notches do
not cut through the core) and `2*hx < a` (the notch does not reach the
periodic faces z = +-a/2). Outside that range the face numbering changes, and
the hard-coded selections in 1.4 no longer point at the right faces.

### 1.4 Physics, material, boundary conditions, studies

- **Material** `mat1` "Diamond (100)": isotropic, E = 105e10 Pa (1050 GPa),
  nu = 0.1, rho = 3515 kg/m^3, relpermittivity 5.693 (n = 2.386, unused).
  This is the same material as `omc_unitcell.mph` and `omc_unitcell_iso.mph`.
  It differs from `omc_unitcell_rib.mph`, which is cubic (C11/C12/C44 from
  `configs/materials.yaml`) and rotatable by `rxt`.
- **Air** `mat2` "Perfect vacuum" (density 0) on domain 1, the air box.
  Solid Mechanics is active on domain 2 (diamond) only, so the air is meshed
  but carries no degrees of freedom. It is a leftover of the EWFD model.
- **Solid Mechanics** `solid`: linear elastic, quadratic serendipity. The
  boundary conditions use **explicit entity numbers**, with no named or box
  selections:
  - `pc1` Floquet periodicity, k = (0, 0, kF), on faces {8, 9} (z = +-a/2 of
    the diamond)
  - `sym1` Symmetry on face {7} (y = 0 of the diamond)
  - `as1` Antisymmetry on face {7}
  - `intop1` integration over domain 2 (created with `axisym = true`, which
    does nothing in 3D)
- **Studies**, both Eigenfrequency, ARPACK, 12 eigenvalues closest to the
  shift 8 GHz, `geometricNonlinearity` false:
  - `std1` label **`mech sym`**: `solid/as1` disabled, so `sym1` is active.
    Zero normal displacement on y = 0 gives **y-even** modes (u_y odd in y,
    u_x and u_z even). The breathing family is in this sector.
  - `std3` label **`mech antisym`**: `solid/sym1` disabled, so `as1` is
    active. This gives **y-odd** modes.
  - There are no solver sequences or datasets. MPh creates
    `"mech sym//Solution 1"` and the others on the first solve, as with
    `omc_unitcell.mph`.
- **No optical study.** `ewfd`, `std2` (`opt TE`) and `std4` (`opt TM`) were
  removed (lines 910-915).
- **Mesh:** physics-controlled, **Extra fine**, with an Identical Mesh `id1`
  copying face 8 onto face 9. The hole and rib templates use **Normal**.
- There is **no thickness (x) mirror** condition: the full thickness is
  modelled. For the rectangular slab, `mech sym` therefore holds both the
  x-even (in-plane, breathing-like) and the x-odd (flexural) y-even modes.

### 1.5 Comparison with the existing cells

| | hole (`omc_unitcell.mph`) | rib (`omc_unitcell_rib.mph`) | **rib2** (`omc_unitcell_rib2.mph`) |
|---|---|---|---|
| built by | GUI (no builder in repo) | `build_omc_unitcell_rib.m` (parametric builder) | GUI history export `omc_mechanical_livelink_rib2.m` |
| shape | elliptical hole centred on the beam axis | spine `s` + one rectangular rib `t` per cell, fillets `r1`, `r2` | spine `w - 2*hy` + teeth `a - 2*hx`, separated by elliptical notches |
| parameters | a, w, t (thickness), hx, hy | a, w, t (**rib width**), s, th (thickness), r1, r2 (+ rxt, n_diamond, C11..C44, air_*) | a, w, t (thickness), hx, hy |
| `hy` means | hole semi-axis from y = 0 | n/a | notch depth from the wall y = w/2 |
| half model | yes (y >= 0, sym1/as1) | yes | yes |
| material | isotropic 1050 GPa / 0.1 | **cubic** (materials.yaml), rotatable `rxt` | isotropic 1050 GPa / 0.1 |
| selections | explicit numbers | **parametric box selections** | explicit numbers |
| mech eigs / study | 12 | 20 | 12 |
| mesh | Normal | Normal | **Extra fine** |
| optics | opt TE / opt TM (EWFD, air box) | opt TE / opt TM (EWFD, air half-disk) | **none** |
| cross-sections | rect + wedge (`_iso`) | rect + wedge | rect only |

---

## 2. How the pipeline handles cell types today

| file | what it does for cell types | rib2 impact |
|---|---|---|
| `src/geometry.py` | `CELLTYPES = ("hole", "rib")`. `Geometry` (hole) and `RibGeometry` each have a class attribute `celltype`. `rib_search_vars` reads `bounds["rib"]` (variables/fixed, in `RIB_PARAMS` order). `u_to_geometry` / `phys_to_u` / `n_dim` dispatch on `celltype`. `check_feasibility` sends rib to `_check_rib_feasibility` (can the template build it?). `check_fabricability` applies rib rules from `rib.fabrication` and lets hole pass. | needs a rib2 dataclass, mapping, rules |
| `configs/bounds.yaml` | `variables` + `feasibility` (hole); `rib:` with `variables`, `fixed`, `fabrication`. | add a `rib2:` section |
| `src/objective.py` | `evaluate_candidate(..., celltype, rib_options)` hands `"rib"` to `objective_rib.evaluate_rib_candidate`. The hole path is inline. The hole id is `_hash_u(u, backends + physics tag)`. | dispatch `"rib2"` the same way |
| `src/objective_rib.py` | Gates: `infeasible` / `unfabricable`. Mechanics: `mech sym` / `mech antisym` through `acoustic_comsol.run_mechanical_comsol`, `interval_gap` per sector + `complete`. Optics: `none` / `comsol` / `tidy3d`. Score version 4 (`rib_score`, weights `scoring_rib`). Id `_rib_id(u, settings)` with the literal `"rib"` in the key. Sentinels -10 / -5 / -2. | the right base; needs to be cell-type generic |
| `src/acoustic_comsol.py` | Loads any template, `set_geometry` (refuses names that are missing from the template), `set_crystal_rotation` (0 is fine on a template without `rxt`), sweeps kF, `model.solve(study)`, slices `[:n_bands]`. | works on rib2 as is |
| `src/comsol_client.py` | `TEMPLATES[(celltype, xsect)]`, `BUILD`, `THICKNESS_PARAM`, `LEGACY_XSECT`; template checks by reading the `.mph` zip (`_template_mentions`). `set_geometry` only checks that the names **exist**. | **a hole geometry sent to the rib2 template would pass silently** (same names) |
| `src/optical_tidy3d.py` + `diamond_bandStructure_sim.py` | `band_params_kwargs` maps rib to `rib_block` and hole to `holey`; `K_DEFAULTS` per cell type; `prune_hdf5` accepts `<results>/<celltype in K_DEFAULTS>/<id>`. The module also has `rib_cos6` (a polygon outline). | **no rib2 builder**; one new polygon geometry is needed |
| `src/database.py` | `db_path("hole")` = `runs.sqlite3`, `db_path("rib")` = `runs_rib.sqlite3` (env `OMC_DB_PATH_RIB`); same 13-column schema, the full record in `record`. | add `runs_rib2.sqlite3` |
| `scripts/run_one.py` | `celltype = cfg.get("celltype", "hole")`; options from `cfg["rib"]`; u-length check `n_dim(celltype)`; `save_result(rec, db_path(celltype))`; band/gap files through `run_outputs` (rib records carry `_k_m` / `_freqs_m` themselves). | small changes |
| `scripts/run_opt_comsol_rib.py` | Rib loop: ask, then `evaluate_rib_candidate`, then save to the rib DB + `out_json`, then tell. Warm start filtered by score version, weights and rxtal. Rib drawing, COMSOL characterization in a subprocess. **Supports `optical: none`.** | the right base |
| `scripts/run_opt_comsol.py` | Hole loop, about 3000 lines, self-contained: its own `evaluate()`, `score_result` (version 6), `breathing_gap` (fy), `_make_id(params)`, Halton/Optuna, hole drawings, `characterize_best.py`. It dispatches `celltype: rib` to `main_rib`. | see 3.2 |

---

## 3. Design decisions

### 3.1 New cell type `"rib2"` (recommended) or a variant selected by a template key

**Option A: variant of `hole`, selected by a template key.** The parameter
names match, so this looks like a config-only change. It is unsafe:

- Ids collide. The hole loop's `_make_id(params)` hashes only the physical
  parameters. A rib2 record with the same `a, w, t, hx, hy` as a hole record
  would get the **same id**, and `INSERT OR REPLACE` would overwrite the hole
  record. That breaks the "never lose a simulation" rule.
- `set_geometry` cannot catch a hole geometry sent to the rib2 template.
- The feasibility rules differ. The hole rule is `w - hy >= 2*mf`,
  `a - hx >= mf`; rib2 needs `w - 2*hy`, `a - 2*hx`. The bounds also differ
  (`hy` up to 600 nm makes no sense as a notch depth).
- Drawings, Tidy3D mapping and optics studies are all hole-specific.

**Option B: variant of `rib`, selected by a template key.** `RibGeometry` has
`s, th, r1, r2` and `t` means the rib width. None of this fits rib2, so every
function would branch on the template anyway.

**Option C: new cell type `"rib2"` (recommended).**

- Its own `Rib2Geometry` (fields `a, w, t, hx, hy`, `celltype = "rib2"`), so
  `getattr(g, "celltype")` dispatch works everywhere.
- Its own `bounds.yaml` section, DB file and id prefix.
- It reuses the rib *code path* by making that path cell-type generic. The
  rib path is already the generic-shaped one: a gate, then optics, then
  mechanics with sectors, then a score.

### 3.2 Which loop: what you asked for, and what I recommend

You asked for changes to `run_one.py` and `run_opt_comsol.py`.

- **`run_one.py`** goes through `objective.evaluate_candidate`, so it gets
  rib2 as soon as the objective does. It needs about three lines (4.9).
- **`run_opt_comsol.py`** is the documented entry point for *every* loop. It
  already hands `celltype: rib` to `run_opt_comsol_rib.main_rib`. I recommend
  the same for rib2: a one-line change in `run_opt_comsol.py` (4.11), with
  the actual loop being `run_opt_comsol_rib.py` made cell-type generic (4.10).
  You keep starting runs with
  `python scripts/run_opt_comsol.py --config configs/run_opt_comsol_rib2.yaml`.

Why `run_opt_comsol_rib.py` is the better base than the hole loop body:

1. **One evaluation code path.** The rib loop calls the same
   `evaluate_rib_candidate` as `run_one.py`. A single evaluation and a loop
   iteration give the same record, id and score. The hole loop has its own
   `evaluate()` / `score_result`, which differ from
   `objective.evaluate_candidate`: hole `run_one` scores the sym-sector
   `gap_near_frequency` with `targets.yaml: scoring`, while the loop uses the
   fy breathing gap with score v6. That split is exactly what rib2 should not
   repeat.
2. **Mechanics-only runs.** The rib loop supports `optical: none`. The hole
   loop refuses any engine other than comsol/tidy3d, and it always checks that
   `study_opt` exists in the template. rib2 has no `opt TE` study, so the hole
   loop would exit with `[FAIL] study 'opt TE' not in template`.
3. **Storage safety.** The hole loop calls `save_result(rec)` with no path (3
   call sites), so records go to the hole DB `runs.sqlite3`. Its ids hash the
   params only (see 3.1, collision). The rib path already uses
   `db_path(celltype)` and puts the cell type in the id.
4. **Gates and sectors.** The rib path already has the fabricability gate,
   both y-parity sectors, `interval_gap` with the trusted window, and the
   rxtal plumbing.
5. **Risk.** The hole loop is in active use, with uncommitted work in the
   tree. Ten or more edits inside it would risk the hole campaign.

What it would take to put rib2 into the **hole loop body** instead (described
because you asked; not recommended):

- (a) `main()`: dispatch on cell type; allow `optical: none`; skip the
  `study_opt` check; use `template_path("rib2")`.
- (b) `evaluate()`: put the cell type in `_make_id`; call `set_geometry`
  instead of the raw `model.parameter` loop. `score_result` returns
  `FAILED_SCORE` for a non-finite `G_o`, so a mechanics-only run needs
  `require_opt: false` and `G_o = 0`.
- (c) `save_result(rec, db_path(celltype))` at all 3 call sites.
- (d) `u_to_geometry` / `check_feasibility` / `phys_to_u` with the cell type.
  `make_optimizer` checks `len(u) != 5`, and `fixed_t` reads
  `bounds["variables"]["t"]` (the hole bounds).
- (e) `_draw_geometry` / `_draw_cross_section` draw a centred hole.
- (f) `T_MIN_BOUND` ... `W_MAX_BOUND` (thinness/narrowness reward) are hole
  bounds.
- (g) `characterize_best.py` is hole-only and needs optical studies.

The one hole-loop feature that would really help rib2 is the fy breathing
classification (`_fy_from_nodes`, `breathing_gap`). I propose porting it to
the generic path as an option later (phase 2, P5).

### 3.3 Scoring: rib version 4 or hole version 6

| | rib score v4 (`objective_rib.rib_score`, `targets.yaml: scoring_rib`) | hole score v6 (`run_opt_comsol.score_result`, config keys) |
|---|---|---|
| optical term | `+G_o - 10*max(0, 0.2 - G_o)^2` | `+G_o - 20*max(0, g_min_opt - G_o)^2` (g_min_opt 0.1 in the config) |
| detuning | flat top, height **0.4**, half-width **5 THz** | flat top, height **2000**, half-width **2 THz** (a hard window) |
| light cone | 2000 * excess^2 | 2000 * excess^2 |
| mechanical term | ratio `+G_m - 10*max(0, 0.2 - G_m)^2` | **width in GHz** `+df_m - max(0, 1.6 - df_m)^2/1.6` |
| mechanical window | 5-10 GHz, 2000 * excess^2 | 5-10 GHz, 2000 * excess^2 |
| physics not solved (NaN) | left out of the score (mechanics-only works) | `FAILED_SCORE` unless `require_opt: false` |
| sentinels | infeasible **-10**, optical_failed -5, mech_failed -2 | infeasible **-10000**, failed -9500, real scores floored at -9000 |
| where it lives | `src/` (shared by `run_one` and the loop) | inside the script |

**Recommendation: the rib v4 formula with the v6 sentinel ordering.**

- The formula lives in `src/`, so `run_one` and the loop agree.
- It handles mechanics-only runs (NaN optics) cleanly.
- Its weights are recorded in `score_weights` and checked by the warm start.

**Issue with the rib sentinels (rib cell, not only rib2).** With the
mechanical window and light-cone weights at 2000, a real cell easily scores
below -10. For example, a mechanical gap centred at 12 GHz costs
2000 * 0.2^2 = 80. TPE then ranks *infeasible* cells above that real cell.
This is the same failure that hole v6 fixed ("v3 run: 95 of 98 cells
infeasible"). For rib2 the proposal is:

- infeasible / unfabricable: -10000
- optical_failed / mech_failed: -9500
- real scores: `max(-9000, score)`

As a new cell type, rib2 starts its own score-version counter (rib2 score
version 1 = the rib v4 formula + these sentinels). Changing the rib sentinels
too would change rib score semantics, so that is left as an open question.

Weights come from a new `targets.yaml: scoring_rib2` block. Missing keys fall
back to `scoring_rib`, then to `RIB_SCORING_DEFAULTS`. An optional
`scoring_rib2:` block in a run config overrides them for that run. The
weights are recorded per record, and warm starts use only matching weights.

If you prefer hole v6 (gap width in GHz, 2000/2 THz hard window): first move
`score_result` and its constants from the script into `src/` so that run_one
and the loop share them. That is about half a day more.

### 3.4 Mechanical gap

The template gives the two y-parity sectors. `CLAUDE.md` and `targets.yaml`
(`gap_mode: "symmetry"`, `symmetry_class: "B1g_breathing"`) accept a
symmetry-restricted gap of the even-even breathing family.

- **Recommended for the loop: `mech_gap_mode: sym`.** This is the y-even
  sector (`mech sym`), one solve per k, half the cost of `complete`. Without
  an x-mirror the sector also contains x-odd (flexural) y-even modes, so this
  gap is *stricter* than the even-even gap. Even-even is not available
  without a template change (an x = 0 mirror) or field classification.
- **For single evaluations and finalists: `complete`.** Both sectors are
  solved, and the record keeps `mech_gaps = {sym, antisym, complete}`.
- **Phase 2 (P5):** an optional x-parity / breathing classifier, as the hole
  loop's `_fy_from_nodes`: nodal sums of `real(u)^2`, `real(v)^2`,
  `real(w)^2`. A flexural mode has a large u_x fraction. It would give the
  even-even ("breathing") gap. Note that `acoustic_comsol._symmetry_descriptor`
  uses `intop1(solid.ux^2)`. In COMSOL, `ux` is du/dx, not the x
  displacement, so that helper is probably wrong. It is unused today
  (`classify=False`).
- **`n_bands_mech` = 12**, the template's `neigs`. `run_mechanical_comsol`
  slices `[:n_bands]` and never raises `neigs`. `interval_gap` only trusts the
  window that all k cover, so check the trusted window in the first run_one
  (step 7). If it is too narrow, the template's `neigs` (or an optional
  `neigs` setter in `acoustic_comsol`, a numerics change and not physics)
  must go up.

### 3.5 Optics: not possible today

| engine | rib2 today | what it takes |
|---|---|---|
| COMSOL | no EWFD in the template | MATLAB: add EWFD back with an air half-disk (as `build_omc_unitcell_rib.m`), `opt TE` (PEC at y = 0) / `opt TM` (PMC at y = 0), scattering boundary, `n_diamond`, box selections; then validate. About 1-2 days. |
| Tidy3D | no builder (`band_params_kwargs` raises for an unknown cell type) | one new polygon geometry `rib_notch` in `diamond_bandStructure_sim.py` (like `rib_cos6`, rect only), a mapping in `optical_tidy3d`, and a dry_run validation. About 1 day plus a small credit budget. See 4.12. |
| MPB / surrogate | hole only (the rib path refuses them) | MPB: two elliptical rods at y = +-w/2. Not installed on the Windows box; not proposed. |

So the first campaign is mechanics-only. The proposed YAMLs default to
`optical: none`. Their `tidy3d:` sections are safe: `allow_cloud: false`,
`mode: dry_run`.

### 3.6 Ids, database, outputs

- **Id.** For rib2 I propose a **parameter-based** id with a readable prefix:
  `"rib2_" + sha1([celltype, params in nm (3 decimals), settings...])[:12]`.
  - It is independent of the bounds, as the hole loop's `_make_id` is. The
    rib id is u-based: if the bounds change, the same u maps to another cell
    and `INSERT OR REPLACE` overwrites the old one. That is a latent rib
    issue; rib ids stay unchanged in this proposal.
  - The prefix `rib2_` cannot equal `cand_` (hole / rib objective) or `opt_`
    (hole loop).
  - The settings tuple is the rib one: backends, mech_gap_mode, n_k,
    n_bands_mech, study, n_k_opt, n_bands_opt, k-grid rel, physics tag,
    score version.
- **DB.** `results/runs_rib2.sqlite3` (env `OMC_DB_PATH_RIB2`), same
  13-column schema.
- **Files.** `out_json` / `out_fig` / `progress_file` / the characterization
  files all carry the `rib2` suffix. Tidy3D folders go to
  `results/tidy3d/rib2/<id>/`.

---

## 4. Concrete changes, file by file

The code blocks are proposals (sketches to review). Line numbers refer to the
working tree on 2026-12-03.

### 4.1 `src/geometry.py`

```python
CELLTYPES = ("hole", "rib", "rib2")

# rib2: half-elliptical notches centred ON the side walls y = +-w/2
# (comsol/omc_unitcell_rib2.mph). Same NAMES as the hole cell (t = thickness),
# but hy is the notch DEPTH from the wall, not a hole semi-axis from y = 0.
# Order of u for celltype "rib2" = this order restricted to rib2.variables;
# it mirrors VARS (a, w, hx, hy, t) so a searched t comes last, as for the hole.
RIB2_PARAMS: List[str] = ["a", "w", "hx", "hy", "t"]
CELL_PARAMS = {"rib": RIB_PARAMS, "rib2": RIB2_PARAMS}


@dataclass
class Rib2Geometry:
    """Elliptical edge-notch cell of comsol/omc_unitcell_rib2.mph (meters)."""
    a: float    # period along z [m]
    w: float    # full outer width along y (tooth tip to tooth tip) [m]
    t: float    # slab thickness along x [m] (as the hole cell)
    hx: float   # notch semi-axis along z; opening at the wall = 2*hx [m]
    hy: float   # notch semi-axis along y = notch depth from each wall [m]

    celltype = "rib2"   # class attribute, not a field (not in as_dict)

    def as_dict(self) -> Dict[str, float]:
        return asdict(self)

    def derived(self) -> Dict[str, float]:
        """Record-only quantities (meters): core, tooth, opening, tip radius."""
        return dict(core_width=self.w - 2 * self.hy,
                    tooth_width=self.a - 2 * self.hx,
                    notch_opening=2 * self.hx,
                    notch_tip_radius=(self.hx ** 2 / self.hy
                                      if self.hy > 0 else float("inf")))


CELL_CLASSES = {"rib": RibGeometry, "rib2": Rib2Geometry}
```

Generalize the rib helpers by cell type. The old names stay as thin wrappers,
so rib callers and tests do not change:

```python
def _cell_cfg(bounds, celltype):
    if celltype not in bounds:
        raise KeyError(f"bounds have no {celltype!r} section (configs/bounds.yaml)")
    return bounds[celltype]

def search_vars(celltype, bounds=None):          # body of rib_search_vars, with
    ...                                          # CELL_PARAMS[celltype] and
                                                 # _cell_cfg(bounds, celltype)
def rib_search_vars(bounds=None):                # unchanged API
    return search_vars("rib", bounds)

def n_dim(celltype="hole", bounds=None):
    if celltype == "hole":
        return len(VARS)
    if celltype in CELL_PARAMS:
        return len(search_vars(celltype, bounds))
    raise ValueError(...)

# _rib_phys_to_u / _u_to_rib_geometry -> _cell_phys_to_u / _u_to_cell_geometry
# (celltype argument, CELL_CLASSES[celltype](**phys)); phys_to_u and
# u_to_geometry send every celltype in CELL_PARAMS there.
```

Feasibility (can the template build it), run **before any solver**:

```python
def _check_rib2_feasibility(g: Rib2Geometry):
    """Template validity of omc_unitcell_rib2.mph; reasons 'GEOM_*: ...'.

    The template stores explicit face numbers (sym1/as1 = face 7, pc1 = faces
    8, 9); they are only right while the topology is that of the saved model,
    i.e. while the notches neither meet at y = 0 nor reach z = +-a/2.
    """
    nm = 1e9
    reasons = [f"GEOM_NONPOSITIVE: {k} = {v*nm:.1f} nm must be > 0"
               for k, v in g.as_dict().items() if not v > 0]
    if reasons:
        return False, reasons
    if 2.0 * g.hy >= g.w:
        reasons.append(f"GEOM_CORE_CUT: notch depth 2*hy {2*g.hy*nm:.0f} nm >= "
                       f"width w {g.w*nm:.0f} nm (the notches cut the beam)")
    if 2.0 * g.hx >= g.a:
        reasons.append(f"GEOM_NOTCHES_MERGE: notch opening 2*hx {2*g.hx*nm:.0f} nm "
                       f">= period a {g.a*nm:.0f} nm (the notch reaches z = +-a/2)")
    return (len(reasons) == 0), reasons
```

`check_feasibility`: `if celltype == "rib2": return _check_rib2_feasibility(g)`.
For `xsect != "rect"` it raises `ValueError("rib2: rect only")`: there is no
rib2 wedge template.

Fabricability, using thresholds from `bounds.yaml: rib2.fabrication` (null =
rule off; same failure dicts as rib, so `fab_failure_text` is reused):

```python
    if celltype == "rib2":
        fab = _cell_cfg(bounds, "rib2").get("fabrication") or {}
        d = g.derived()
        rules = [
            ("FAB_MIN_CORE",  "core width w - 2*hy",       d["core_width"],  "min_feature", "min"),
            ("FAB_MIN_TOOTH", "tooth width a - 2*hx",      d["tooth_width"], "min_feature", "min"),
            ("FAB_MIN_NOTCH_GAP", "notch opening 2*hx",    d["notch_opening"], "min_gap",  "min"),
            ("FAB_MIN_THICKNESS", "slab thickness t",      g.t,              "min_thickness", "min"),
            ("FAB_MIN_TIP_RADIUS", "notch-bottom radius hx^2/hy",
             d["notch_tip_radius"],                                       "min_tip_radius", "min"),
            ("FAB_ETCH_ASPECT", "etch aspect t/(2*hx)",    ratio(g.t, 2*g.hx), "max_etch_aspect", "max"),
            ("FAB_TOOTH_SLENDERNESS", "tooth hy/(a - 2*hx)",
             ratio(g.hy, d["tooth_width"]),                               "max_tooth_slenderness", "max"),
        ]
        # ... same loop as the rib rules
```

The top-view outline goes here (pure Python, no matplotlib), so the loop
drawing and the tests share it:

```python
def rib2_outline(g, n_periods=3, n_arc=48):
    """Closed top-view outline (z, y) [m] of n_periods rib2 cells, centred."""
    import math
    z0 = -n_periods * g.a / 2.0
    top = [(z0, g.w / 2)]
    for i in range(n_periods):
        zc = z0 + (i + 0.5) * g.a
        for j in range(n_arc + 1):                  # notch: -hx .. +hx
            th = math.pi * (1 - j / n_arc)
            top.append((zc + g.hx * math.cos(th), g.w / 2 - g.hy * math.sin(th)))
    top.append((-z0, g.w / 2))
    bottom = [(z, -y) for z, y in reversed(top)]
    return [p[0] for p in top + bottom], [p[1] for p in top + bottom]
```

### 4.2 `configs/bounds.yaml`: new `rib2:` section (back-compatible addition)

```yaml
# Rib2 cell (celltype: rib2) ---------------------------------------------------
# Elliptical edge notches, template comsol/omc_unitcell_rib2.mph
# (comsol/omc_mechanical_livelink_rib2.m). Names are the template's parameters:
#   a  : period along z            w  : full outer width (tooth tip to tip)
#   t  : slab THICKNESS (as hole)  hx : notch semi-axis along z (opening 2*hx)
#   hy : notch semi-axis along y = notch DEPTH from each side wall
# Searched order (u): a, w, hx, hy[, t]. Decimal points in exponents (0.05e-6).
rib2:
  variables:
    a:  { min: 0.30e-6, max: 0.75e-6 }   # period [m]
    w:  { min: 0.50e-6, max: 1.50e-6 }   # outer width [m]
    hx: { min: 0.04e-6, max: 0.30e-6 }   # notch semi-axis along z [m]
    hy: { min: 0.05e-6, max: 0.50e-6 }   # notch depth [m]
  fixed:
    t: 0.25e-6                            # slab thickness [m] (= rib.fixed.th)
  fabrication:
    min_feature: 0.05e-6        # core w - 2*hy and tooth a - 2*hx [m]
    min_gap: 0.05e-6            # notch opening 2*hx [m]
    min_thickness: 0.05e-6      # t [m]
    min_tip_radius: null        # hx^2/hy, notch-bottom radius [m]
    max_etch_aspect: null       # t / (2*hx)
    max_tooth_slenderness: null # hy / (a - 2*hx)
```

Why these ranges:

- **a 300-750 nm.**
  - The template's 500 nm is inside.
  - The lower end is the rib's `a.min`.
  - The upper end comes from the light line at X. A gap centred at
    1550 nm (193.4 THz) is guided only if it lies below c/(2a), which needs
    **a < 775 nm**. Larger `a` would only collect light-cone penalties.
- **w 500-1500 nm.**
  - The template's 700 nm is inside.
  - 500 nm is the hole cell's `w.min`.
  - 1500 nm allows teeth up to about 500 nm long on a core of at least
    500 nm. The rib's 3000 nm tip-to-tip width belongs to thin arms; rib2
    teeth are solid ellipse remainders.
- **hx 40-300 nm.** 40 nm gives an 80 nm opening (at least `min_gap`). Since
  `2*hx < a - min_feature`, 300 nm already needs a >= 650 nm.
- **hy 50-500 nm.** A notch shallower than 50 nm hardly perturbs the beam.
  500 nm needs w >= 1050 nm for a 50 nm core.
- **t fixed at 250 nm.** This is the rib campaign's `rib.fixed.th`, so rib
  and rib2 can be compared at the same film. To reproduce the template
  default, use 220 nm; to search t, move it to `variables` (5-D). See open
  question Q2.
- **Buildable and fabricable fraction of this box: about 62 %.** Monte Carlo,
  2e5 samples, `min_feature = min_gap = 50 nm`. The rib box is about 40 %.
  A wider box (a 300-750, w 400-1500, hx 40-350, hy 50-700) gives about 39 %.
- **min_feature 50 nm**, as `rib.fabrication` (sources cited there). The hole
  cell uses 40 nm (Q3).
- A ratio mapping (`hx` as a fraction of `(a - min_feature)/2`, and so on)
  would make 100 % of the box buildable. But `phys_to_u`, the warm start and
  the meaning of `variables` would then depend on `a` and `w`. Not proposed
  for now.

### 4.3 `configs/targets.yaml`: new `scoring_rib2:` block (addition)

```yaml
# Rib2 cell only (src/objective_rib.rib_score with the rib2 sentinels, rib2
# score version 1). Missing keys fall back to scoring_rib, then to the code
# defaults; a run config may override them with its own scoring_rib2 block.
scoring_rib2:
  lambda_optical_freq: 0.4
  optical_freq_tol_THz: 5.0
  lambda_light_cone: 2000.0
  mech_window_GHz: [5.0, 10.0]
  lambda_mech_window: 2000.0
```

### 4.4 `src/comsol_client.py`

```python
TEMPLATES[("rib2", "rect")] = "omc_unitcell_rib2.mph"      # no rib2 wedge template
LEGACY_XSECT["rib2"] = "rect"
BUILD[("rib2", "rect")] = ("MATLAB with LiveLink: model = omc_mechanical_livelink_rib2; "
                           "mphsave(model, 'omc_unitcell_rib2.mph') (a GUI-history "
                           "export; see docs/proposal_rib2_optimization.md 5.)")
THICKNESS_PARAM["rib2"] = "t"

# Which template is this? rib2 has the same parameter names as the hole
# templates, so set_geometry cannot tell them apart. Interim marker: the model
# label "omc_unitcell_rib2" (present in the rib2 .mph, absent from
# omc_unitcell.mph / _iso / _rib, checked 2026-12-03). After the MATLAB change
# M2 (parameter yh = w/2), use "yh" instead.
TEMPLATE_MARKERS = {"rib2": "omc_unitcell_rib2"}

def require_template_kind(path, celltype):
    marker = TEMPLATE_MARKERS.get(celltype)
    if marker and not _template_mentions(path, marker):
        raise RuntimeError(f"{path} is not a {celltype!r} template (no {marker!r} "
                           "in its model description); refusing to solve")
    return path
```

`_template_mentions` treats an unreadable `.mph` as "current", so this check
can never block a run because of an odd zip layout.

### 4.5 `src/database.py`

```python
_DB_RIB2 = os.environ.get(
    "OMC_DB_PATH_RIB2",
    os.path.join(os.path.dirname(__file__), "..", "results", "runs_rib2.sqlite3"))

def db_path(celltype="hole"):
    ...
    if celltype == "rib2":
        return _DB_RIB2
```

The schema is unchanged.

### 4.6 `src/objective.py`

```python
    if celltype in ("rib", "rib2"):
        from objective_rib import evaluate_rib_candidate
        return evaluate_rib_candidate(
            u, celltype=celltype, bounds=bounds, targets=targets, ...,
            **(rib_options or {}))
```

The keyword stays `rib_options` (back-compatible); it means "options of a
non-hole cell". The docstring gains one line for rib2. The hole path is
untouched.

### 4.7 `src/objective_rib.py` (the main change)

1. A small per-cell spec (keeps rib behaviour bit for bit):

```python
CELL_SPECS = {
    "rib":  dict(optical=("none", "comsol", "tidy3d"), n_bands_mech=20,
                 score_version=SCORE_VERSION, weights_block="scoring_rib",
                 infeasible=-10.0, optical_failed=-5.0, mech_failed=-2.0,
                 real_floor=None, id_kind="u"),
    # rib2 score version 1 = rib v4 formula + sentinels below every real score
    "rib2": dict(optical=("none",), n_bands_mech=12, score_version=1,
                 weights_block="scoring_rib2",
                 infeasible=-10000.0, optical_failed=-9500.0, mech_failed=-9500.0,
                 real_floor=-9000.0, id_kind="params"),
}
```

   `"tidy3d"` joins rib2's `optical` tuple once 4.12 exists, and `"comsol"`
   once the template has optics.

2. `evaluate_rib_candidate(u, *, celltype="rib", ..., n_bands_mech=None, ...)`.
   `None` takes the spec default. Validate before anything else:
   - the optical backend is in `spec["optical"]` (rib2 + comsol/tidy3d gives a
     clear `ValueError`: "rib2 has no optical engine yet; use optical: none");
   - rib2 + `xsect != "rect"` gives `ValueError`;
   - rib2 + `rxtal_deg != 0` gives `ValueError` (isotropic template, no `rxt`).

3. `rib_score_weights(targets, version=None, celltype="rib")`. For rib2, merge
   `RIB_SCORING_DEFAULTS <- scoring_rib <- scoring_rib2` and add
   `real_score_floor: -9000.0` to the weights. This puts the floor into the
   warm-start comparison (`_same_scoring` compares weight keys).

4. Id: compute `g = u_to_geometry(u, bounds, celltype=celltype)` *before* the
   id (cheap), then:

```python
def _cell_id(u, g, celltype, settings):
    if celltype == "rib":                         # unchanged: rib ids stay valid
        return _rib_id(u, settings)
    params = {k: round(v * 1e9, 3) for k, v in sorted(g.as_dict().items())}
    key = json.dumps([celltype, params] + list(settings))
    return f"{celltype}_" + hashlib.sha1(key.encode()).hexdigest()[:12]
```

5. Replace the literal sentinels (-10 / -5 / -2) with the spec values. After
   `rib_score`: `if spec["real_floor"] is not None and score < floor:
   rec["score_raw"] = score; score = floor`.

6. Mechanics: `template_path(celltype, xsect, must_exist=True)`. For rib2,
   also call `require_template_kind(path, "rib2")` once, before the first
   solve. The rest (sectors, `interval_gap`, `trusted_window`, `_freqs_m`) is
   unchanged.

7. Record additions (back-compatible): `celltype: "rib2"`,
   `template: "omc_unitcell_rib2.mph"`, `geometry_derived: g.derived()`,
   `score_raw` (only when floored). `score_weights` carries
   `real_score_floor`. All the other rib keys keep their meaning:
   `mech_gaps`, `mech_trusted_window_Hz`, `fab_failures`, `_k_m`, `_freqs_m`,
   `pen_*`.

`acoustic_comsol.py` needs **no change**. Optional, later: a `neigs`
argument (3.4), and fixing `_symmetry_descriptor` to use `u, v, w` (3.4).

### 4.8 What stays untouched

- the hole path in `objective.py`
- `scoring` / `scoring_rib` semantics
- rib ids, rib records, the rib DB
- the hole loop body

A regression test pins the rib ids (4.14, T9).

### 4.9 `scripts/run_one.py` (you asked for this one)

```python
    celltype = cfg.get("celltype", "hole")
    # options of a non-hole cell: `rib:` for rib, `rib2:` for rib2
    rib_options = (cfg.get(celltype) or None) if celltype != "hole" else None
    # optional per-run scoring override (rib2 only; recorded in score_weights)
    targets = None
    if cfg.get("scoring_rib2"):
        targets = _load_targets()
        targets["scoring_rib2"] = dict(targets.get("scoring_rib2") or {},
                                       **cfg["scoring_rib2"])
    ...
    rec = evaluate_candidate(u, ..., celltype=celltype, rib_options=rib_options,
                             targets=targets, ...)
```

The u-length check (`n_dim(celltype)`) and `db_path(celltype)` already work
once 4.1 and 4.5 are in. `run_outputs.write_run_outputs` already handles
records that carry `_k_m` / `_freqs_m` / `mech_gaps` (rib-style). Also add
`open(args.config, encoding="utf-8")` (cp1252 on Windows).

### 4.10 `scripts/run_opt_comsol_rib.py`: generic loop for rib and rib2

- `_cli`: accept `celltype in ("rib", "rib2")`.
- `_RIB_OPTION_KEYS` becomes `_OPTION_KEYS = {"rib": (...unchanged...),
  "rib2": ("mech_gap_mode", "n_k", "n_bands_mech", "optical_study",
  "n_k_opt", "n_bands_opt", "rxtal_deg")}`. `_cell_options(cfg, celltype)`
  reads `cfg.get(celltype)`.
- `main_rib(cfg, cfg_path)`:
  - `celltype = cfg.get("celltype", "rib")`
  - `names = search_vars(celltype)`, `nd = n_dim(celltype)`
  - `db = cfg.get("db_path") or db_path(celltype)`
  - template checks `template_path(celltype, ...)`; for rib2 also
    `require_template_kind`; `require_rib_air_disk` only for
    `optical == "comsol"`
  - targets with the optional `scoring_rib2` override (as 4.9)
  - `version = score_version(celltype)`,
    `weights = rib_score_weights(targets, celltype=celltype)`
- Warm start: only records with
  `(r.get("celltype") or "rib") == celltype`, then
  `phys_to_u(r["params"], bounds, celltype=celltype)`.
- New optional keys, ported from the hole loop:
  - `progress_file`: a short UTF-8 text status after every iteration
    (iteration, best score and cell, counts per status, elapsed time)
  - `explore_every`: every N iterations, `enqueue_trial` of a uniformly random
    u (Optuna only), exactly as `run_opt_comsol.py:2829-2842`
- Drawing: a `_draw_cell(ax, g)` dispatch. `_draw_rib2` fills
  `geometry.rib2_outline(g)` (in nm). Its title shows a, w, t, hx, hy, core
  `w - 2hy` and tooth `a - 2hx`.
- `_plot_progress`:
  - plot scores of successful records only;
  - mark records with `score <= real floor` separately (otherwise -10000
    squashes the axis);
  - the title uses the cell type.
- Characterization `characterize_cell(cfg)`:
  - rib: unchanged (`characterize_rib`).
  - rib2: mechanics only. `mech sym` + `mech antisym`, n_k 15, `n_bands_mech`
    from the config, complete gap. Saves `best_rib2_characterization.png` /
    `best_rib2_char_data.npz` next to `out_fig`, log `char_log_rib2.txt`,
    subprocess with `PYTHONIOENCODING=utf-8` (as today).

### 4.11 `scripts/run_opt_comsol.py` (you asked for this one)

The only change is the dispatch at about line 2636, plus a guard: today **any
unknown `celltype` value silently runs the hole loop**, so a typo would use the
hole template and the hole DB.

```python
    celltype = cfg.get("celltype", "hole")
    if celltype in ("rib", "rib2"):
        from run_opt_comsol_rib import main_rib
        return main_rib(cfg, cli.config)
    if celltype != "hole":
        print(f"[FAIL] celltype {celltype!r}: expected hole, rib or rib2")
        sys.exit(2)
```

### 4.12 Phase 2: Tidy3D optics for rib2

The new geometry in `diamond_bandStructure_sim.py` is added through the
module's documented extension point (`@register_geometry`). It is a polygon
like `rib_cos6`, rect only:

```python
# BandParams: notch_x (full axis along x = 2*hx), notch_y (full axis along y = 2*hy),
#             notch_points = 64 (vertices per notch arc); add them to CSV_HEADER too.
def rib_notch_vertices(x0, a, w, hx, hy, n=64):
    th = np.linspace(np.pi, 0.0, n + 1)
    top = np.vstack([[x0 - a / 2, w / 2],
                     np.column_stack([x0 + hx * np.cos(th), w / 2 - hy * np.sin(th)]),
                     [x0 + a / 2, w / 2]])
    bot = top[::-1] * np.array([1.0, -1.0])
    return np.vstack([top, bot])

@register_geometry("rib_notch")
def rib_notch_cell(p):
    _check_common(p)
    if p.xsect != "rect":
        raise ValueError("rib_notch: only xsect rect is available")
    a, w, hx, hy = p.a, p.w, p.notch_x / 2, p.notch_y / 2
    if not (0 < hx < a / 2 and 0 < hy < w / 2):
        raise ValueError("rib_notch: need 0 < notch_x < a and 0 < notch_y < w")
    polys = [rib_notch_vertices(x, a, w, hx, hy, p.notch_points) for x in (-a, 0, a)]
    st = td.Structure(geometry=td.GeometryGroup(geometries=[_slab(v, p.thickness) for v in polys]),
                      medium=p.medium, name="rib_notch")
    core = w / 2 - hy                         # dipoles / monitors in the solid core
    lo, hi = [-0.45 * a, 0.05 * core, -_src_z(p)], [0.45 * a, 0.95 * core, _src_z(p)]
    snap = [(sx * hx, sy * w / 2, None) for sx in (-1, 1) for sy in (-1, 1)] \
         + [(0, sy * core, None) for sy in (-1, 1)]
    return UnitCell([st], w, lo, hi, snap, _polygon_area(polys[1]) / (a * w), [polys[1]])
```

In `optical_tidy3d.py`:

- `band_params_kwargs`: `rib2 -> geometry="rib_notch", w, thickness=t,
  notch_x=2*hx, notch_y=2*hy`
- `K_DEFAULTS["rib2"] = ("sweep", None)` (this also lets `prune_hdf5` accept
  `results/tidy3d/rib2/<id>`)
- `k_plan` and `score_resonances` treat rib2 like rib (light-line start,
  `guided_interval_gap`)
- `PARAM_OVERRIDES += ("notch_points",)`

Validate with `mode: dry_run` (free: geometry PNG, `grid_report.txt`) before
any `allow_cloud: true`. Confirm finalists in COMSOL once the template has
optics (CLAUDE.md).

### 4.13 Record schema (back-compatible additions only)

Rib2 records have every key of a rib record (so `run_outputs`,
`rescore_results`-style tools and the progress plot read them), plus:

| key | type | meaning |
|---|---|---|
| `celltype` | `"rib2"` | existing key, new value |
| `template` | str | basename of the `.mph` used (new; also useful for rib later) |
| `geometry_derived` | dict | `core_width`, `tooth_width`, `notch_opening`, `notch_tip_radius` [m] |
| `score_raw` | float | only when the real score was floored at -9000 |
| `score_weights.real_score_floor` | float | -9000 (rib2 only) |

There are no SQLite column changes; the full record stays in `record`.

### 4.14 Tests (numpy-only, in `tests/test_pipeline.py`, with fakes like the rib tests)

| id | test | checks |
|---|---|---|
| T1 | `test_rib2_u_mapping_roundtrip` | `search_vars("rib2") == ["a", "w", "hx", "hy"]`, `n_dim("rib2") == 4`; `phys_to_u(u_to_geometry(u))` gives back u; `t` = `rib2.fixed.t`; a 5-D u when `t` is moved to variables |
| T2 | `test_rib2_template_validity_rules` | `GEOM_CORE_CUT` at `2*hy >= w`, `GEOM_NOTCHES_MERGE` at `2*hx >= a`, `GEOM_NONPOSITIVE`; just inside passes; `xsect="wedge"` raises |
| T3 | `test_rib2_fabricability_rules` | `FAB_MIN_CORE`, `FAB_MIN_TOOTH`, `FAB_MIN_NOTCH_GAP`, `FAB_MIN_THICKNESS`; the null rules are off; `min_tip_radius` works when set |
| T4 | `test_rib2_objective_with_fake_comsol` | monkeypatch `acoustic_comsol.run_mechanical_comsol` (as `test_rib_objective_with_fake_comsol`); calls get `omc_unitcell_rib2.mph`, `n_bands=12`, `Rib2Geometry`, study order `mech sym` (+ `mech antisym` for complete); `status == "success"`, `optical_gap is None`, `mech_gaps` keys, the score from the formula, `celltype == "rib2"`, `geometry_derived`, `json.dumps(rec, allow_nan=False)`. The template-marker check is monkeypatched to a no-op |
| T5 | `test_rib2_ids_never_collide` | a hole `Geometry` and a `Rib2Geometry` with identical a, w, t, hx, hy: different ids; rib2 id starts with `rib2_`; ids are independent of the bounds (same params under two bounds give the same id) |
| T6 | `test_rib2_uses_its_own_database` | `db_path("rib2")` ends in `runs_rib2.sqlite3` (unless the env var is set); round-trip through `save_result` / `load_completed_results`; 13 columns |
| T7 | `test_rib2_refuses_unavailable_optics_and_rotation` | `optical_backend` in (`comsol`, `tidy3d`, `mpb`, `surrogate`) and `rxtal_deg=45` raise `ValueError` before any solve (fake mechanics records no call) |
| T8 | `test_rib2_sentinels_rank_below_real_scores` | infeasible (-10000) < failed (-9500) < floor (-9000) <= a fake real cell with its mechanical gap at 20 GHz (window penalty about 2000); `score_raw` recorded when floored |
| T9 | `test_rib_ids_unchanged_by_rib2_support` | golden ids of `_rib_u0()` for optical none / comsol / tidy3d settings, captured **before** the refactor |
| T10 | `test_rib2_template_marker` | a temp zip with `dmodel.xml` with / without `omc_unitcell_rib2`: `require_template_kind` passes / raises; `template_path("rib2", "wedge")` raises `ValueError` |
| T11 | `test_rib2_outline` | `rib2_outline` is closed, symmetric in y, min \|y\| = `w/2 - hy` at notch centres, max = `w/2` |
| T12 | `test_rib2_loop_options_and_warm_start` | `_cell_options` rejects unknown keys under `rib2:`; the warm start seeds only rib2 records of the same scoring (the `FakeStudy` pattern of `test_score_version_keeps_ids_and_warm_starts_apart`). This one imports the loop module (matplotlib Agg), as the existing loop tests already do |
| T13 | `test_run_opt_comsol_rejects_unknown_celltype` | the dispatch guard (4.11) exits for `celltype: rib_2` |

Add them to the `__main__` list at the end of the file. Run them with Windows
`python.exe tests/test_pipeline.py` (there is no pytest there).

---

## 5. MATLAB side (report only; no `.m` was edited)

### 5.1 What the Python side cannot reproduce or check

- **The face numbers of the boundary conditions** (sym1/as1 = face 7,
  pc1 = faces 8, 9, identical mesh 8 to 9, solid = domain 2, vacuum =
  domain 1). Python only sets parameters. It cannot see whether COMSOL
  renumbers faces for other parameter values. The feasibility rules keep the
  topology fixed, but the numbering order inside one topology is COMSOL's
  business. Step 7 checks it (snippet in Appendix B).
- **Parameter checks inside the template.** There are none (no equivalent of
  `checkRibGeometry`). Python's `_check_rib2_feasibility` is the only guard.
- **Which template this is.** There is no marker parameter, so Python uses
  the label (4.4).
- **Eigenvalue count and mesh.** `neigs = 12` and the Extra fine mesh are
  fixed in the template.
- **Material.** The cubic constants of `materials.yaml` are not used (as for
  the hole cell).
- **Optics.** None.

### 5.2 Proposed MATLAB changes

M1 is recommended before a long loop. M4 changes physics, so it needs your
explicit OK.

- **M1. Box selections** (as `build_omc_unitcell_rib.m`: "selections are
  parametric boxes that follow the drawn cell") for:
  - the diamond y = 0 face (sym1, as1)
  - the diamond z = +-a/2 faces (pc1, identical mesh)
  - the diamond domain (solid, intop1)
  - the air domain (mat2)

  This makes the template robust to any buildable parameter set.
- **M2. A parameter `yh = w/2`** (notch-centre offset) used by `mov1`
  (`disply = yh`), and corrected descriptions ("notch semi-axis ..."). It
  doubles as the Python template marker.
- **M3. A real builder `build_omc_unitcell_rib2.m`** (from the hole template,
  without the three EWFD solves), plus an optional driver
  `omc_mechanical_livelink_rib2(a, w, t, hx, hy, nk, nbands)` with a
  `checkRib2Geometry` that mirrors 4.1. This mirrors the rib pair.
- **M4 (physics, needs your OK):**
  - cubic diamond with `C11/C12/C44` + `rxt`, as the rib template (the
    anisotropy shifts bands by several percent);
  - mesh size Normal, as hole/rib, or keep Extra fine;
  - remove the air box and vacuum for a mechanics-only template, or add
    optics back (EWFD + air half-disk + opt TE/TM).

### 5.3 Bugs and inconsistencies noticed in `omc_mechanical_livelink_rib2.m`

1. **Function name.** `function out = model` does not match the file name.
   MATLAB runs it by file name with an editor warning, which is confusing
   next to the real drivers.
2. **Hard-coded path.** `model.modelPath('C:\Users\alber\...')` is a Windows
   path; it is wrong on the Mac.
3. **It is a history replay, not a builder.** It creates EWFD and solves
   `sol1` three times (lines 642-806, `runAll`). That needs the Wave Optics
   licence and solver time, and EWFD is deleted afterwards (910-915).
4. **Stale entity numbers.**
   - `pc1` [8 9] (509), `sym1`/`as1` [7 10] (582-584), EWFD `pc1`
     [3 4 8 9 17 18], `sctr1` [1 2 5 16], solid [2], mat2 [1] were numbered
     for the geometry at line 580 (the full air box cut by `blk3`).
   - The geometry was then rebuilt (814-908).
   - The saved `.mph` has `sym1`/`as1` = {7} (not [7 10]) and `pc1` = {8, 9}.
   - Replaying the `.m` and loading the `.mph` need not give identical
     selections, and other parameter values may renumber faces. (M1 fixes
     this.)
5. **Transient errors in the history.**
   - `sca1` anisotropic `{'1' 'hy/hz' '1'}` refers to an undefined parameter
     `hz` (about line 89). It is corrected two lines later.
   - A transient negative scale `-hy/hx` (line 889) is also reverted.
   - Both are harmless in the replay, but they show this is a log, not code.
6. **Stale descriptions.** `hx`, `hy` are still "hole semi-axis"; the label
   history is `omc_unitcell.mph`.
7. **`intop1`.** Created with `axisym = true` in a 3D component (no effect,
   misleading).
8. **Material.** Isotropic E = 1050 GPa, nu = 0.1, while `materials.yaml`
   has cubic constants (and isotropic nu = 0.069). This is the same as the
   hole templates but not the rib template, so rib vs rib2 comparisons mix
   material models.
9. **Mesh.** Extra fine, while hole and rib use Normal. Band positions
   between cell types then differ partly by mesh, and each solve costs more.
10. **Air leftovers.** The air block `blk2` and "Perfect vacuum" are kept
    after EWFD was removed. They are meshed, carry no degrees of freedom, and
    add boundaries.
11. **Not versioned.** The `.mph` is gitignored and the `.m` is untracked, so
    the only description of the template is outside git.

---

## 6. Implementation plan (ordered)

Days are for one developer. Each step is a small, testable change.
`tests/test_pipeline.py` must pass after each step.

| # | step | files | effort |
|---|---|---|---|
| 0 | Capture the golden rib ids (T9) and confirm the decisions in section 7 | tests | 0.1 d |
| 1 | `Rib2Geometry`, generic search_vars / mapping, rib2 feasibility + fabricability, `rib2_outline`; T1-T3, T11 | `src/geometry.py`, `configs/bounds.yaml` | 0.5 d |
| 2 | Template entry + marker, DB path; T6, T10 | `src/comsol_client.py`, `src/database.py` | 0.2 d |
| 3 | Generic `evaluate_rib_candidate` (spec, id, sentinels, floor, weights, record keys), objective dispatch; T4, T5, T7, T8, T9 | `src/objective_rib.py`, `src/objective.py`, `configs/targets.yaml` | 0.75 d |
| 4 | `run_one.py` changes (4.9) | `scripts/run_one.py` | 0.1 d |
| 5 | **First real evaluation** (Mac/Windows with COMSOL): `run_one.py --config configs/run_one_rib2.yaml` at the template cell. Check the timing, the trusted window (is `neigs = 12` enough?), and the gaps of both sectors against a GUI solve of the saved template at the same params. Run the selection check of Appendix B at the four corners of the box | none (user run) | 0.5 d |
| 6 | Generic loop: options, warm start, drawing, progress_file, explore_every, rib2 characterization; dispatch + guard in `run_opt_comsol.py`; T12, T13 | `scripts/run_opt_comsol_rib.py`, `scripts/run_opt_comsol.py` | 0.75 d |
| 7 | Short loop (`n_iter: 10`, `skip_characterization: true`) to check resume / sqlite / plots; then the full run (`n_init` 12, `n_iter` 80; estimated 30-60 s per cell for `sym`, unmeasured) | none (user run) | 0.5 d |
| 8 | (optional) MATLAB M1-M3: box selections, `yh`, builder + driver; then switch the marker to `yh` | `comsol/*.m` | 0.5-1 d |
| 9 | (phase 2) Tidy3D `rib_notch` builder + mapping + dry_run validation; enable `optical: tidy3d` for rib2 | `diamond_bandStructure_sim.py`, `src/optical_tidy3d.py`, tests | 1-1.5 d |
| 10 | (phase 2) COMSOL optics in the rib2 template (MATLAB) + `optical: comsol`; confirm finalists | `comsol/*.m`, `src/objective_rib.py` | 1-2 d |
| 11 | (phase 2, P5) optional x-parity / breathing classification for the y-even sector | `src/acoustic_comsol.py`, `src/objective_rib.py` | 0.5 d |

Steps 1-7 give a working mechanics-only campaign: about 3 days of code plus
about 1 day of runs.

---

## 7. Open questions for you

1. **Name.** Is `celltype: rib2` fine (alternatives: `notch`, `rib_ellipse`)?
2. **Thickness.**
   - Fixed at 250 nm (as the rib), so rib and rib2 compare at one film?
   - Or 220 nm (the template default)?
   - Or searched (5-D: n_init 15, n_iter 100)?
3. **Fabrication.**
   - `min_feature` 50 nm (as the rib) or 40 nm (as the hole)?
   - Do you want a minimum notch-bottom radius `hx^2/hy`?
4. **Mechanical gap scored in the loop.**
   - `sym` (y-even, recommended: CLAUDE.md accepts a symmetry-restricted
     gap)?
   - `complete` (as the rib)?
   - Or `sym` + a breathing/x-parity filter (P5)?
5. **Scoring.** The rib v4 formula with v6-style sentinels (recommended), or
   hole v6 (mechanical gap as a width in GHz, 2000 / 2 THz hard optical
   window)?
6. **Rib sentinels.** Should the rib cell also get the "sentinels below every
   real score" fix? Rib sentinels are -10 / -5 / -2 today, while real rib
   scores can go below -10. This would change rib's score version.
7. **Material and mesh (physics, M4).**
   - Keep isotropic 1050 GPa / 0.1 (consistent with the hole cell) or switch
     to cubic + `rxt` (consistent with the rib)?
   - Keep the Extra fine mesh?
8. **Optics first.** Tidy3D `rib_notch` (Python, costs credits) or COMSOL
   optics in the template (MATLAB)? Until then, is a mechanics-only campaign
   useful to you?
9. **MATLAB.** May I propose edits for M1-M3 (box selections, `yh`
   parameter, a proper builder/driver), via the MATLAB expert as
   proposal-only?
10. **Eigenvalues.** Is 12 eigenvalues per study enough? If the first run
    shows a narrow trusted window, raise `neigs` in the template or let
    Python set it.
11. **Id scheme.** Parameter-based ids for rib2 (recommended, independent of
    the bounds) or u-based like the rib?
12. **Git.** Should the `.m` be committed (the `.mph` is gitignored)? The
    implementation would go on `In_dev`; confirm the branch.

---

## Appendix A. The two config files

- `configs/run_one_rib2.yaml`: one evaluation of the template cell
  (a/w/hx/hy = 500/700/150/250 nm) with t = 250 nm from `rib2.fixed`;
  `optical: none`, `mech: comsol`, `mech_gap_mode: complete`, n_k 15,
  n_bands_mech 12.
- `configs/run_opt_comsol_rib2.yaml`: 4 searched variables, so
  `n_init: 12` (3 per dim) and `n_iter: 80` (20 per dim);
  `mech_gap_mode: sym`, n_k 9; outputs `*_rib2*`; `fresh_start: false`;
  optional `scoring_rib2` override; safe `tidy3d:` section.

Both list in their header the keys the current code does not understand.

## Appendix B. MATLAB check of the face numbering (for step 5; proposal only)

This uses only `mphopen` / `mphselectbox` (it reads the model and does not
save it). It reports whether face 7 is still the diamond y = 0 face and faces
8 and 9 are still the diamond z = +-a/2 faces at the four extreme corners of
the proposed box (t = 250 nm):

```matlab
model = mphopen('omc_unitcell_rib2.mph');
P = [300  500  40  50;  750 1500 300 500;  300  500 125 225;  750  500 300 225]; % a w hx hy [nm]
for i = 1:size(P,1)
    p = P(i,:);
    model.param.set('a',  sprintf('%g[nm]', p(1)));  model.param.set('w',  sprintf('%g[nm]', p(2)));
    model.param.set('hx', sprintf('%g[nm]', p(3)));  model.param.set('hy', sprintf('%g[nm]', p(4)));
    model.param.set('t', '250[nm]');
    model.component('comp1').geom('geom1').run;
    a = p(1)*1e-9; w = p(2)*1e-9; t = 250e-9; e = 1e-10;
    ysym = mphselectbox(model, 'geom1', [-t t; -e e; -a a], 'boundary', 'adjnumber', 2, 'condition', 'inside');
    zper = [mphselectbox(model, 'geom1', [-t t; -e w; -a/2-e -a/2+e], 'boundary', 'adjnumber', 2, 'condition', 'inside'), ...
            mphselectbox(model, 'geom1', [-t t; -e w;  a/2-e  a/2+e], 'boundary', 'adjnumber', 2, 'condition', 'inside')];
    fprintf('a=%g w=%g hx=%g hy=%g : y=0 face %s (want 7), z faces %s (want 8 9)\n', ...
            p, mat2str(ysym), mat2str(sort(zper)));
end
```

This is a sketch: check the `mphselectbox` options against your LiveLink
version. `'condition', 'inside'` matters, because otherwise faces that only
touch the plane along an edge are selected too. If any line differs from
7 / [8 9], M1 (box selections) is needed before the loop.
