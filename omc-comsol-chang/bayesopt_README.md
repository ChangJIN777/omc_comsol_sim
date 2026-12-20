# `bayesopt_boomerang.m`

Bayesian optimization of the boomerang unit cell for a complete **mechanical** bandgap centred on a target frequency.

> **Scope.** This file documents three scripts. Everything above [Sibling script: `bayesopt_cross.m`](#sibling-script-bayesopt_crossm) describes `bayesopt_boomerang.m`; that section covers the cross-cell optimizer, which reuses the same machinery against a different geometry and is written as a delta against this one. [Hole cell: `bayesopt_hole.m`](#hole-cell-bayesopt_holem-x-point-optical-gap--combined-score) covers the hole-cell optimizer, which runs on the shared driver `bayesoptUnitCell.m` and adds an optical gap at X to the mechanical one.

Searches **three** geometry parameters — lattice constant `a`, hole arm length `r`, hole arm width `w` — using MATLAB's `bayesopt`, where each objective evaluation is a full COMSOL eigenfrequency band structure solve. Slab thickness `th` is **fixed** at `cfg.th`, and an optional **filling-factor constraint** restricts the search to designs whose air/dielectric area ratio sits in a band around `cfg.fillingFactor`.

> **Status: NOT re-verified since the three-variable / constraint changes.** The end-to-end dry run described below was executed against the *four-variable, two-constraint* version of this file. Fixing `th`, adding the filling-factor band, replacing the containment test with a measured one, adding the minimum-solid-feature and hole-edge-clearance tests, and adding the feasibility scan all postdate it, and **none of that has been run** — not even `checkcode`. Treat the next dry run as the verification, not as a formality.
>
> *Previously verified, and still expected to hold where untouched:* `checkcode` passed with no messages (MATLAB R2026a); a full dry run ran end-to-end with the surrogate backend, producing all four figures, the log, the checkpoint and the results `.mat`; cache isolation was demonstrated and the provenance guard tested by planting synthetic data at a real filename. COMSOL LiveLink has never been driven from this script, so `solveBandsViaComsol` is exercised only on its cache path.

---

## Contents

- [Why bayesopt](#why-bayesopt)
- [Requirements](#requirements)
- [Quick start](#quick-start)
- [Dry-run mode](#dry-run-mode)
  - [The three backends](#the-three-backends)
  - [How cache isolation is enforced](#how-cache-isolation-is-enforced)
  - [How a synthetic result is labelled](#how-a-synthetic-result-is-labelled)
  - [What the surrogate actually computes](#what-the-surrogate-actually-computes)
- [Read this before your first real run](#read-this-before-your-first-real-run)
- [Unit cell geometry](#unit-cell-geometry)
- [The objective](#the-objective)
  - [The fitness function](#the-fitness-function)
  - [Symbols](#symbols)
  - [Properties worth knowing](#properties-worth-knowing)
- [Constraints](#constraints)
- [Configuration reference](#configuration-reference)
  - [Filling-factor constraint](#filling-factor-constraint)
- [Outputs](#outputs)
- [Cross-platform paths](#cross-platform-paths)
- [Visualization](#visualization)
- [Resuming an interrupted study](#resuming-an-interrupted-study)
- [How caching works](#how-caching-works)
- [`solveBands` quirks this script works around](#solvebands-quirks-this-script-works-around)
- [Local function reference](#local-function-reference)
- [Tuning guidance](#tuning-guidance)
- [Sibling script: `bayesopt_cross.m`](#sibling-script-bayesopt_crossm)
  - [What differs from `bayesopt_boomerang.m`](#what-differs-from-bayesopt_boomerangm)
  - [Cross cell geometry](#cross-cell-geometry)
  - [Quick start](#quick-start-cross)
  - [Holding the thickness fixed](#holding-the-thickness-fixed)
  - [Constraints](#constraints-cross)
  - [The objective](#the-objective-cross)
  - [Configuration reference](#configuration-reference-cross)
  - [Outputs](#outputs-cross)
  - [Known hazards](#known-hazards)
- [Hole cell: `bayesopt_hole.m` (X-point optical gap + combined score)](#hole-cell-bayesopt_holem-x-point-optical-gap--combined-score)
  - [What it does per evaluation](#what-it-does-per-evaluation)
  - [Relation to `run_opt_comsol.py`](#relation-to-run_opt_comsolpy)
  - [Optical model: `solveOpticalX_hole`](#optical-model-solveopticalx_holep-opt)
  - [Optical gap at X: `opticalGapAtX`](#optical-gap-at-x-opticalgapatxfreqs-a-opt)
  - [Mechanical gap: `breathingGap` and `P.exportFy`](#mechanical-gap-breathinggapf-fy-opt-and-pexportfy)
  - [The combined score: `omcScoreGP`](#the-combined-score-omcscoregp)
  - [Failed and unfabricable evaluations](#failed-and-unfabricable-evaluations-cfgfailmode)
  - [Search space and configuration](#search-space-and-configuration-bayesopt_holem)
  - [Outputs](#outputs-hole-xpoint-mode)
  - [First real run](#first-real-run-hole)
  - [Known differences from Python](#known-differences-from-python)
- [Related files](#related-files)

---

## Why bayesopt

Each objective evaluation is a multi-minute COMSOL solve, so the **evaluation budget** — not the convergence rate — is the binding constraint. `bayesopt` fits a Gaussian-process surrogate to the objective and picks each next design point where it is most informative.

Compared with the `fminsearch` approach in `optimization_client.m`:

| | `fminsearch` | `bayesopt` |
|---|---|---|
| Spends solves informatively | No — fixed simplex moves | Yes, via GP + acquisition function |
| Integer design variables | No | Yes, natively |
| Skips infeasible points | No — must evaluate, then penalise | Yes, `XConstraintFcn` prunes before solving |
| Resumable after a crash | No | Yes, via `resume` |
| Handles flat/zero regions | Poorly — a local simplex method stalls | Yes, the GP models them |

That last row matters here: the objective is exactly zero everywhere no complete gap exists, and a simplex crawling across such a plateau has no gradient information to work with.

---

## Requirements

- **Statistics and Machine Learning Toolbox** — for `bayesopt` and `optimizableVariable`. There is no base-MATLAB fallback; without it the script cannot run. **This is required for a [dry run](#dry-run-mode) too** — the dry run replaces the *solver*, not the optimizer.
  > If you get `Unrecognized function or variable 'optimizableVariable'` (or the same for `bayesopt`), the toolbox is not necessarily missing — check whether the **licence** simply failed to check out, which is intermittent on a shared or network licence:
  > ```matlab
  > license('test','Statistics_Toolbox')             % 1 = licensed
  > [ok,msg] = license('checkout','Statistics_Toolbox')
  > isfolder(fullfile(matlabroot,'toolbox','stats'))  % 1 = installed on disk
  > ```
  > All three returning 1 while the script still fails means a transient checkout failure: just re-run.
- **COMSOL with LiveLink for MATLAB, already running** before you start the script. `solveBands` → `runBands_2D` calls the COMSOL Java API directly. **Not** needed for a dry run.
- MATLAB R2017b or newer (`isfile`).
- Must be run from the `omc-comsol-chang/` directory, so `solveBands`, `runBands_2D`, `buildBoomerangUnitCell`, `findGaps`, and `LoadMaterialParams` are all on the path.

---

## Quick start

```matlab
% 1. Start COMSOL with LiveLink for MATLAB.
% 2. Sanity-check the script parses cleanly:
checkcode('bayesopt_boomerang.m')

% 3. Edit the cfg block near the top — at minimum cfg.targetFreq,
%    cfg.bounds.*, and cfg.maxEvaluations. See the caveat below.

% 4. Run:
run('bayesopt_boomerang.m')
```

The script prints a per-evaluation summary, keeps two live `bayesopt` plots open, and leaves `results` (a `BayesianOptimization` object) in the base workspace.

**Before spending a long run, time a single solve** with `test_Boomerang.m` at the same `meshSize` and `nbands`. Default settings cost `cfg.maxEvaluations × 2` COMSOL band-structure runs — 40 evaluations is **80 runs**, since each design point solves two symmetry sectors (even and odd about z). Multiply your single-solve time by that.

Before that, though, do a **dry run** — the whole loop in seconds instead of hours:

```matlab
% Edit one line near the top of the cfg block:
cfg.solverBackend = 'surrogate';
run('bayesopt_boomerang.m')
% ... then set it back to 'comsol' for the real study.
```

---

## Dry-run mode

A mode that drives the **entire optimization loop with no COMSOL solves at all**, so the plumbing around the solve — the objective, `XConstraintFcn`, the iteration log, the checkpoint, the report and all four summary figures — can be validated in seconds rather than over a multi-hour study.

It is selected by an explicit **string**, `cfg.solverBackend`, not a boolean `dryRun` flag. That follows `mech_backend` in `python-scripts/src/objective.py` (`'comsol'` vs `'surrogate_stub'`): three tiers do not fit in a boolean, a fourth would not either, and a name self-documents everywhere it is printed, logged or saved instead of becoming an anonymous `1`.

An unrecognised name is an **error**, never a silent fall-through — the MATLAB counterpart of that file's `raise ValueError(f"unknown mech_backend {mech_backend}")`. There is no safe default: falling back to `'comsol'` would spend hours of solve time on a typo, and falling back to `'surrogate'` would hand back a folder of fabricated results that look exactly like a study. The check runs **twice** — once at configuration time, before any path is derived from the name, and again in the backend dispatcher, for a `cfg` that was hand-edited or reloaded from an old results `.mat` afterwards.

```matlab
cfg.solverBackend = 'surrogate';    % or 'comsol' (default), or 'stub'
cfg.dryRunDelay     = 0;            % artificial seconds per evaluation
cfg.dryRunFailEvery = 0;            % >0 injects deterministic pseudo-failures
cfg.dryRunSaveBands = 1;            % 0 = write no .mat at all
```

`cfg.isDryRun` is derived once, as `~strcmp(cfg.solverBackend,'comsol')`, and is the single flag everything downstream tests — so there is exactly one place in the file where the real backend is distinguished from the cheap ones.

### The three backends

| `cfg.solverBackend` | Cost / evaluation | Returns | What it exercises |
|---|---|---|---|
| `'comsol'` *(default)* | minutes | real band structure | the actual study. **The only backend whose numbers mean anything.** |
| `'surrogate'` | microseconds | analytic fake `ds` | the **success** path: `gapFitness` scores a correctly-shaped gap, the log fills, the checkpoint writes, all four figures draw from data |
| `'stub'` | microseconds | nothing (`objective = NaN`) | the **failure/skip** path: `solver-error` status, the red ✗ markers on the convergence panel, and `visualizeBestDesign`'s `band-data-unavailable` degradation |

Two cheap tiers are not redundant, and the distinction is the same one `objective.py` draws between its analytic `optical_surrogate` and its `surrogate_stub`. A dry run that only ever *succeeded* would leave the failure paths untested — and those are the branches that only execute on a bad day, which makes them the ones most likely to be broken. `'stub'` is this file's shorter name for `objective.py`'s `'surrogate_stub'`.

`cfg.dryRunFailEvery = N` lets the surrogate tier reach the failure path too: any design whose `a+r+w+th` (in nm) is divisible by `N` reports a simulated solver failure. It is keyed on the **design**, never on an evaluation counter or a random draw, because `bayesopt` is told `'IsObjectiveDeterministic', true` and a counter would make the second visit to a design succeed where the first failed — inventing observation noise the real solver does not have. Off by default.

`cfg.dryRunDelay` inserts an artificial `pause` per evaluation, on the cheap backends only. Default `0`; set `0.5`–`2` s when the thing being debugged is the live `bayesopt` plots themselves, which are hard to watch fill in at thousands of evaluations a minute.

### How cache isolation is enforced

⚠️ **This is the hazard that matters.** `solveBands` caches by **filename** — it skips the solve entirely whenever `[datLoc fileBase '_bds.mat']` exists — and `boomerangParams` deliberately reproduces the sweep scripts' filename byte-for-byte so real sweep data gets reused (see [How caching works](#how-caching-works)). A dry run that wrote those same filenames would make **every later real run at those geometries silently load fabricated band data**: invisible, permanent corruption of the one thing this directory exists to produce.

Four independent guards prevent it. Any one would be sufficient; they are layered because the first two are conventions about filenames, and a convention is only as strong as the last person who moved a file.

| # | Guard | Mechanism |
|---|---|---|
| 1 | **Separate folder** | Dry-run output goes to `test/boomerang_bayesopt/DRYRUN_<backend>_<date>/`. A real run never looks inside it, so the two namespaces do not intersect at all |
| 2 | **Filename prefix** | Every synthetic `_bds.mat` is named `DRYRUN_boomerang_a_...`. `cfg.dryRunPrefname` is also set as `P.prefname`, and the prefix is applied by hand exactly as `solveBands` would (`[prefname '_' fBase]`) — necessary because `solveBands` only applies `P.prefname` when `P.fileBase` is unset, and this script sets it |
| 3 | **In-file provenance marker** | Every synthetic `ds` carries `ds.isSynthetic = true` plus `syntheticBackend`, `syntheticWarning` and `syntheticCreated`. `assertBandDataProvenance` checks **every** cache load, on both the objective path and the figure path. Synthetic data reaching a real run is an **error**, not a warning — stopping a study that can be resumed from its checkpoint is a far smaller loss than finishing one whose numbers cannot be trusted. The reverse (real data reaching a dry run) only warns: it wastes the dry run but corrupts nothing |
| 4 | **Write nothing** | `cfg.dryRunSaveBands = 0` writes no `.mat` at all. The default is `1` because saving is what lets the dry run also exercise the cache-hit branch and `loadCachedBandData`, i.e. the code paths that read band data back off disk |

The same separation covers the log, the checkpoint, the results `.mat` and every figure, all of which are named through **`cfg.filePrefix`** (`bayesopt_boomerang` → `bayesopt_boomerang_DRYRUN`). For `'comsol'` that prefix reproduces exactly the literal that used to be hard-coded at each use site, so a real study writes byte-identical filenames to before this option existed.

### How a synthetic result is labelled

A result must be unmistakably synthetic from every direction someone could approach it from:

- **Console** — a boxed banner at the start *and* at the end of the run (the start banner has scrolled away by the time the best design prints), plus a per-evaluation `[DRY RUN] backend = surrogate : SYNTHETIC result, not physics`.
- **Log** — a trailing `backend` column reading `surrogate-SYNTHETIC` / `stub-SYNTHETIC` (a real row is the bare `comsol`).
- **`bayesopt` record** — `userData.backend`, so `results.UserDataTrace{k}.backend` answers "was this number real?" for any evaluation in a saved study.
- **Folder** — a `DRYRUN_README.txt` dropped beside the data, in plain text, readable without MATLAB.
- **Figures** — a red `*** DRY RUN: SYNTHETIC ... DATA - NOT PHYSICS - DO NOT USE FOR DESIGN ***` line in every figure headline, in the band panel's title, and at the top of the summary text panel; plus a `[DRY RUN - SYNTHETIC]` tag in each figure window name. Colour is load-bearing here, not decoration: a PNG pasted into an email arrives with no folder name and no console output attached.
- **Saved data** — `ds.isSynthetic` and `ds.syntheticWarning` inside every `_bds.mat`, and `cfg` (hence `cfg.solverBackend`) inside the results `.mat`.

### What the surrogate actually computes

**Nothing physical.** `surrogateBoomerangBands` solves no eigenproblem and is a fit to nothing; it evaluates a handful of closed-form expressions chosen to *look* like a band structure. The same disclaimer, for the same reasons, as `python-scripts/src/optical_surrogate.py` ("a cheap, dependency-free estimator … use it only as a cheap pre-screen and to exercise the loop") — except weaker still, since that one at least models a Bragg stack.

What it does get right is what makes it useful as a test:

1. **Shape.** Returns the same `ds` a real two-sector solve does: `ds.sym` / `ds.asym` each with `F` `[nk × nbands]` in Hz and `k_norm` `[nk × 1]` running 0→3, and `ds.full` with `F`, `midGap` and `gapSize`. `nk = 3*cfg.kpts + 1` (28 by default), matching the Γ–M–K–Γ circuit `runBands_2D` walks plus the wrapped final Γ.
2. **Determinism.** No `rand`, no clock, no counters. Required: `'IsObjectiveDeterministic', true` is passed to `bayesopt`, and a surrogate that answered differently on a repeated point would corrupt the GP fit — exactly the class of bug a dry run exists to find, not to introduce.
3. **Self-consistency.** `midGap`/`gapSize` are **not** hand-written. The synthesized band matrix is passed through the real `findGaps`, the way `solveBands` does it, which keeps the shaded gaps consistent with the plotted bands and exercises `findGaps` too.
4. **A non-trivial optimum.** A flat or monotone surface would make the convergence trace and the four design slices meaningless as tests — a plot of nothing renders perfectly well.

The spectrum is built as a ladder of `2*cfg.nbands` pass bands with centres going as `m^0.55` (so high orders crowd, as a folded spectrum does), split odd/even between the two symmetry sectors, and given a periodic `k` dependence that returns to its starting value at `k = 3`. A gap is opened between rungs 3 and 4 whose width is driven by a `gapStrength ∈ [0,1]`, itself a product of five Gaussian factors:

| factor | optimum | role |
|---|---|---|
| air filling fraction `fill` | 0.0823 | gap width |
| slab aspect ratio `th/a` | 0.390 | gap width |
| arm aspect ratio `w/r` | 0.425 | gap width |
| hole reach `r/a` | 0.250 | gap width; breaks the `(a,r,w)` ridge the other ratios leave |
| absolute thickness `th` | 312 nm | gap width; the only **non**-dimensionless factor, and the only thing that breaks the `(a,th)` scaling degeneracy |

plus one scaling law — frequencies go as **1/a** — so the Gaussian target-frequency penalty in `gapFitness` has real work to do and *fights* the gap-width factors instead of agreeing with them.

Every optimum is placed so the peak lands at the **centre of the default bounds**: `a = 800`, `r = 200`, `w = 85`, `th ≈ 312` nm, fitness ≈ 0.24, mid-gap 13.0 GHz (= `cfg.targetFreq`, by construction). Centring matters — an optimum near a bound makes the best design *on* that bound almost as good as the peak, and the corresponding design slice then looks flat and reports `[at bound]`. Measured on a grid scan of the feasible box, the peak beats the best design available on each bound face by **2.5× (`a`), 1.9× (`r`), 2.4× (`w`), 1.5× (`th`)**, and about **64%** of the box has no complete gap at all — so the gapless branch of `gapFitness` gets exercised too.

> If you change `cfg.bounds`, `cfg.targetFreq` or `cfg.sigma`, re-check that the surrogate optimum is still interior. It is tuned against the shipped values, and the absolute-thickness factor in particular does not follow `cfg.th`, which is now a single fixed value rather than a searched range — so if you move `cfg.th` away from ~312 nm the surrogate's thickness factor is simply off-peak everywhere, uniformly. A surrogate whose optimum has drifted onto a bound tests considerably less than it appears to.
>
> A measured example, since this is easy to hit in practice: retargeting to `cfg.targetFreq = 7e9`, `cfg.sigma = 3e9` with `cfg.nbands = 10` and `cfg.bounds.r = [100 250]` still leaves the surrogate working — 20 % of a 3969-design scan score nonzero, best fitness 0.0515 — but the optimum moves to `a = 1000`, `r = 250`, i.e. **pinned on both upper bounds**, versus an interior `a = 800, r = 200, w = 85, th = 312` at fitness 0.2427 under the shipped 13 GHz / 5 GHz. The cause is structural: surrogate frequencies scale as 1/a and the ladder is centred so that 13 GHz falls at a = 800, so a lower target can only be reached with a bigger cell and `a` runs to the ceiling. The loop is still fully exercised and the run is still valid as a *plumbing* test — but the `a` and `r` slices will look bound-limited, and that says nothing whatever about where the real COMSOL optimum lies.

---

## Read this before your first real run

**The default bounds do not contain your current design point.** `cfg.bounds` was taken from the grid ranges in `sweep_boomerang_code.m`, which predate the geometry now in `test_Boomerang.m` (`a=480, w=140, r=177, th=220` nm):

| variable | `cfg.bounds` default | `test_Boomerang.m` | |
|---|---|---|---|
| `a` | 600 – 1000 nm | 730 | inside ✓ |
| `w` | 50 – 120 nm | 125 | **above the range** |
| `r` | 150 – 250 nm | 300 | **above the range** |
| `th` | *fixed at `cfg.th` = 300 nm* | 220 | not searched |

So as shipped, the optimizer cannot reach — or even model — the region you are presumably most interested in. Decide deliberately which design space you want searched. To centre it on the current geometry:

```matlab
cfg.bounds.a  = [400  600];
cfg.bounds.r  = [140  210];
cfg.bounds.w  = [100  180];
cfg.th        = 220e-9;      % fixed, not a range
```

Whatever you choose, check the containment ceiling stays reachable across the box or candidates get pruned (see [Constraints](#constraints)). With the default `holeCentreFrac` = 0.4 that ceiling is ~379 nm at `a` = 730 nm — looser than the old centred-hole `sqrt(3)*a/4` = 316 nm, so the containment test binds less than it used to. **The filling-factor band is now the constraint that prunes**, by a wide margin; size the bounds against [its feasibility table](#filling-factor-constraint), not against containment.

---

## Unit cell geometry

Built by `buildBoomerangUnitCell.m` — the builder `runBands_2D` dispatches for `celltype = 'boomerang'`. (Note `buildBoomerangUnitCell_2D.m` exists but is *not* on this path.)

**The cell** is the primitive cell of a hexagonal (triangular) lattice: a rhombus of side `a` with a 60° interior angle, spanned by lattice vectors `a1 = (a, 0)` and `a2 = (a/2, a·√3/2)`. The cell centre sits at `(3a/4, a·√3/4)`. **`a` alone sets the cell footprint.**

**The hole** is a three-pointed star: three rectangular arms, each `w` wide and `r` long, radiating from a common centre at 120° spacing (θ = 90°, 210°, 330°). This tri-arm shape is what gives the cell its name.

⚠️ **The hole is no longer centred on the cell.** `resolveHoleCentreFrac.m` places it at `f·(a1 + a2)` with `f` = `P.holeCentreFrac`, **default 0.4** — the centroid is `f` = 0.5. Sliding down the diagonal trades clearance from the two down-pointing arms, which have room to spare, to the single up-pointing arm, which is what binds: max `r` before the hole crosses the cell boundary goes from **316 nm to ~379 nm** at `a` = 730 nm. This is a translation of the motif inside a periodic cell, so the crystal it tiles into — and therefore the band structure — is unchanged. Set `P.holeCentreFrac = 0.5` to restore the centred geometry.

```
              arm 1 (90 deg)
                   |
                   |
                   O   <- cell centre, (3a/4, a*sqrt(3)/4)
                  / \
                 /   \
          arm 2 /     \ arm 3
       (210 deg)       (330 deg)
```

| `P` field | What it actually is |
|---|---|
| `a` | Lattice constant; side of the rhombic cell |
| `w` | Hole **arm width** — the narrowest etched feature |
| `r` | Hole **arm length**, cell centre to arm tip |
| `th` | **Full** slab thickness in z |
| `r1` | Fillet radius at the three **inner** corners, where the arms meet near the centre |
| `r2` | Fillet radius at the three **outer** arm tips |

⚠️ Comments in several other scripts in this directory label `w` as "unit cell width (along x)" and `r` as "unit cell height (along y)". **Both are wrong** — they are hole dimensions, not cell dimensions. Inherited `r1`/`r2` comments describing a "cross" or "inner block" belong to the `'cross'`/`'hollow'`/`'solid'` cell types and do not apply here. `test_Boomerang.m` and `sweep_boomerang_code.m` have since been corrected.

On `th` and symmetry: because `P.mbevenz` is nonzero, the builder subtracts the lower half of the slab and meshes only `z ∈ [0, th/2]` against a mirror plane at `z = 0`. `th` remains the full physical thickness; the mesh covers half of it.

---

## The objective

### The fitness function

For a design $\mathbf{x} = (a,\, r,\, w)$ at the fixed thickness `cfg.th`, `solveBands` returns a set of complete mechanical bandgaps. Index them by $k$, and let gap $k$ have lower and upper edges $f_k^-$ and $f_k^+$. `findGaps` reports each gap as a mid-gap frequency and a width:

$$\Omega_k \;=\; \frac{f_k^+ + f_k^-}{2}, \qquad \Delta_k \;=\; f_k^+ - f_k^-$$

Each gap is scored by its **fractional gap width** times a **Gaussian frequency penalty**:

$$\eta_k \;=\; \frac{\Delta_k}{\Omega_k} \;=\; \frac{2\,(f_k^+ - f_k^-)}{f_k^+ + f_k^-}, \qquad p_k \;=\; \exp\!\left[-\left(\frac{f_\mathrm{target} - \Omega_k}{\sigma}\right)^{\!2}\right]$$

The **fitness** is the best score over all admissible gaps, and since `bayesopt` minimizes, the **objective** is its negation:

$$\boxed{\;F(\mathbf{x}) \;=\; \max_{k \in \mathcal{G}(\mathbf{x})} \; \frac{\Delta_k}{\Omega_k} \cdot \exp\!\left[-\left(\frac{f_\mathrm{target} - \Omega_k}{\sigma}\right)^{\!2}\right] \;}$$

$$\text{objective}(\mathbf{x}) \;=\; -F(\mathbf{x})$$

where $\mathcal{G}(\mathbf{x}) = \\{\, k : \Omega_k > 0 \ \wedge\ \Delta_k > 0 \,\\}$ is the set of admissible complete gaps, and $F(\mathbf{x}) = 0$ by definition when $\mathcal{G}(\mathbf{x}) = \varnothing$.

In plain text, for anyone reading this file unrendered:

```
eta_k     = gapSize(k) / midGap(k)                                  % fractional gap width
p_k       = exp( -((f_target - midGap(k)) / sigma)^2 )              % frequency penalty
F         = max_k ( eta_k * p_k )                                   % fitness,  F >= 0
objective = -F                                                      % bayesopt minimizes
```

### Symbols

| symbol | code | meaning |
|---|---|---|
| $a,\ r,\ w$ | `x.a`, `x.r`, `x.w` | Design variables [integer nm] |
| $t_h$ | `cfg.th` | Slab thickness — **fixed, not a design variable** |
| $f_k^\pm$ | — | Lower / upper edge of gap $k$ [Hz] |
| $\Omega_k$ | `gapData.midGap(k)` | Mid-gap frequency of gap $k$ [Hz] |
| $\Delta_k$ | `gapData.gapSize(k)` | Width of gap $k$ [Hz] |
| $\eta_k$ | `gapRatios(k)` | Fractional gap width, dimensionless |
| $p_k$ | `penalties(k)` | Gaussian frequency penalty, $p_k \in (0,\,1]$ |
| $f_\mathrm{target}$ | `cfg.targetFreq` | Target mid-gap frequency [Hz], **currently 7 GHz** |
| $\sigma$ | `cfg.sigma` | Penalty width [Hz], **currently 3 GHz** |
| $F$ | `fitness` | Fitness, maximised |
| $-F$ | `objective` | What `bayesopt` minimizes |

### Properties worth knowing

- **$F \geq 0$ always**, since $\eta_k > 0$ and $p_k > 0$ on $\mathcal{G}$. So `objective` $\leq 0$, and `objective = 0` is the worst attainable value.
- **$p_k \leq 1$, with equality iff $\Omega_k = f_\mathrm{target}$.** The penalty can only ever discount the fractional gap width, never inflate it — so $F \leq \max_k \eta_k$, and $F = \eta_k$ exactly when gap $k$ is centred on the target.
- **$\eta_k$ is the standard fractional bandwidth** $2(f^+ - f^-)/(f^+ + f^-)$, so it is scale-free: two geometrically similar cells differing only in overall scale have the same $\eta$ but different $\Omega$. The penalty term is what breaks that degeneracy and pins down an absolute frequency.
- **$\sigma$ sets how far off-target a gap may sit before it stops counting.** At $|f_\mathrm{target} - \Omega_k| = \sigma$ the score is already down by $e^{-1} \approx 0.37$; at $2\sigma$ by $e^{-4} \approx 0.018$. With the defaults ($f_\mathrm{target} = 13$ GHz, $\sigma = 5$ GHz), a gap centred at 23 GHz retains under 2 % of its fractional width.
- **This is the same functional form as `optimization_client.m`** (`mech_cont = mGap/mFreq*freq_penalty; F = -1*mech_cont`). What changed is only *which* gap enters the formula — see below.

Two factors, then: the **fractional gap width** $\eta_k$, which is what you actually want maximised, and a **Gaussian penalty** $p_k$ pulling the mid-gap frequency toward `cfg.targetFreq` with width `cfg.sigma`.

Every complete gap returned by `findGaps` is scored and the best is kept. This deliberately replaces the gap-*selection* step in `optimization_client.m`, which had two defects:

```matlab
gap_ind = find(abs(target_freq-mFreqs) < mGaps);          % can match SEVERAL gaps
if isempty(gap_ind)
    gap_ind = find(min(abs(target_freq-mFreqs) - mGaps/2));  % a no-op, not an argmin
end
```

The first line can match more than one gap, leaving `mGap`/`mFreq` as vectors and the fitness a vector. The second looks like an argmin but is not: `find(min(v))` evaluates the scalar minimum and returns `1` if it is nonzero, empty if it is exactly zero — so it always picks gap 1 regardless of which gap is nearest the target. Scoring all gaps and taking the max removes the need to select at all.

### Return values and what they mean

| value | meaning |
|---|---|
| negative | A complete gap was found; more negative is better |
| `0` | Valid solve, but **no usable complete gap** — the worst real value, since fitness is non-negative by construction |
| `NaN` | A genuine solver **failure** (exception from `solveBands`). Returned deliberately so `bayesopt` records an error point rather than learning the region is merely mediocre |

The `status` field distinguishes `target-in-gap` (the target frequency falls inside the winning gap) from `nearest-gap` (it does not), mirroring the message `optimization_client.m` printed.

---

## Constraints

All five are deterministic and enforced through `XConstraintFcn`, so infeasible candidates are pruned **before** any COMSOL time is spent — as opposed to being evaluated and then penalised, which also distorts the surrogate.

1. **Minimum feature size:** `w >= cfg.minFeatureNm` (default 50 nm). For the tri-arm hole the narrowest feature is simply the arm width, since that is an etched slit.

2. **Arms stay inside the cell** — now **measured, not analytic.** This used to be `r < sqrt(3)*a/4`, which is the containment limit for a hole sitting on the cell *centroid*. That stopped being the geometry the builder produces when `resolveHoleCentreFrac.m` introduced a default **0.4** diagonal offset (the centroid is `0.5`), so the test is now `calcFillingFactor`'s `armsOverhang` flag — it compares hole area before and after the clip to the cell, which is exact for any hole position and stays correct if the offset is retuned.

   The offset is not cosmetic: it raises the largest usable `r` from ~316 nm to ~379 nm at `a` = 730 nm, against a physical merge limit of ~400 nm. See [`resolveHoleCentreFrac.m`](resolveHoleCentreFrac.m).

3. **Filling factor in a band:** `|ff - cfg.fillingFactor| <= cfg.fillingFactorTol`, where `ff = area(air) / area(dielectric)` from [`calcFillingFactor.m`](calcFillingFactor.m) — the same polygons `buildBoomerangUnitCell` hands COMSOL, so the constraint and the geometry cannot disagree. Set `cfg.fillingFactor = []` to disable.

   **Why a band and not an equality.** `a`, `r`, `w` live on an integer-nm grid, so the set where the ratio hits a target *exactly* has measure zero — every candidate would be pruned. The tolerance turns the equality into a thin feasible shell: roughly two-dimensional inside a three-dimensional box, which is the point. Combined with fixed `th`, the optimizer searches ~2 free directions instead of 4.

   **Why it is measured rather than computed from a formula.** The three arms overlap at the hole centre, so the naive `3*w*r` overstates the air area by about **6%** at the current geometry (99 000 vs 93 600 nm² at `w`=110, `r`=300 nm) — and the error varies nonlinearly with `w/r`, so it cannot be absorbed into a constant.

   **Cost.** This test calls `calcFillingFactor` with `'FeatureSizes',false`, skipping the O(n²) wall measurement. The areas, the filling factor and `armsOverhang` all survive the fast path.

4. **Minimum solid feature:** `minSolidFeature >= cfg.minSolidFeatureNm` (default 50 nm). Test 1 covers the *etched* side — the narrowest slit, which is just `w`. This is the *dielectric* side: the thinnest wall left standing, running between this cell's hole and a **neighbouring cell's**. It cannot be read off `a`, `r`, `w` — the wall does not exist until the lattice is applied — so it is measured as the closest approach between the hole boundary and its six nearest translates.

   ⚠️ **Over the shipped bounds this never binds.** Measured worst corner:

   | `a` | `r` | `w` | wall | vs 50 nm |
   |---|---|---|---|---|
   | 600 | 250 | 120 | 107.0 nm | pass |
   | 600 | 250 | 50 | 142.0 nm | pass |
   | 1000 | 250 | 120 | 507.0 nm | pass |
   | *730* | *300* | *125* (current design) | *147.9 nm* | *pass* |

   So today it is a safety net, not a constraint shaping the search — it becomes live if the bounds widen or `r` is pushed toward the containment limit. Set `cfg.minSolidFeatureNm = 0` to skip it **and its cost**.

5. **Hole-to-cell clearance:** `holeToCellMargin >= cfg.holeEdgeMarginNm` (default **0**, i.e. a no-op). Test 2 is already an exact non-intersection test, so this only adds a *margin*. It is the constraint that ties `r` and `w` **together**: the farthest point of the hole sits at `hypot(w/2, r)` from the hole centre, so fattening an arm spends edge clearance exactly as lengthening one does, and neither variable alone expresses the limit.

**Ordering is load-bearing.** Tests run cheapest and most-selective first, and 4–5 — the only ones needing the expensive measurement — run *last*, on rows that already passed the filling-factor band. Since that band admits a few percent of the box, the O(n²) work runs on a few percent of candidates instead of all of them. Without that ordering the constraint would be unusable inside a function `bayesopt` calls on thousands of rows per iteration.

`boomerangFabConstraint` is **vectorized over a multi-row table**, as `bayesopt` requires.

On exactness: test 1 compares in **integer nm**, so a design sitting exactly on the arm-width limit is not decided by round-off. Tests 4 and 5 cannot — they compare a *measured* length in metres against an nm threshold, so a design sitting exactly on those limits is decided by floating-point. That is acceptable because those limits are process guidance rather than hard cliffs, but do not read `minSolidFeature = 50.0` as reliably feasible.

### On `a - r`

The `min(a - r, ...)` fabrication proxy used in `boomerang_optimize_sweep_diamond.m` is **deliberately not reproduced here** — it has no geometric meaning for this shape. The real quantity is the wall between neighbouring holes, which is now measured directly as constraint 4's `minSolidFeature`; `a - r` is not a lower bound on it, not proportional to it, and not even monotone in the same direction as `w` changes, since it ignores `w` entirely.

`√3a/4 - r` is the other tempting expression, but that is only the gap to the cell *boundary* — material continues past it into the neighbouring cell, so it is not a feature either. It is also no longer the containment limit, since the hole is not centred; see constraint 2.

> **Superseded numbers.** An earlier version of this section quoted a ~161 nm ligament for the then-current design and claimed the ligament never drops below ~210 nm over the bounds. Re-measured with `minSolidFeature` over the present bounds, the tightest corner (`a`=600, `r`=250, `w`=120) gives **107 nm** — so the ~210 nm floor was too optimistic. I could not reproduce how the original figures were obtained; treat the constraint-4 table as authoritative and these as withdrawn.

---

## Configuration reference

All settings live in the `cfg` struct at the top of the script.

### Solver backend / dry run

The first block in `cfg`, because it is the most consequential switch in the file. See [Dry-run mode](#dry-run-mode) for the full story.

| field | default | meaning |
|---|---|---|
| `cfg.solverBackend` | `'comsol'` | `'comsol'` \| `'surrogate'` \| `'stub'`. Anything else is an **error**, checked at configuration time and again in the dispatcher |
| `cfg.isDryRun` | *derived* | `~strcmp(cfg.solverBackend,'comsol')`. Single source of truth; do not set by hand |
| `cfg.dryRunDelay` | `0` | Artificial seconds per evaluation, cheap backends only. `0.5`–`2` to watch the live plots at human speed |
| `cfg.dryRunFailEvery` | `0` | `0` = off. `N` > 0 makes any design with `mod(a+r+w+th, N) == 0` report a simulated solver failure. Keyed on the design, not a counter, so `IsObjectiveDeterministic` still holds |
| `cfg.dryRunSaveBands` | `1` | `1` writes the synthetic `ds` to a `_bds.mat` under the dry-run folder, which is what exercises the cache-hit branch and `loadCachedBandData`. `0` touches nothing but the log, and the visualization then degrades to its `band-data-unavailable` path |
| `cfg.dryRunPrefname` | `'DRYRUN'` | Filename prefix stamped onto synthetic band data. Applied by hand rather than left to `solveBands`' `P.prefname` — see guard 2 above |
| `cfg.filePrefix` | *derived* | `bayesopt_boomerang`, or `bayesopt_boomerang_DRYRUN` in a dry run. Used for the log, checkpoint, results `.mat` and all four figures |

### Objective

| field | default | meaning |
|---|---|---|
| `cfg.targetFreq` | `7e9` | Target mechanical mid-gap frequency [Hz]. Was 13e9; the surrogate is still tuned for 13 GHz, so see the retargeting note under [what the surrogate computes](#what-the-surrogate-actually-computes) |
| `cfg.sigma` | `3e9` | Width of the Gaussian frequency penalty [Hz] |

### Fabrication

| field | default | meaning |
|---|---|---|
| `cfg.minFeatureNm` | `50` | Minimum **etched** linewidth = arm width `w` [nm]. Integer nm so the comparison is exact |
| `cfg.minSolidFeatureNm` | `50` | Minimum **solid** feature [nm] — thinnest dielectric wall between neighbouring holes. `0` skips the check and the expensive measurement it needs. Does not bind over the shipped bounds; see [Constraints](#constraints) |
| `cfg.holeEdgeMarginNm` | `0` | Extra clearance demanded between hole and cell edge [nm], on top of the exact non-intersection test. `0` = no-op. Ties `r` and `w` together |

### Search space (integer nm)

| field | default |
|---|---|
| `cfg.bounds.a` | `[600 1000]` |
| `cfg.bounds.r` | `[100 250]` |
| `cfg.bounds.w` | `[50 120]` |

`cfg.bounds.th` is **gone** — `th` is no longer searched. See [the caveat above](#read-this-before-your-first-real-run) — these do not contain the current design point.

### Fixed geometry

| field | default | meaning |
|---|---|---|
| `cfg.th` | `300e-9` | **Full slab thickness [m]. Fixed, not searched.** Set it to whatever thickness the process actually delivers — there is no value in optimizing a dimension you cannot choose |
| `cfg.r1` | `10e-9` | Fillet radius, inner corners (arms meet at centre) |
| `cfg.r2` | `10e-9` | Fillet radius, outer arm tips |

### Filling-factor constraint

| field | default | meaning |
|---|---|---|
| `cfg.fillingFactor` | `0.25` | Target `area(air)/area(dielectric)`. `[]` disables the constraint entirely |
| `cfg.fillingFactorTol` | `0.01` | Accept `\|ff − target\| <= tol`. Too tight and everything is pruned; see the scan below |
| `cfg.fillingFactorMinFeasible` | `0.02` | Feasible fraction below which the startup scan warns. Zero feasible is always an error |

**A startup feasibility scan runs before any solve.** It scores a 12³ grid over the bounds through the *same* constraint function `bayesopt` will use, and reports what fraction survives. Zero → **error**, study not started. Below `cfg.fillingFactorMinFeasible` → **warning**.

That check exists because the failure it catches is silent and expensive: `bayesopt` never reports "your constraint pruned everything" — it keeps drawing candidates, finds almost none admissible, and either stalls or spends the whole budget in a sliver of the box.

**Choose the target with the bounds in mind.** Measured over the shipped bounds (`a`∈[600,1000], `r`∈[100,250], `w`∈[50,120] nm, `holeCentreFrac` = 0.4; 19 065 grid points, all of which pass containment):

| statistic | filling factor |
|---|---|
| range | 0.016 – 0.368 |
| 10th / 25th percentile | 0.039 / 0.053 |
| median | **0.077** |
| 75th / 90th percentile | 0.111 / 0.156 |

and the resulting feasible fractions:

| target | ±0.005 | ±0.01 | ±0.02 |
|---|---|---|---|
| 0.10 | 6.6% | 13.3% | 26.4% |
| 0.15 | 2.3% | 4.7% | 9.5% |
| 0.20 | 0.9% | 1.7% | 3.6% |
| 0.25 | 0.3% | **0.6%** | 1.3% |

⚠️ The shipped default of **0.25 ± 0.01 leaves 0.6% of the box** — below `cfg.fillingFactorMinFeasible`, so **expect the tight-feasibility warning on first run.** The box is mostly low-fill: its median is 0.077, a factor of three under the target. The current `test_Boomerang.m` geometry (`a`=576, `w`=168, `r`=195 nm) sits at ff = **0.427**, higher still — and outside the bounds on both `a` and `w`, so the optimizer cannot reach it at all.

Either move `cfg.bounds` toward the shell you care about, widen `cfg.fillingFactorTol`, or drop the target toward the box median. A target of 0.10 ± 0.01 leaves 13% feasible and needs no other change.

### Solver fidelity

Kept identical to `sweep_boomerang_code.m` so results are comparable with the existing sweeps.

| field | default | meaning |
|---|---|---|
| `cfg.kpts` | `9` | k-points **excluding** Γ. The solve covers `3*kpts` points on the Γ–M–K–Γ circuit |
| `cfg.nbands` | `10` | Bands per k-point. Must be high enough to bracket the gap you care about |
| `cfg.meshSize` | `4` | COMSOL `autoMeshSize` level — **higher means coarser.** `test_Boomerang.m` uses 3, which is *finer*, so frequencies are not directly comparable between the two |
| `cfg.maxDof` | `3e6` | DOF cap. `runBands_2D` coarsens the mesh in a loop until the estimate falls below this, so it bounds solve time rather than erroring |

### Optimizer budget

| field | default | meaning |
|---|---|---|
| `cfg.maxEvaluations` | `40` | Total design points `bayesopt` may evaluate (× 2 sectors = COMSOL runs) |
| `cfg.numSeedPoints` | `8` | Random points evaluated before the GP takes over |

Other `bayesopt` options are set inline: `'expected-improvement-plus'` acquisition, and `'IsObjectiveDeterministic', true` (a COMSOL solve is repeatable, so the GP need not model observation noise).

### I/O and plotting

| field | default | meaning |
|---|---|---|
| `cfg.datLoc` | `test/boomerang_bayesopt/<mmddyyyy>/` (host separators) | Output folder, built with `fullfile` — see [Cross-platform paths](#cross-platform-paths). **The trailing separator is required.** A dry run gets `DRYRUN_<backend>_<mmddyyyy>/` instead |
| `cfg.plotgeom` | `0` | 1 to plot geometry every evaluation (slow, noisy) |
| `cfg.savebndplot` | `1` | 1 to save a band diagram per evaluation |
| `cfg.closeSolveFigures` | `1` | Close figures the solve opened, keeping the `bayesopt` live plots alive |

That last option exists because a plain `close all` would also destroy the `bayesopt` plot windows. Instead the figure list is differenced against a snapshot taken before each solve, so only figures the solve created get closed.

### Figures

| field | default | meaning |
|---|---|---|
| `cfg.makeSummaryFigures` | `1` | Master switch for the whole post-run [visualization](#visualization) |
| `cfg.figResolution` | `150` | PNG export resolution [dpi], matching the Python scripts |
| `cfg.figNPeriods` | `3` | Lattice periods tiled in the geometry panel. `1` draws the bare cell; ≥2 makes the inter-hole ligament visible |
| `cfg.closeSummaryFigures` | `0` | `0` leaves the saved figures on screen; `1` closes **only** the handles it created |

---

## Outputs

Everything lands under `cfg.datLoc`. `<prefix>` below is `cfg.filePrefix`: `bayesopt_boomerang` for a real study, `bayesopt_boomerang_DRYRUN` for a [dry run](#dry-run-mode).

| file | contents |
|---|---|
| `<fileBase>_bds.mat` | Per-evaluation band structure `ds` struct, written by `solveBands`. Also the cache — see below |
| `<fileBase>_fullBands.png` / `.fig` | Band diagram per evaluation, when `cfg.savebndplot = 1`. Real runs only — the cheap backends never call `solveBands` |
| `<prefix>_log.txt` | One tab-separated row per evaluation |
| `<prefix>_state.mat` | Checkpoint of the `BayesianOptimization` object, rewritten every iteration |
| `<prefix>_results.mat` | Final `results`, `cfg`, and `xBest` |
| `<prefix>_summary.png` / `.fig` | Composite 3×4 figure — see [Visualization](#visualization) |
| `<prefix>_geometry.png` / `.fig` | Standalone best-cell geometry, tiled over `cfg.figNPeriods` |
| `<prefix>_bestbands.png` / `.fig` | Standalone band structure of the best design, gaps shaded |
| `<prefix>_progress.png` / `.fig` | Standalone convergence trace + per-variable design slices |
| `DRYRUN_README.txt` | **Dry runs only.** Plain-text warning that everything in the folder is synthetic |

`<fileBase>` is e.g. `boomerang_a_700nm_r_262nmw_99nm_th_300nm_r1_10nm_r2_10nm_`. The script sets `P.fileBase` explicitly, reproducing byte-for-byte the string `solveBands` builds for `celltype = 'boomerang'` — including its missing `_` after the `r` field. That is intentional: it lets the script predict the cache path, and keeps filenames interchangeable with data already produced by the sweep scripts.

In a dry run `<fileBase>` additionally gains a `DRYRUN_` prefix and the whole folder changes, so nothing here can collide with a real study — see [How cache isolation is enforced](#how-cache-isolation-is-enforced).

### Log columns

`<prefix>_log.txt` is written and closed once per evaluation rather than buffered, so a run killed mid-study still leaves a complete record.

| column | notes |
|---|---|
| `a_nm`, `r_nm`, `w_nm` | Design point |
| `th_nm` | **Constant** — `cfg.th`, no longer searched. The column is kept so the 14-column format and any existing `readtable` call still work |
| `midGap_GHz`, `gapSize_GHz` | Winning gap |
| `gapRatio` | `gapSize/midGap` |
| `penalty` | Gaussian frequency penalty, 0–1 |
| `fitness` | `gapRatio * penalty` |
| `objective` | `-fitness` — what `bayesopt` sees |
| `cached` | 1 if the band structure was reloaded from an existing `.mat` |
| `evalTime_min` | Wall-clock minutes for this evaluation |
| `status` | `target-in-gap`, `nearest-gap`, `no-complete-gap`, or `solver-error` |
| `backend` | `comsol` for a real solve; `surrogate-SYNTHETIC` / `stub-SYNTHETIC` for a [dry run](#dry-run-mode) |

Load it with `readtable('<prefix>_log.txt')` — 14 columns.

The `backend` column is appended last, so a log written before the column existed still lines up for its first 13 fields. A dry run writes to a different folder anyway, so the column is not what keeps the two apart — but a row that has been copied, pasted or `readtable`'d out of its folder has lost every other clue, and a table of gap ratios with no provenance is precisely the artifact that gets believed.

---

## Cross-platform paths

Every path in this script is built with `fullfile`, never by pasting a separator in by hand, so the same file produces a proper nested directory on Windows, macOS and Linux alike:

```matlab
cfg.datLoc  = [fullfile('.','test','boomerang_bayesopt',datedFolder), filesep];
cfg.logPath = fullfile(cfg.datLoc,[cfg.filePrefix,'_log.txt']);
```

This matters because the rest of this directory hard-codes `'.\test\...'`, and that form is only correct on Windows. On macOS and Linux a backslash is an ordinary filename character rather than a separator, so those scripts create a **single file literally named** `test\boomerang_sweep\08132026\...` instead of a folder tree — and that name cannot even be represented on Windows, so the artifacts stop being portable in both directions. `fullfile` emits `filesep` for the host and collapses duplicate separators.

**On Windows the result is byte-identical to the old hard-coded literal** (`.\test\boomerang_bayesopt\<date>\`), which is asserted in the verification, so nothing about an existing Windows workflow changes.

Two deliberate exceptions:

- **`cfg.datLoc` keeps a trailing separator** (a `filesep`, not a literal `'\'`), because `solveBands` needs one — see [quirk 2](#solvebands-quirks-this-script-works-around).
- **Extensions are still appended by concatenation** (`[pathNoExt '.png']`). That is a suffix, not a path join, so `fullfile` would be wrong there.

> **The sibling scripts have not been converted.** `test_Boomerang.m`, `sweep_boomerang_code.m` and the other `test_*`/`sweep_*` scripts still hard-code `'.\test\...'`, so their output is still Windows-only. Only `bayesopt_boomerang.m` was in scope here.

Note that `runBands_2D.m` independently normalises `P.datLoc` with `strrep(...,'\',filesep)` before creating directories, while `solveBands.m` does not — which is why, before this change, a macOS run scattered its band diagrams into a real directory tree and its `.mat` files into a backslash-named file beside it.

---

## Visualization

After the study finishes, the script draws a **composite 3×4 figure** plus three standalone figures, modelled on the multi-panel characterization figure in `python-scripts/scripts/run_opt_comsol.py`.

The composite layout:

| row | contents |
|---|---|
| 1 | Best-cell **geometry** (2 tiles, tiled over `cfg.figNPeriods` periods) \| **band structure** of the best design (2 tiles, complete gaps shaded) |
| 2 | **Convergence** trace (2 tiles) \| **summary** text panel (2 tiles, monospace) |
| 3 | **Design slices** — fitness vs `a`, `r`, `w`, one tile each, with the search bounds drawn. The fourth tile is now **empty**: `drawDesignSpaceRow` reads variable names off `XTrace` rather than hard-coding them, so dropping `th` needs no change there, but the layout still reserves four tiles |

Notes on reading these:

- Everything is plotted as **fitness** (= `-objective`) so up is better, matching the sign convention you actually care about. The axis labels say so.
- The **design slices** exist to show whether the optimizer pinned a variable against a bound. If the best point sits on a bound, the bound — not the physics — is setting your design, and the box should be widened.
- Errored evaluations (`NaN`) are marked with a red ✗ on the convergence panel rather than silently dropped.
- The band panel marks the target frequency and the specific mid-gap the fitness scored. With several complete gaps shaded it is otherwise ambiguous which one produced the number.
- The y-axis is extended to keep the target line on screen even when the solved bands stop below it, with an explicit note in that case — otherwise the marker vanishes in exactly the situation where it matters most.
- The geometry panel **omits the `r1`/`r2` fillets** (noted in grey inside the axes). It is drawn from `polyshape` in pure MATLAB, so it needs no COMSOL and costs nothing.

Band data is reloaded from the best design's cached `_bds.mat`. The whole section is **best-effort**: it runs *after* `bayesopt_boomerang_results.mat` is written, and it is wrapped at three levels (the block, each figure, each panel), so a plotting failure can only ever cost you a panel — never a finished multi-hour study. Missing cache, a cache-hit stub with no `.full`, a gapless result, and an all-`NaN` trace were all tested and each degrades to a warning plus a labelled empty panel.

It never calls a bare `close all`, which would destroy the live `bayesopt` plot windows; only figure handles it created are closed, and only when `cfg.closeSummaryFigures = 1`.

In a [dry run](#dry-run-mode) every figure gains a red banner line, and the summary text panel drops its blank separator lines to make room — the panel's 21 lines fill its tile exactly, and a 22nd is clipped by the tile below rather than scaled, landing on the design-slice titles. If you add a line to that panel, re-render and look at the PNG.

---

## Resuming an interrupted study

The `BayesianOptimization` object is checkpointed after **every** iteration, because losing a partly finished study to a dropped LiveLink connection is expensive at these evaluation costs.

```matlab
S = load(fullfile('test','boomerang_bayesopt','<date>','bayesopt_boomerang_state.mat'));
results = resume(S.results, 'MaxObjectiveEvaluations', 20);
```

To extend a study that finished cleanly, `resume` the in-memory object directly:

```matlab
results = resume(results, 'MaxObjectiveEvaluations', 20);
```

Note that `resume` continues with the surrogate already fitted — it does not re-spend seed points.

⚠️ A checkpoint written **before** the dry-run option existed cannot be resumed: `resume` re-resolves the stored objective handle against the current file, so the old `cfg` (which has no `solverBackend` field) meets the new dispatcher. You get an explicit error saying so. Re-run the script instead — it rebuilds `cfg` and the handle, and the existing `_bds.mat` files under `cfg.datLoc` are reused, so no solve time is lost.

---

## How caching works

`solveBands` **skips the solve entirely** when `[datLoc fileBase '_bds.mat']` already exists. This script leans on that deliberately:

- Re-running an interrupted study re-uses everything already solved.
- Existing sweep data under the same `datLoc` is picked up for free, since the filenames match.

**This is why the design variables are declared as integer nanometres rather than continuous metres.** `solveBands` names its files by rounding every dimension to whole nm (`'%.0f'`). With continuous variables, many distinct GP query points would alias onto one cached result, silently feeding the surrogate stale data for design points it never actually evaluated. On an integer-nm grid the rounding is exact, so a repeated point is a genuine cache hit.

The flip side: **editing physics settings without changing geometry will silently reuse old results.** Clear the dated folder — or point `cfg.datLoc` somewhere new — whenever you change `kpts`, `nbands`, `meshSize`, or the symmetry settings.

This filename-keyed cache is also the reason a dry run is dangerous if left unguarded, and why four separate guards keep synthetic band data out of it — see [How cache isolation is enforced](#how-cache-isolation-is-enforced). Note the contrast with the Python pipeline, which sidesteps the problem by folding the backend into the cache key itself (`cid = _hash_u(u, (optical_backend, mech_backend))` in `objective.py`); here the key is a filename that must stay byte-compatible with the sweep scripts, so isolation is enforced around the cache rather than inside it.

---

## `solveBands` quirks this script works around

Recorded here because they are easy to trip over again.

1. **Two different return shapes.** A fresh solve returns `ds` with a `.full` field, but a cache hit prints `Data folder exists in working directory` and returns a stub with only empty `.sym`/`.asym`. Reading `ds.full` off that stub throws `Unrecognized field name` — which over an optimization run, where revisiting a design point is routine, would abort the whole study. `solveBoomerangBands` detects this and reloads the cached `.mat` instead.

2. **`P.datLoc` needs its trailing separator.** `solveBands` normalises a separator into a local variable but then writes the `.mat` using the raw `P.datLoc`, so a missing separator drops output into the parent folder under a mangled name. This is why `cfg.datLoc` keeps a trailing `filesep` even though every other path here is built with `fullfile`.

6. **`solveBands` decides its own cache hit with `strcmp(P.datLoc(end),'\')`** — a hard-coded backslash. On macOS and Linux that test fails for a correctly-formed path, so it appends a literal backslash to the path it then uses for its `dir()` probe and `mkdir`, producing a stray directory named `\` and a probe that can never match the file it just wrote. This script therefore answers the cache question itself before calling `solveBands`, which makes caching behave identically on all three platforms; on Windows the only difference is that one no-op call into `solveBands` is skipped.

3. **`P.savedat` must stay `1`.** It is what writes the `.mat`, and therefore what makes caching work at all.

4. **`TwoSymPlanes` is set to `0`, deliberately.** On the 2D path `runBands_2D` applies a Floquet periodic BC in y and reads `P.mbeveny` without ever using it, so only `mbevenz` changes the problem posed. With `TwoSymPlanes = 1`, `solveBands` runs four sectors that collapse to two distinct solves run twice each — double the cost, and `full.F` then holds every band twice, making `findGaps` report every complete gap twice over. Two sectors (even/odd about z) is already the complete set. `test_Boomerang.m` now also sets `0`.

   ⚠️ That combination exposed a **bug in `solveBands.m`**: its `bandStruct_2D` plotting branch referenced `symy_symz` and friends unconditionally, but those exist only on the `TwoSymPlanes = 1` path, so a `TwoSymPlanes = 0` run died with `Unrecognized function or variable 'symy_symz'` before drawing anything. Fixed — the branch now collects whichever sectors were actually solved. This script sets `savebndplot = 1`, so it would have hit the same wall.

5. **`P.bandStruct_2D` must stay `1`.** `runBands` (the `0` path) has no `'boomerang'` branch in its celltype dispatch — it handles only `boomerang_strip_v2` and `boomerang_lower`.

---

## Local function reference

| function | role |
|---|---|
| `boomerangFabConstraint` | Vectorized deterministic feasibility test on a candidate table |
| `boomerangObjective` | Evaluate one design point and score it; returns `-fitness` |
| `boomerangParams` | Build the `P` struct for one design point, ported from `sweep_boomerang_thickness`; applies the `DRYRUN` filename prefix |
| `solveBoomerangBands` | **Dispatcher** on `cfg.solverBackend` — the single seam between the loop and whatever stands in for the physics. Errors on an unknown backend |
| `solveBandsViaComsol` | The real path: call `solveBands` and always return a usable gap struct, handling the cache-hit stub |
| `closeNewFigures` | Close only the figures a solve opened, preserving `bayesopt` plots |
| `gapFitness` | Score every complete gap against the target, keep the best |
| `initIterationLog` | Create the log with its header row |
| `logIteration` | Append one evaluation, flushed immediately |
| `logBackendLabel` | Value for the log's `backend` column |
| `checkpointState` | `OutputFcn` saving the optimizer state every iteration |

[Dry-run backends](#dry-run-mode) — inert unless `cfg.solverBackend` is a cheap tier, except for the provenance guard, which a real run calls precisely so it can refuse synthetic data:

| function | role |
|---|---|
| `solveBandsViaSurrogate` | Cheap tier 1: analytic fake bands, walking the same cache/save/return path as the real solve |
| `solveBandsViaStub` | Cheap tier 2: no bands at all, every evaluation reported as a failure |
| `surrogateBoomerangBands` | The analytic band-structure generator. **Not physics** — see [what it computes](#what-the-surrogate-actually-computes) |
| `simulatedSolverFailure` | Deterministic pseudo-failure predicate, keyed on the design |
| `assertKnownBackend` | Reject an unrecognised `cfg.solverBackend`, loudly |
| `formatBackendForError` | Describe whatever was found in `cfg.solverBackend`, without assuming it is printable |
| `isSyntheticBandData` | True if a `ds` carries the dry-run provenance marker |
| `assertBandDataProvenance` | Refuse to mix synthetic and real band data — error one way, warning the other |
| `printDryRunBanner` | Boxed console notice, printed at the start *and* the end of the run |
| `writeDryRunMarker` | Write `DRYRUN_README.txt` into the output folder |
| `dryRunBannerText` | One-line figure banner, or `{}` outside a dry run |
| `withDryRunHeadline` | Prefix a figure headline with the banner and grow its reserved strip |
| `dryRunHeadlineColor` | Red in a dry run, `[]` (no opinion) otherwise |

Visualization (all best-effort, none on the optimization path):

| function | role |
|---|---|
| `visualizeBestDesign` | Entry point; builds and saves all four figures |
| `buildCompositeFigure` | Assembles the 3×4 composite |
| `drawBoomerangCell` | Draws the rhombic cell minus the tri-arm hole, tiled, via `polyshape` |
| `plotBestBands` | Band structure with shaded complete gaps and reference lines |
| `plotBandSector` | Draws one symmetry sector's bands |
| `plotConvergenceTrace` | Best-so-far fitness plus per-evaluation points |
| `plotDesignSlice` | Fitness vs one design variable, with bounds |
| `drawDesignSpaceRow` | Lays out the four slices |
| `writeSummaryPanel` | Monospace text summary |
| `loadCachedBandData` | Reloads the best design's `_bds.mat` |
| `newSummaryFigure` | Creates a themed figure of a given size |
| `summaryFigureName` | Figure window title, tagged when the data behind it is synthetic |
| `addFigureHeadline` | Figure-level suptitle that cannot collide with axes titles; optional text colour |
| `saveFigurePair` | Writes `.png` + `.fig` |
| `tryPanel` | Wraps one panel so its failure cannot take down the figure |

---

## Tuning guidance

**`cfg.sigma`** controls how hard the frequency target is enforced. Too small and almost every design scores ~0, leaving the GP nothing to learn from; too large and the optimizer happily returns a wide gap at the wrong frequency. If early evaluations come back with `penalty` near zero across the board, widen it.

**`cfg.numSeedPoints`** should stay a reasonable fraction of `cfg.maxEvaluations` — with 3 variables, 8 seeds out of 40 is a sensible split, and one variable fewer than before means the same budget goes further. Raise it if the filling-factor scan warns that the feasible shell is thin, since seeds are drawn from the whole box and most will be rejected. Too few and the GP extrapolates from almost nothing; too many and you spend the budget on random search.

**`cfg.nbands`** must be large enough to bracket the gap of interest. If gaps go missing at higher frequency, raise it — but note that COMSOL solve cost grows with band count.

**`cfg.maxEvaluations`** is a hard stop, not a convergence criterion. Prefer a modest first run followed by `resume`, since that lets you inspect the log before committing more solve time.

**`cfg.fillingFactorTol`** is the knob that decides whether there is anything to search. Start from the [feasibility table](#filling-factor-constraint), and let the startup scan tell you rather than guessing — it is cheap and it runs before any solve. If the scan warns, raising `cfg.numSeedPoints` helps: seeds are drawn from the whole box, so a thin shell means most are rejected and the GP starts with very little.

**Do a dry run first.** `cfg.solverBackend = 'surrogate'` walks the whole loop in seconds, so every mistake that is not about physics — a bad bound, a constraint that prunes everything, a `datLoc` that cannot be written, a budget split that spends everything on seed points — surfaces before you spend a solve on it. Then `'stub'` for the failure paths, then `'comsol'`.

---

## Sibling script: `bayesopt_cross.m`

Bayesian optimization of the diamond **cross** unit cell for a complete mechanical bandgap. Same `bayesopt` machinery, same dry-run tiering, same checkpoint/resume story as `bayesopt_boomerang.m` — different geometry, a much smaller length scale, and a **closed-form** fabrication constraint instead of a measured one.

Its Nelder-Mead counterpart is `cross_optimize_sweep_diamond.m`; the two share `isCrossFabricable.m`, so a change to the fab rules moves both at once.

> **Status: exercised on the surrogate backend only.** `checkcode` is clean on `bayesopt_cross.m`, `cross_optimize_sweep_diamond.m` and `isCrossFabricable.m` (MATLAB R2026a, 0 messages each). `cfg.solverBackend = 'comsol'` has **never** been run from this script — `solveCrossBackend`'s `'comsol'` branch is a single `solveBands(P)` call and is untested end-to-end. Treat your first real run as the verification.

### What differs from `bayesopt_boomerang.m`

| | `bayesopt_boomerang.m` | `bayesopt_cross.m` |
|---|---|---|
| Cell | rhombic, tri-arm hole, off-centre | **square**, cross-shaped void, **centred** |
| Searched | `a`, `r`, `w` (3) | `a`, `h`, `w` (+ `th` if `cfg.fixTh = false`) |
| Length scale | 600-1000 nm cell | **120-600 nm** cell |
| Min feature | 50 nm | **10 nm** — an order of magnitude finer |
| Fab constraint | 5 tests, 3 of them **measured** by `calcFillingFactor` (polyshape, lattice translates) | 6 rules, **all closed form** — see [why](#why-closed-form-is-legitimate-here) |
| Filling-factor band | yes (`cfg.fillingFactor`) | **none** |
| Provenance guards | 4 | **3** (no `cfg.dryRunSaveBands`; the surrogate writes no `_bds.mat`, so guard 4 has nothing to protect) |
| Objective sign | `-fitness` | `-fitness` (**not** `-log10`, unlike `optimize_oblong_maxdef.m`) |
| Figures | 4 custom panels | none beyond `bayesopt`'s own `plotMinObjective` / `plotObjectiveModel` |
| Thickness | fixed at `cfg.th`, always | fixed **or** searched — `cfg.fixTh` |

### Cross cell geometry

⚠️ **The parameter names do not mean what the comments in `test_CrossUnitCell.m` say.** These were read off `buildCrossUnitCell.m` directly:

| symbol | meaning | source |
|---|---|---|
| `a` | square cell side — the lattice constant in **both** x and y | `:38`, `size [a a]` |
| `h` | **length** of each cross arm | `:43` `[h w]`, `:48` `[w h]` |
| `w` | **width** of each cross arm — *not* the slab thickness | same |
| `th` | slab thickness along z | `:33`, `:65` |
| `r1` | fillet radius applied via `disksel1` | `:137` |
| `r2` | fillet radius applied via `disksel2` | `:147` |

The compose formula is `'r_ucell-r1-r2'` (`:53`), so **the cross is subtracted**: the solid is a square slab with a cross-shaped void. In the xy plane the void is the union of two crossed bars,

```
horizontal arm :  |x| <= h/2 ,  |y| <= w/2
vertical   arm :  |x| <= w/2 ,  |y| <= h/2
```

Every fabrication rule below is therefore written on the **solid that survives**, or on the etched gap width — never on the arms as though they were solid.

<a name="quick-start-cross"></a>
### Quick start

```matlab
cd omc-comsol-chang            % so solveBands and friends are on the path

% 1. Debug the loop with no COMSOL at all (seconds):
%    cfg.solverBackend = 'surrogate';   <- the shipped default
run('bayesopt_cross.m')

% 2. Then edit line ~53-54 to
%    cfg.solverBackend = 'comsol';
%    and run the real study.
```

The shipped default is `'surrogate'`, deliberately: running this file as-is costs nothing and cannot produce a number anyone could mistake for physics. Switching to `'comsol'` is an explicit edit.

To extend a finished study:

```matlab
S = load(cfg.statePath);
results = resume(S.results, 'MaxObjectiveEvaluations', 20);
```

### Holding the thickness fixed

`cfg.fixTh` (default **`true`**, `cfg.thFixed = 250e-9`) drops `th` from the search:

- **`true`** — `th` is not an `optimizableVariable` at all; `cfg.bounds.th` is ignored and the study is 3-dimensional.
- **`false`** — `th` becomes a fourth integer-nm variable over `cfg.bounds.th`.

Fixing it is usually right, for the reason `bayesopt_boomerang.m:270-277` gives for doing the same: the thickness is set by whatever film the process delivers, so there is no point optimizing a dimension you cannot choose. With a 40-evaluation budget, three dimensions is also a materially easier surface for a GP than four.

Every consumer — the constraint function, the objective, the `P` builder, the log, the report — reads the thickness through the local **`thOf(t, cfg)`**, the single place that knows which mode the study is in. That is why adding the option did not require six separate branches, any one of which could have been missed and quietly let a "fixed" dimension start varying again.

`cross_optimize_sweep_diamond.m` has the same knob (`OPT.fixTh` / `OPT.thFixed`, where it also shortens the simplex from 5 vertices to 4). Set both the same way if you want the two optimizers searching the same space.

<a name="constraints-cross"></a>
### Constraints

All six live in `isCrossFabricable.m`, are **vectorized over a multi-row table**, and are enforced through `XConstraintFcn` — so an unfabricable candidate is pruned before the objective is called at all and never costs a solve. The objective re-checks the same function as belt-and-braces, for the case where someone calls it directly.

| # | rule | expression | binds when |
|---|---|---|---|
| 1 | inter-cell wall | `a - h >= minFeature` | cell is barely larger than the arms |
| 2 | arm width | `w >= minFeature` | narrow etched slit |
| 3 | is a cross | `h > w` | degenerate — an `h <= w` "cross" is a square hole |
| 4 | arm-end fillet | `r2 <= w/2` | fat fillet on a thin arm |
| 5 | fillets fit the arm side | `r1 + r2 <= (h - w)/2` | **the usual binding rule** — needs `h >= w + 40 nm` at the shipped 10 nm radii |
| 6 | positive thickness | `th > 0` | non-physical input |

`margin` is returned as the **worst** of the six in metres, so a caller can build a graded penalty rather than a flat reject; `why` names the tightest rule. Every comparison carries a 1 fm absolute tolerance, because `(160e-9 - 140e-9)/2` evaluates to `9.9999999999999969e-9` and would otherwise "fail" a 10 nm rule by 3e-24 m.

#### Rule 1 is the wall, not the ligament

The narrowest solid feature is the wall between the voids of **two adjacent cells**, not the distance from an arm end to the cell boundary. The cell boundary is a periodic-BC plane, not a piece of geometry — material continues across it into the next cell. Tile the square lattice and an arm end at `x = h/2` faces the neighbour's opposite arm end at `x = a - h/2`:

```
wall = (a - h/2) - h/2 = a - h
```

Checked against the tiled polygons — closest approach between a cell's void and its eight nearest translates, boundary densified at 0.5 nm:

| `a` | `h` | `w` | measured wall | `a - h` |
|---|---|---|---|---|
| 160 | 140 | 50 | 20.000 nm | 20 nm |
| 300 | 220 | 80 | 80.000 nm | 80 nm |
| 500 | 300 | 120 | 200.000 nm | 200 nm |
| 240 | 150 | 60 | 90.000 nm | 90 nm |

Exact in every case. An earlier version of this rule constrained `(a-h)/2`, the *half*-distance to the cell boundary — 2x stricter than the process limit, and measuring to something that is not a feature. It admitted nothing unbuildable; it barred designs that are fine.

#### Rules 4-5 come from the two `DiskSelection`s

`buildCrossUnitCell.m:129-148` decides which vertices each radius is applied to:

- **`r1` -> `disksel1`**, an annulus `w/2 <= rho <= 3w/2` about the origin. Always catches the four **reentrant** corners at `(+-w/2, +-w/2)`, whose distance from the origin is `w/sqrt(2)` ~ `0.707w`.
- **`r2` -> `disksel2`**, a thin annulus at `rho ~ h/2`, aimed at the eight **arm-end** corners at `(+-h/2, +-w/2)` and `(+-w/2, +-h/2)`.

An arm end is a rectangle of width `w` capped by two corners that eat into the *same* end edge, hence `r2 <= w/2`. Along the arm **side**, of length `(h-w)/2`, a reentrant fillet and an arm-end fillet consume the edge from opposite ends — and for a 90-degree or 270-degree corner the tangent length equals the radius exactly — hence `r1 + r2 <= (h-w)/2`.

Note what is **not** a fillet rule: anything involving `a`. Rounding an arm-end corner pulls the void *away* from the cell boundary, so a fillet can only ever **widen** the wall, never threaten it. The old code bounded the fillet by `(a-h)/2` and so redundantly re-imposed rule 1's old, doubled form — which is why fixing rule 1 alone changed nothing measurable.

<a name="why-closed-form-is-legitimate-here"></a>
#### Why closed form is legitimate here

`calcFillingFactor.m` has to **measure** the equivalent quantity for the boomerang: it rebuilds the void as a `polyshape`, densifies the boundary, translates it to the six nearest lattice sites and takes the closest approach. That is not belt-and-braces — a boomerang void is a complex, possibly off-centre shape on a **rhombic** lattice, where the thinnest wall does not exist until the lattice is applied.

The cross void is two axis-aligned rectangles, **centred**, on a **square** lattice. Every clearance has an exact expression, and the table above confirms the one that matters agrees with a measurement to the digit. There is nothing a polyshape sweep would find here that arithmetic does not — and the analytic form costs microseconds per candidate, which is what lets it sit inside `XConstraintFcn` on thousands of rows per iteration without the tiered ordering `bayesopt_boomerang.m` needs.

`bayesopt_cross.m` therefore builds **one** unit cell (`P.nperiod = 1`) and never tiles anything. `bayesopt_boomerang.m` also solves one period — its multi-cell construction is purely for measurement and for the geometry figure (`cfg.figNPeriods`).

#### Feasible fraction of the box

Measured over a 97 x 101 x 71 grid on `cfg.bounds` with `th` fixed (695 587 designs, `minFeature` = 10 nm, `r1` = `r2` = 10 nm):

| rule set | feasible |
|---|---|
| old wall + old fillet | 27.58 % |
| **new** wall + old fillet | 27.58 % — *the wall fix alone changes nothing* |
| old wall + **new** fillet | 23.33 % |
| **new wall + new fillet (shipped)** | **24.67 %** |

The correction **tightened** the box by ~11 % net, rather than loosening it: rule 5 now requires `h >= w + 40 nm` where the old `h > w` did not, rejecting 29 561 designs, while the wall relaxation admits only 9 285. The nominal 160/140/50 nm design passes with a 10 nm margin on rule 1 (`a - h` = 20 nm against a 10 nm limit), 15 nm of headroom on rule 4 and 25 nm on rule 5 — where under the old rules it appeared to sit exactly on two limits at once with no room to move.

`bayesopt_cross.m` runs this scan itself at startup (`nScan = 21`), **errors** if nothing in the box is fabricable, and **warns** below 10 % — because `bayesopt` draws its seed points from the whole box, so a mostly-infeasible box starves the GP.

<a name="the-objective-cross"></a>
### The objective

```
f = -( gapRat * exp( -((targetFreq - midGap)/sigma)^2 ) )
```

- `gapRat = gapSize / midGap`, the fractional gap width, taken from the **widest** complete gap below `cfg.maxFreq`.
- The frequency term is Gaussian, so `sigma` is the 1/e half-width: landing `sigma` from target costs 1/e, `2*sigma` costs 1/e^4.
- Negated internally, so it is handed straight to `bayesopt` (which minimizes) with no sign flip at the call site — matching `boomerang_optimize_sweep_diamond.m`.
- A gapless design scores exactly **0**, the worst attainable value. That plateau is a large part of the box and is precisely why `bayesopt` is used here: a simplex cannot descend a flat region.
- Unfabricable and failed evaluations also return **0**, not `NaN` — a failed solve is a legitimate outcome of a design, not a reason to abandon a study that may already be COMSOL-hours deep.

⚠️ **Scale check before your first real run.** A ~160 nm cell in diamond is a **tens-of-GHz** structure: with a shear velocity near 12000 m/s the Bragg frequency is `v/(2a)` ~ 37 GHz. The shipped `cfg.targetFreq = 6.5e9` with `cfg.maxFreq = 20e9` was set for the surrogate landscape, **not** for the physics — against real bands at `a` = 160 nm it would discard every gap the cell has. `cross_optimize_sweep_diamond.m` ships the physical values instead (`OPT.targetFreq = 35e9`, `OPT.sigma = 8e9`, `OPT.maxFreq = 120e9`). Reconcile the two before running `'comsol'`.

<a name="configuration-reference-cross"></a>
### Configuration reference

| field | default | meaning |
|---|---|---|
| `cfg.solverBackend` | `'surrogate'` | `'comsol'`, `'surrogate'` or `'stub'`. A string, not a boolean — three tiers do not fit in a boolean, and a name self-documents wherever it is printed or saved |
| `cfg.isDryRun` | derived | `~strcmp(backend,'comsol')`. Never set by hand |
| `cfg.dryRunDelay` | `0` | artificial seconds per evaluation, cheap backends only |
| `cfg.dryRunFailEvery` | `0` | `N > 0` fails every `N`th evaluation, to exercise the failure path |
| `cfg.dryRunPrefname` | `'DRYRUN'` | folder and filename prefix for synthetic artifacts |
| `cfg.bounds.a` | `[120, 600]` | nm, square cell side |
| `cfg.bounds.h` | `[100, 600]` | nm, arm length |
| `cfg.bounds.w` | `[50, 400]` | nm, arm width |
| `cfg.bounds.th` | `[150, 400]` | nm — **ignored** when `cfg.fixTh` |
| `cfg.fixTh` | `true` | hold `th` out of the search |
| `cfg.thFixed` | `250e-9` | m, used only when `cfg.fixTh` |
| `cfg.r1`, `cfg.r2` | `10e-9` | m, fillet radii — process rounding, not design freedom |
| `cfg.targetFreq` | `6.5e9` | Hz, mechanical midgap target — **see the scale warning above** |
| `cfg.sigma` | `1e9` | Hz, Gaussian width of the frequency penalty |
| `cfg.maxFreq` | `20e9` | Hz, ignore gaps above this |
| `cfg.minFeature` | `10e-9` | m, smallest solid wall / etched gap |
| `cfg.kpts` | `5` | k-points **excluding** gamma |
| `cfg.nbands` | `18` | |
| `cfg.meshSize` | `4` | 1-5 quality level |
| `cfg.max_dof` | `3e6` | |
| `cfg.maxEvaluations` | `40` | **total** study size — every one is a COMSOL solve under `'comsol'`; time a single evaluation before raising it |
| `cfg.numSeedPoints` | `8` | |
| `cfg.acquisition` | `'expected-improvement-plus'` | |
| `cfg.isDeterministic` | `true` | a band solve is repeatable for a given geometry, and the integer-nm grid removes the mesh-jitter-on-a-nudged-geometry problem that would otherwise argue for `false` |
| `cfg.plotFcn` | `{@plotMinObjective, @plotObjectiveModel}` | |
| `cfg.runTag` | `'bayesopt_cross_run1'` | output folder name |

Design variables are **integer nanometres**, as in `bayesopt_boomerang.m`: the design is patterned on a lithography grid, so a continuous variable offers precision the process cannot deliver, and an integer grid lets `bayesopt` recognise a repeated design instead of re-solving a point 0.01 nm away.

Fixed geometry passed through to `solveBands` in `buildCrossP`: `celltype = 'cross'`, `unitcell = 'square'`, `xsect = 'rect'`, `beamMat = 'diamond'`, `nperiod = 1`, `holeatedge = 0`, `anisoMat = 1`, `rxtal = 45`, `mbeveny = 0`, `mbevenz = 1`, `TwoSymPlanes = 0`, `zSymCondition = 1`, `solveasym = 1`, `completeBandGaps = 1`, `bandStruct_2D = 1`.

`TwoSymPlanes` and `zSymCondition` have **no defaults** in `solveBands` (`:138`, `:186`) and are gated on before any solve, so both must be set. `bandStruct_2D = 1` routes to `runBands_2D` and additionally skips the `P.wc` title block at `solveBands.m:478`, which reads a field nothing ever assigns — reachable only when `bandStruct_2D = 0`.

<a name="outputs-cross"></a>
### Outputs

Everything lands under `test/<cfg.runTag>/<date>/`, or `test/<cfg.runTag>/DRYRUN_<backend>_<date>/` on a dry run:

| artifact | name |
|---|---|
| checkpoint | `bayesopt_cross_state.mat` — the `BayesianOptimization` object, rewritten every iteration |
| log | `bayesopt_cross_log.txt` — tab-separated, opened and closed **per row** so it survives a mid-run crash |
| results | `bayesopt_cross_results.mat` — `results` and `cfg` together |
| per-evaluation | `eval_%04d_a%d_h%d_w%d_th%.0f/` — one folder each |

Log columns: `eval`, `a_nm`, `h_nm`, `w_nm`, `th_nm`, `midGap_Hz`, `gapSize_Hz`, `gapFrac`, `objective`, `status`. `status` is one of `ok`, `no_gap`, `unfabricable`, `failed`.

**Why one folder per evaluation.** `solveBands` skips the solve whenever `<fileBase>_bds.mat` already exists in `datLoc`, returning a stub with `.sym`/`.asym` and **no** `.full`. Per-evaluation folders make that unreachable; `crossObjective` also raises `bayesopt_cross:noFull` if one slips through, rather than reporting a design as gapless because its band data was never loaded.

The three provenance guards mirror the boomerang script's: a separate dated folder for synthetic output, a `DRYRUN_` prefix on every synthetic filename, and — the one that actually matters — a **hard error** if a real run is ever handed data carrying `isSynthetic`. Stopping a resumable study is a far smaller loss than finishing one whose numbers cannot be trusted.

`surrogateCrossBands.m` synthesizes analytic bands and passes them through the **real** `findGaps`, so the synthetic gaps are found exactly the way real ones are. It models no physics whatsoever; its asymmetric-sector offset and reduction are tuned (0.02 / 0.02) so that about **9.9 %** of the fabricable region has a complete gap — enough to exercise the success path without making the gapless plateau disappear.

### Known hazards

⚠️ **1. `disksel2` silently misses the arm-end corners over most of the box.** *(Analysis of the selection geometry in `buildCrossUnitCell.m:139-147`; not yet confirmed against a COMSOL build.)*

`disksel2` is an annulus of half-width `selection_width/2` = 5 nm at radius `h/2`, but the arm-end corners sit at `rho = sqrt(h^2 + w^2)/2`, not at `h/2`. They are selected only when

```
sqrt(h^2 + w^2) <= h + 10 nm      i.e.   w <= sqrt(20h + 100)   [nm]
```

| `h` | largest `w` still selected |
|---|---|
| 140 nm | 53.9 nm |
| 300 nm | 78.1 nm |
| 600 nm | 110.0 nm |

Against `cfg.bounds.w = [50, 400]` that is a small corner of the box. The nominal 160/140/50 design squeaks in at `w` = 50; `w` = 60 at the same `h` does not. Everywhere else `r2` is applied to an empty selection and the arm ends come out **unfilleted** — so the geometry actually solved changes character partway across the search space, which is exactly the kind of inconsistency that makes an optimizer's surface untrustworthy.

`disksel1` has the mirror-image issue: its outer radius `3w/2` catches the arm-end corners too whenever `h <= sqrt(8)*w` ~ `2.83w`, so for stubby crosses **both** radii target the same vertices. At the nominal design `h/w` = 2.80, just inside that limit.

Rules 4-5 constrain the radii as though both selections always hit; they do not check whether a selection is non-empty. Fixing this means changing `buildCrossUnitCell.m` — i.e. changing the geometry being solved — so it is flagged here rather than patched.

⚠️ **2. `buildCrossUnitCell.m:68-69` calls `figure; mphgeom(model);` unconditionally**, not gated on `P.plotgeom`. Over a 40-evaluation study that is 40 figure windows. `bayesopt_cross.m` sets `P.plotgeom = 0`, which does not help.

⚠️ **3. The target frequency is set for the surrogate, not the physics.** See the scale warning under [The objective](#the-objective-cross).

---

## Hole cell: `bayesopt_hole.m` (X-point optical gap + combined score)

Bayesian optimization of the elliptical-**hole** unit cell for an optical gap at telecom **and** a mechanical breathing gap at the same time, following the scheme of `python-scripts/scripts/run_opt_comsol.py`. Unlike the two scripts above, this one does not carry its own loop: `bayesopt_hole.m` is a configuration file around the shared driver `bayesoptUnitCell.m`, and everything hole-specific lives in `unitCellAdapter_hole.m` (`bayesopt_rib.m` uses the same driver with the rib adapter).

> **Status: COMSOL parts never executed.** On 2026-12-19, 38 MATLAB-only checks passed (no COMSOL): `checkcode` (no new messages), the gap extraction and the breathing-gap rule on hand-made frequency lists, the score against an independently typed Python formula on 2000 random cells and on the best Python v4 cell, the no-gap ranking, the three `failMode`s through the loop, surrogate and stub runs, and an old-versus-new regression (`opticalMode = 'off'` and the rib adapter give identical traces and logs). The COMSOL model in `solveOpticalX_hole.m` (`buildAndSolve`, `:152`) and the `P.exportFy` block of `runBands.m` (`:731-760`) have **not** run yet. Work through [First real run](#first-real-run-hole) before trusting a study.

### What it does per evaluation

With `cfg.opticalMode = 'xpoint'` (set by `bayesopt_hole.m`):

1. **Optical, first** (seconds): one eigenvalue solve at kx = π/a (`solveOpticalX_hole`), then the gap between the two lowest guided modes (`opticalGapAtX`). A failed optical solve skips the mechanical solve.
2. **Mechanical** (minutes): the existing y-even band structure Γ-X (`solveBands`, sector `cfg.gapField = 'sym'`), with `P.exportFy = 1` so `runBands` also returns the y-displacement fraction `fy` of every mode; the gap is chosen by `breathingGap` (`cfg.gapSelect = 'breathing'`).
3. **Score**: `fitness = omcScoreGP(G_o, f_o_c, G_m, f_m_c, a, cfg.score)`; bayesopt minimizes `-fitness`.

The defaults in the driver and adapter are unchanged (`opticalMode = 'off'`, `gapSelect = 'bestScore'`, `failMode = 'zero'`), so other callers keep the mechanical-only study with `fitness = gapSize[GHz]·exp(-((targetFreq - midGap)/sigma)²)`. Only `bayesopt_hole.m` switches the new mode on.

> **Units.** MATLAB `hx`, `hy` are **full** hole diameters (`buildHoleUnitCell.m`); the Python `hx`, `hy` are **semi-axes**. `hx_MATLAB = 2·hx_Python`: the best Python v4 cell (semi-axes 201 / 263 nm) is `hx = 402`, `hy = 526` nm here.

### Relation to `run_opt_comsol.py`

In the Python pipeline the X-point-only optical gap exists **only** in the Tidy3D path (`optical: tidy3d`, `tidy3d.k_mode: x_only`; `src/optical_tidy3d.py` `score_resonances`). Its COMSOL optical path sweeps 7 k-points with k·a/π in [0.5, 1] and keeps the minimum gap width over k (`src/comsol_optics.py`). The MATLAB port combines the two: a **COMSOL** solve built like the Python template `comsol/omc_unitcell.mph`, at **X only**, with the gap taken by the Tidy3D `x_only` rule. It is about 7× cheaper than the sweep; bands that enter the gap away from X are not seen.

### Optical model: `solveOpticalX_hole(P, opt)`

MATLAB frame: beam along x, width y, thickness z. A **quarter cell**, rect cross-section only, built by its own builder (not `buildHoleUnitCell`, whose air region and all-domain material assignment serve the mechanical scripts):

| | |
|---|---|
| diamond | x ∈ [-a/2, a/2], y ∈ [0, bw/2], z ∈ [0, th/2], minus the elliptic hole (semi-axes hx/2, hy/2) |
| air | y ∈ [0, `airYFactor`·bw] (1.5), z ∈ [0, `airZFactor`·th] (2.5) |
| x = ±a/2 | Floquet periodic, k = (π/a, 0, 0) |
| y = 0 | **PEC**: E_y even in y (the Python "opt TE" study) |
| z = 0 | **PMC**: in-plane E even in z, the TE-like family (replaces Python's full-thickness parity filter) |
| outer air faces | Scattering boundary, no PML |
| materials | diamond n = `nDiamond` = 2.386 on the beam domain only; air n = 1, σ = 0 |
| mesh | the Python template sizes: beam hmax 129.2 nm, hmin 3.875 nm; air hmax 310 nm; identical mesh on the two periodic faces (`copyMesh`) |
| eigen solve | shift = min(c/`lambdaTarget`, `shiftFrac`·c/(2a)) = min(193.41 THz, 0.92·c/(2a)); `neigs` = 6; the real part of each eigenfrequency is used |

`P` needs `a`, `hx`, `hy`, `beam_width`, `th` in metres; `P.d_in`, `P.d_out`, `P.xsect` are not used (vertical walls; the adapter refuses `xpoint` unless `cfg.xsect = 'rect'` and `d_in = d_out = 0`). All options are in `solveOpticalX_hole('defaults')`, copied to `cfg.optX`. The model gets a unique tag and is removed on exit. A COMSOL error returns `status = 'failed'` with `O.message` (or rethrows with `opt.rethrow = true`); `opt.saveMPH` writes the solved model for inspection.

Output `O`: everything from `opticalGapAtX` (below) plus `freqsComplex`, `shift`, `ndofs`, `tSolve`.

### Optical gap at X: `opticalGapAtX(freqs, a, opt)`

The Tidy3D `x_only` rule (`python-scripts/src/optical_tidy3d.py:367-373, :434-447`):

1. take the real parts, keep f > `minFreq` = 10 THz (scattering-boundary pseudo-modes sit near 0), sort;
2. keep the **guided** modes, f < f_LL = c/(2a), strictly (`llTol` = 0; the repo's `maskBelowLightLine` defaults to 1e-3 and is not used);
3. fewer than two guided modes: **no gap**, `G_o = 0`, `f_o_c = c/lambdaTarget` (c/1550 nm), edges NaN, `status = 'no_gap'`;
4. otherwise `f_lo`, `f_hi` are the two **lowest** guided modes, `f_o_c = (f_lo + f_hi)/2`, `G_o = (f_hi - f_lo)/f_o_c`. No window is applied to the centre.

It does no parity filtering: the input must already be one family (the z = 0 PMC model guarantees that). Both edges are below the light line, so a real gap never pays the light-cone penalty.

### Mechanical gap: `breathingGap(F, fy, opt)` and `P.exportFy`

The Python `breathing_gap` rule (`run_opt_comsol.py:231-261`, `src/bandgap.py` `all_gaps`):

- sort the frequencies of every k-point (`fy` is carried along);
- a gap lies between sorted columns i and i+1 when max_k F(:,i) < min_k F(:,i+1);
- its centre must lie in `fWindow` = [2.5, 20] GHz;
- candidates are ranked by ratio (width/centre), largest first;
- the first with max(mean fy(:,i), mean fy(:,i+1)) ≥ `fyThresh` = 0.5 wins; one breathing edge band is enough.

Output: `midGap`, `gapSize` (Hz), `gapRat`, `lowerBand`, `fyEdge`, a `candidates` table and `status`. It works on `F` directly, so the touching-bands quirk of `findGaps` does not apply. Options: `cfg.mechGap` (`breathingGap('defaults')`).

`fy` = Σ|v|² / Σ(|u|²+|v|²+|w|²) over the mesh nodes of each mode, v = displacement along the width y (node sums, as Python's `_fy_from_nodes`). `runBands` computes it only when `P.exportFy` is set (`runBands.m:731-760`); the adapter sets it whenever `cfg.gapSelect = 'breathing'` (`unitCellAdapter_hole.m:236`). Every other caller is unaffected. A `runBands:fyOrderMismatch` warning means `ds.fy` does not line up with the columns of `ds.F`.

### The combined score: `omcScoreGP`

Same terms and constants as Python's `score_result` (`run_opt_comsol.py:288-370`, `require_opt` and `require_mech` true). HIGHER is better.

```
df_m   = G_m · f_m_c  in GHz                         (0 if not finite or f_m_c ≤ 0)
base   = G_o + df_m
pen_g  = lambdaOpt·max(0, gMinOpt − G_o)² + max(0, gMinMechGHz − df_m)²/gMinMechGHz
pen_of = lambdaOptF · r/(1 + r),   r = (|f_o_c − optTarget| / optTol)^optPower
pen_lc = lambdaLightcone · max(0, (f_o_c − c/(2a)) / (c/(2a)))²
pen_mf = lambdaMechF · ((mechFmin − f_m_c)/mechFmin)²   if f_m_c < mechFmin
         lambdaMechF · ((f_m_c − mechFmax)/mechFmax)²   if f_m_c > mechFmax   (only if G_m > 0)

score  = max(floor, base − pen_g − soft(pen_of) − soft(pen_lc) − soft(pen_mf)),
soft(p) = C·log1p(p/C),  C = penaltyScale
```

| `cfg.score` field | default | Python source |
|---|---|---|
| `gMinOpt` | 0.1 | `g_min_opt` (config) |
| `lambdaOpt` | 20 | `LAMBDA_OPT` |
| `gMinMechGHz` | 1.6 | `g_min_mech_GHz` (20 % of 8 GHz) |
| `optTarget` | c/1550 nm = 193.414 THz | `OPT_F_TARGET` |
| `optTol` | 2 THz | `optical_freq_tol_THz` |
| `optPower` | 8 | `OPT_F_POWER` |
| `lambdaOptF`, `lambdaLightcone`, `lambdaMechF` | 2000 each | |
| `mechFmin`, `mechFmax` | 5 GHz, 10 GHz | mechanical window |
| `penaltyScale` | 1 | not in Python (`Inf` = raw penalties) |
| `floor` | −20 | Python: −9000 |
| `noGapMode` | `'worstDetuned'` | not in Python (`'python'` = Python's rule) |

**Why the softening.** The 2000-high penalties were sized for Optuna's rank-based TPE. A Gaussian process models the values, so a few points at −2000 would set the kernel amplitude and flatten the O(1) structure near the optimum. `soft()` is the identity to first order (small penalties unchanged), strictly increasing (the ranking by each penalty is kept), compresses 2000 to 7.6 for C = 1, and keeps a slope where a hard cap would leave a plateau. `pen_g` (at most 1.8) is not transformed. Detuning penalty, raw → soft: 0.5 THz 0.03 → 0.03; 1 THz 7.8 → 2.2; 2 THz 1000 → 6.9; 5 THz 2000 → 7.6.

**No optical gap.** Python sets `f_o_c = optTarget` when there is no gap, so a no-gap cell pays only `lambdaOpt·gMinOpt² = 0.2` and outranks any real gap detuned by more than about 1 THz; a surrogate dry run converged on a no-gap cell for that reason. With `noGapMode = 'worstDetuned'` (default) a no-gap cell pays the full detuning penalty `soft(lambdaOptF)` (7.6) and no light-cone term, so a real gap, however far detuned, always scores above a no-gap cell with the same mechanics (no gaps at all: −1.8 − 7.6 = −9.40). `'python'` restores Python's rule (−1.8).

`penaltyScale = Inf`, `floor = -9000` and `noGapMode = 'python'` reproduce the Python score exactly; the second output `T` holds every term and `T.pythonScore`, the unmodified Python score, which is also logged. Sanity check, best Python v4 cell (a = 640, bw = 880, hx = 402, hy = 526, th = 251 nm; G_o = 0.212 at 1547 nm, G_m = 0.299 at 5.45 GHz): 1.8385 here, 1.8334 in the Python record (the difference is the rounding of the wavelength input).

### Failed and unfabricable evaluations: `cfg.failMode`

| value | objective | use |
|---|---|---|
| `'zero'` | 0 | driver default, the old behaviour; only sensible when every real objective is ≤ 0 (`opticalMode = 'off'`). The driver warns if it is combined with `'xpoint'`. |
| `'nan'` | NaN | set by `bayesopt_hole.m`. bayesopt records an error point (`ErrorTrace`), keeps it out of the objective model and learns to avoid the region; `seedFromState` drops non-finite objectives on resume. A licence hiccup is also learned as "avoid here". |
| `'sentinel'` | −`cfg.failScore` | a fitness just below the worst real one; `[]` → `cfg.score.floor − 1` = −21 in `'xpoint'` mode |

A non-finite score (e.g. NaN gap) is treated as a failure too.

### Search space and configuration (`bayesopt_hole.m`)

All five variables are searched (bounds in integer nm; `TODO(confirm)`): `a` 400-900, `bw` 500-900, `th` 100-400, `hx` 160-850, `hy` 200-750 (full diameters). The box is `python-scripts/configs/bounds.yaml` converted to diameters and trimmed where `holeFabOK` can never pass (a − hx ≥ 50 nm, bw − hy ≥ 148 nm). To hold one fixed: `cfg.vars.th.search = false; cfg.vars.th.fixed = 250e-9;`.

| knob | value in `bayesopt_hole.m` | meaning |
|---|---|---|
| `cfg.xsect` | `'rect'` | required by the optical model |
| `cfg.kpts`, `cfg.nbands` | 6, 8 | mechanical: 7 k-points Γ-X, 8 modes per k (Python `n_k`, `n_bands_mech`) |
| `cfg.targetFreq` | 8e9 | mechanical eigenvalue **shift** only; not a score target in `xpoint` mode |
| `cfg.opticalMode` | `'xpoint'` | `'off'` = mechanical-only study |
| `cfg.optX.*` | see the optical model | `lambdaTarget`, `shiftFrac`, `neigs`, `nDiamond`, `minFreq`, `llTol`, air box and mesh |
| `cfg.gapField`, `cfg.gapSelect` | `'sym'`, `'breathing'` | |
| `cfg.mechGap.fyThresh`, `.fWindow` | 0.5, [2.5e9 20e9] | |
| `cfg.score.*` | the table above | |
| `cfg.failMode`, `cfg.failScore` | `'nan'`, `[]` | |
| `cfg.maxEvaluations`, `cfg.numSeedPoints` | 100, 20 | Python `n_iter`, `n_init`. Time one evaluation first. |
| `cfg.runTag` | `'bayesopt_hole_xpoint_run1'` | |

### Outputs (hole, `xpoint` mode)

The log gains nine columns after `status`: `G_o`, `f_o_lo_Hz`, `f_o_hi_Hz`, `f_o_c_Hz`, `lambda_c_nm`, `nGuided`, `f_LL_Hz`, `optStatus` (`ok` | `no_gap` | `failed` | `not_run`), `pythonScore`. In `'off'` mode the log is byte-identical to before. A real run also saves the optical result `O` to `<eval folder>/opticalX.mat`, next to the band data. The console line of each evaluation shows `G_o`, its wavelength, the guided count, the mechanical gap and the score.

**Dry run.** With `cfg.solverBackend = 'surrogate'`, `holeSurrogateOptical` (`unitCellAdapter_hole.m:253`) returns a fake list of eigenfrequencies at X (a 1/(2a·n_eff) Bragg frequency split by a gap that grows with the hole area, plus a near-zero pseudo-mode and two higher modes, scaled so the best v4 cell gives G_o = 0.21 near 1547 nm). It goes through the **real** `opticalGapAtX` and `omcScoreGP`; `synthBands` adds a synthetic `fy`. NOT physics: loop debugging only. Results are labelled `[SYNTHETIC]`, and the provenance guard refuses synthetic optical data in a real run. The `'stub'` backend works too (no gaps anywhere).

<a id="first-real-run-hole"></a>
### First real run

1. **One optical solve** on the best Python v4 cell:
   `O = solveOpticalX_hole(struct('a',640e-9,'hx',402e-9,'hy',526e-9,'beam_width',880e-9,'th',251e-9), struct('rethrow',true,'saveMPH','C:\...\optx.mph'))`.
   Expect a few seconds (the Python template took about 2 s), `nGuided = 2`, `G_o ≈ 0.21`, `c/O.f_o_c ≈ 1547 nm`. The Python record is a Tidy3D result, so allow a few percent.
2. **Open the saved `.mph`**: two domains with diamond on the beam only; PEC on y = 0, PMC on z = 0; Scattering on exactly the two outer air faces; matching mesh on x = ±a/2.
3. **Mode-count sanity**: `O.freqs` should show at most a few modes below 10 THz and no near-duplicate guided modes. Four or more guided modes, or modes only above the light line, point to the wrong parity or shift.
4. **One mechanical solve** with `P.exportFy = 1` and `xsect = 'rect'`: no `runBands:fyOrderMismatch` warning; `ds.sym.fy` in [0, 1] with the breathing band above 0.5; `breathingGap(ds.sym.F, ds.sym.fy)` near G_m = 0.299 at 5.45 GHz (MATLAB uses C44 = 578 GPa and ρ = 3500 kg/m³, Python 577 and 3515: expect about 0.2 %).
5. **Time one full evaluation**, then set `cfg.maxEvaluations`.

### Known differences from Python

- The light-cone quirk on no-gap cells is gone in `'worstDetuned'` mode (Python charges it when a > 775 nm, because `f_o_c` is fixed at 193.4 THz).
- `'nan'` failures instead of Python's −9500 / −10000 sentinels (those suit TPE, not a GP).
- The mechanical sweep uses MATLAB's `meshSize`/`autoMeshSize` rather than the template's absolute mesh sizes, and the mechanical set is the 8 modes nearest the 8 GHz shift, as in `runBands`.
- MATLAB keeps its own fabrication rule `holeFabOK`. Python's feasibility check mixes semi-axes into full-width formulas.

---

## Related files

| file | relationship |
|---|---|
| `test_Boomerang.m` | Single-point solve; the authoritative unit cell geometry write-up |
| `sweep_boomerang_code.m` | Grid sweeps of `a` / `th` / `(w,r)`; source of the default bounds and solver fidelity |
| `optimization_client.m` | The original `fminsearch` optimizer; source of the objective. Note it calls `solveBands(vars,P)`, a stale two-argument signature — the current one is `solveBands(P)` |
| `boomerang_optimize_sweep_diamond.m` | Combined optical + mechanical fitness; source of the `a - r` fab proxy not reproduced here |
| `solveBands.m` | Symmetry-sector driver, calls `findGaps` |
| `runBands_2D.m` | 2D band structure solve; builds the COMSOL model |
| `buildBoomerangUnitCell.m` | The geometry builder actually used for `celltype = 'boomerang'` |
| `findGaps.m` | Locates complete gaps in an assembled band matrix — used by the surrogate too, so the synthetic gaps are found the same way the real ones are |
| `calcFillingFactor.m` | Measures air/dielectric area from the reconstructed polygons; supplies both the filling-factor constraint and the `armsOverhang` containment test. Called with `'FeatureSizes',false` on the constraint path |
| `resolveHoleCentreFrac.m` | Single source for the hole's position in the cell (`f` = 0.4 by default). Shared with `buildBoomerangUnitCell` so the constraint measures the cell COMSOL builds |
| `plotBoomerangCell.m` | Draws cell + hole + landmarks from the same `calcFillingFactor` result; useful for eyeballing a candidate before committing solve time |
| `python-scripts/src/objective.py` | Source of the string-valued backend selection, the fail-loud-on-unknown-backend rule, and the backend-in-the-cache-key idea |
| `python-scripts/src/optical_surrogate.py` | Source of the "analytic surrogate, loop debugging only" pattern the surrogate backend follows |

### Cross-cell files

| file | relationship |
|---|---|
| `bayesopt_cross.m` | The cross-cell Bayesian optimizer documented above |
| `cross_optimize_sweep_diamond.m` | Its Nelder-Mead counterpart; same `fixTh` / `minFeature` knobs, same shared fab function |
| `isCrossFabricable.m` | The six closed-form fab rules, shared by both cross optimizers. Vectorized over a candidate table |
| `surrogateCrossBands.m` | Analytic fake bands for the cross cell; passes through the real `findGaps` |
| `buildCrossUnitCell.m` | The geometry builder for `celltype = 'cross'`; authoritative on what `a`, `h`, `w`, `th`, `r1`, `r2` mean |
| `test_CrossUnitCell.m` | Single-point solve. Note its parameter comments describe a different cell -- trust `buildCrossUnitCell.m` |

### Hole-cell files

| file | relationship |
|---|---|
| `bayesopt_hole.m` | The hole-cell optimizer documented above: configuration only; X-point mode on |
| `bayesoptUnitCell.m` | The shared driver (hole and rib): `opticalMode`, `failMode`, `gapSelect = 'breathing'`, the optical log columns |
| `unitCellAdapter_hole.m` | Hole-specific parts: geometry/fab rules, `cfg` defaults (`optX`, `score`, `mechGap`), `P.exportFy`, the optical surrogate |
| `solveOpticalX_hole.m` | The COMSOL optical solve at X (quarter cell, PEC y = 0, PMC z = 0) |
| `opticalGapAtX.m` | Optical gap from the eigenfrequencies at X (Tidy3D `x_only` rule) |
| `breathingGap.m` | Mechanical gap selection (Python `breathing_gap` rule) |
| `omcScoreGP.m` | The combined score: Python `score_result` with GP-friendly penalties and the no-gap rule |
| `runBands.m` | Mechanical band structure; returns `ds.fy` when `P.exportFy` is set |
| `python-scripts/scripts/run_opt_comsol.py` | The Python scheme this follows (score, breathing gap; X-only gap via Tidy3D `x_only`) |
