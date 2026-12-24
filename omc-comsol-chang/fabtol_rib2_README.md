# `fabtol_rib2.m` — fabrication-tolerance Monte Carlo of a rib2 unit cell

`fabtol_rib2.m` checks how robust one rib2 phononic-shield unit cell is to fabrication errors.

1. It perturbs the cell's dimensions within a tolerance box.
2. It draws random distorted cells from a grid inside that box.
3. It solves each cell with the same code path as the Bayesian optimizer.
4. It summarizes the spread of the two figures of merit:
   - **mid-gap frequency** (`midGap`) of the complete mechanical band gap;
   - **gap size** (`gapSize`) of that gap.

When optics is on, the optical transparency numbers are reported too (reflection `R` and band-edge clearance `m`).

Run it from `omc-comsol-chang/`. It needs no toolbox; COMSOL with LiveLink is needed only for `cfg.solverBackend = 'comsol'`.

---

## 1. Quick start

```matlab
% 1. Dry run: seconds, no COMSOL, every number FABRICATED (tests the plumbing only)
cfg.solverBackend = 'surrogate';      % as shipped
fabtol_rib2

% 2. Real run, timing first: solve only the nominal + 1 sample
cfg.solverBackend = 'comsol';  ft.nSamples = 1;
fabtol_rib2                           % check "nominal reproduces nom.expect" + the time

% 3. The full study
ft.nSamples = 50;                     % ~8-25 h at 10-30 min per evaluation
fabtol_rib2

% 4. Interrupted? Continue where it stopped
ft.resumeFrom = '.\test\fabtol_rib2\<MMddyyyy_HHmmss>\';
fabtol_rib2
```

All settings are in the `CONFIGURATION` block at the top of the script.

---

## 2. What is perturbed: the tolerance box

### Nominal design

The nominal design is set in the `nom` block, in SI units (metres). The default is **eval 89** of `bayesopt_rib2_run1/12202026_160211`, the best design for an 8.5 GHz target:

| parameter | nominal | meaning |
|---|---|---|
| `a` | 453 nm | period (fixed by default) |
| `beamW` | 750 nm | full beam width |
| `notchHx` | 65 nm | notch **semi**-axis along the beam |
| `notchHy` | 246 nm | notch **semi**-axis across the beam (notch depth) |
| `th` | 333 nm | thickness |

`nom.expect` holds what the optimizer logged for this design: midGap 8.607 GHz, gapSize 1.174 GHz. Sample 0 of a COMSOL run is checked against it, and a warning is printed above 1 % deviation. Eval 85 is included, commented out, as an alternative nominal.

### Bounds

| setting | default | effect |
|---|---|---|
| `ft.perturb` | `{'notchHx','notchHy','th','beamW'}` | Which dimensions are perturbed. Add `'a'` to vary the period. |
| `ft.bound` | `0.10` | Relative bound: ±10 % of nominal. Give a scalar, or one value per name in `ft.perturb`. |
| `ft.boundAbs.<name>` | `ft.boundAbs.beamW = 50e-9` | **Absolute** bound in metres. It overrides `ft.bound` for that parameter. |

With these defaults the box is:

| parameter | bound | range |
|---|---|---|
| notchHx | ±10 % (±6.5 nm) | 58.5 … 71.5 nm |
| notchHy | ±10 % (±24.6 nm) | 221.4 … 270.6 nm |
| th | ±10 % (±33.3 nm) | 299.7 … 366.3 nm |
| beamW | **±50 nm** (±6.67 %) | 700 … 800 nm |

To give another parameter an absolute bound, add a field, e.g. `ft.boundAbs.th = 20e-9;`. A field naming a parameter that is not in `ft.perturb` is ignored with a warning.

### Grid

Each parameter's range `[-bound, +bound]` is cut into `ft.nLevels` equally spaced levels (default 21: 10 steps on each side, with the nominal as the middle level).

| parameter | default step |
|---|---|
| notchHx | 0.65 nm |
| notchHy | 2.46 nm |
| th | 3.33 nm |
| beamW | 5 nm |

`ft.snapStep = 1e-9` rounds every grid value to whole nanometres instead.

The full grid has 21⁴ ≈ 194 000 points, far too many to solve, so it is **sampled** (Monte Carlo) rather than swept.

---

## 3. How the samples are drawn

### Marginal distribution of each parameter

| `ft.weights` | distribution over the grid levels |
|---|---|
| `'uniform'` (default) | Every level is equally likely: the worst-case view of the box. |
| `'gauss'` | Truncated Gaussian, σ = `ft.sigmaFrac` × bound. The default 0.5 puts the box edge at 2σ. Closer to a real process spread. |

### Correlated errors: wider beam ↔ thicker device

```matlab
ft.corr = {'beamW', 'th', 0.8};      % one row {nameA, nameB, rho} per correlated pair
```

The correlation uses a **Gaussian copula**.

1. For every sample, draw one standard normal `z_j` per perturbed parameter (fixed seed `ft.seed`).
2. Correlate them: `Z = z * R`, where `R` is the Cholesky factor of the correlation matrix built from `ft.corr`. Then `corr(z_beamW, z_th) = rho`.
3. Map each one to a uniform number, `u = Φ(z)`.
4. Map `u` to a grid level through that parameter's own cumulative weights (uniform or gauss).

Consequences:

- **Each parameter keeps its own box, grid and weights.** `th` still spans ±33.3 nm and `beamW` ±50 nm. Only how they move *together* changes.
- **The sign of `rho` sets the direction.** With `rho > 0`, a sample with a wider beam tends to be thicker. With `rho = 0.8`, the realized correlation in the 50-sample plan is about +0.85; the banner and the summary print it.
- **`rho = 1` locks the pair.** Both move by the same fraction of their bound: +50 nm width always comes with +33.3 nm thickness. The sensitivity fit then cannot separate the two and reports "not fitted"; use `rho < 1` if you want per-parameter sensitivities.
- **Several pairs are allowed.** Add one row per pair. A set of pairs that is not a valid correlation matrix is nudged to the nearest valid one.
- **`ft.corr = {}`** makes every parameter independent.

The default `rho = 0.8` is a **placeholder**. Replace it with a value measured from SEM width and thickness data of one fab run if you have one.

### Reproducibility

- **Fixed seed:** the plan is fixed by `ft.seed`. Sample *i* always uses the *i*-th column of the random stream, so **raising `ft.nSamples` later leaves the earlier samples unchanged**.
- **Repeats:** the grid is sampled with replacement. A repeated grid point reuses the earlier result instead of solving again; the `dupOf` column records which sample it copied.
- **Nominal first:** sample 0 is always the undistorted nominal design.

---

## 4. What is solved per sample

`evalDesign` follows the same evaluation as `bayesoptUnitCell` / `unitCellAdapter_rib2`, without the score:

```
fabOK  = A.fabOKmetres(a, beamW, notchHx, notchHy, th, cfg)    fabrication rules (validateRib2Params)
P      = A.buildP(D, cfg)                                       design -> P struct
O      = A.solveOptical(P, cfg)          (ft.doOptics)          X-point optical solve -> R, m
ds     = solveBands(P)                                          y-even + y-odd sectors, Gamma-X,
                                                                9 k-points, lowest 16 bands each
G      = completeGap({ds.sym.F, ds.asym.F}, cfg.mechGap)        complete gap, centre in fWindow
```

**The model settings must match the optimization run** that produced the nominal. These are the `cfg` lines under "model: MUST match": rxtal 45, kpts 8, nbands 16, mechShift 0, meshSize 4, fWindow 5–10 GHz, and the `optX` settings. If they differ, the nominal will not reproduce `nom.expect`.

Differences from the optimizer:

- **A failed optical solve is only recorded** (`optStatus = failed:...`); the mechanical solve still runs.
- **A sample with no gap gets `midGap = NaN`** rather than a placeholder frequency, so it cannot leak into the statistics.
- **Each sample gets a fresh folder** `sample_NNNN[_tryK]/`. Otherwise `solveBands` would see a cached result and return nothing.

### Sample status

| status | meaning |
|---|---|
| `ok` | complete gap found, with its centre in `cfg.mechGap.fWindow` |
| `no_gap` | solved; no such gap (`gapSize = 0`, `midGap = NaN`) |
| `unfab` | breaks the fabrication rules; recorded but not solved (`ft.skipUnfab = true`) |
| `failed:<msg>` | the mechanical solve threw an error |

---

## 5. Robustness, checkpoints and resume

- **Checkpoint:** after every sample the script saves `fabtol_rib2_state.mat` (table `T`, `plan`, `cfg`, `ft`, `nom`) and appends a row to `fabtol_rib2_log.txt`.
- **Resume:** set `ft.resumeFrom` to the run folder. Finished samples are skipped and `failed:` samples are retried (`ft.retryFailed`). The run stops with an error if the sample plan changed: nominal, `ft.perturb`, `ft.bound`, `ft.boundAbs`, `ft.corr`, `ft.nLevels`, `ft.snapStep`, `ft.weights` or `ft.seed`.
- **Failures:** after `ft.maxConsecutiveFail` (3) failures in a row, the run stops; this usually means a dead COMSOL server. The checkpoint stays resumable.
- **Runtime estimate:** the nominal's wall time is printed together with an estimate for the remaining samples.
- **Memory:** COMSOL models are cleared after every sample (`ModelUtil.clear`).

---

## 6. The summary

Printed at the end and saved as `fabtol_rib2_summary.txt` and `.mat` (struct `S`).

### SPREAD

For each figure of merit the summary gives n, nominal, mean, std, min, p5, p50, p95, max, `std/nom` (relative spread) and `shift = (mean − nominal)/nominal`. The rows are:

- `midGap [GHz]`: samples **with** a gap only;
- `gapSize [GHz]`: samples with a gap only;
- `gapSize, no gap = 0`: every solved sample, with a closed gap counted as 0;
- `gapFrac [%]`;
- optical `R` and clearance `m`, if optics is on.

### YIELD

Each fraction is over the samples with a definite outcome (failed solves are excluded) and carries a binomial standard error.

- fabricable;
- complete gap present;
- `gapSize ≥ ft.minGapSize` (default 1 GHz);
- `midGap` within `ft.midGapBand` (default 8–9 GHz, i.e. 8.5 ± 0.5 GHz);
- both of the last two.

### SENSITIVITY

A linear least-squares fit, `FOM = c0 + Σ slope_j · δ_j`, over the samples with a gap. Here `δ_j` is the **fractional** deviation of parameter *j*. Reported per parameter:

- MHz per +1 %;
- MHz at +bound;
- standardized β;
- share of variance (β² / Σβ²).

It also gives a linear worst case over the box.

Read this table with two cautions:

- **Correlated parameters share variance.** With `ft.corr`, the individual slopes of `beamW` and `th` are less certain. The share column ignores the cross term, and the worst case assumes independent signs. With `rho = +0.8` the correlated worst case is the one where beamW and th move in the same direction.
- **Only gap-present samples are fitted.** If many samples lose the gap, the fit describes only the surviving part of the box, and the summary prints a note.

### Figures (`theme(fig,'light')`, so they save correctly under the dark MATLAB theme)

- `fabtol_rib2_hist.png`: histograms of midGap and gapSize, with the nominal and the yield thresholds marked.
- `fabtol_rib2_scatter.png`: each figure of merit against each perturbed parameter (in %); `no_gap` samples are shown separately.

---

## 7. Output layout

```
test/fabtol_rib2/<MMddyyyy_HHmmss>/          (DRYRUN_surrogate_<stamp>/ and a DRYRUN_ prefix for the surrogate)
  fabtol_rib2_log.txt          one tab-separated row per sample (design, d_<name>_pct, FOMs, status, time)
  fabtol_rib2_state.mat        checkpoint: T, plan (incl. plan.corrMatrix), cfg, ft, nom
  fabtol_rib2_summary.txt/.mat
  fabtol_rib2_hist.png, fabtol_rib2_scatter.png
  sample_0000/ ...             solveBands / optical output of each sample ('comsol' only)
```

---

## 8. Settings reference

| setting | default | notes |
|---|---|---|
| `cfg.solverBackend` | `'surrogate'` | `'comsol'` for the real study |
| `ft.perturb` | notchHx, notchHy, th, beamW | add `'a'` to vary the period |
| `ft.bound` | 0.10 | relative ±bound |
| `ft.boundAbs.beamW` | 50e-9 | absolute ±bound, overrides `ft.bound` |
| `ft.nLevels` | 21 | grid levels per parameter |
| `ft.snapStep` | 0 | 1e-9 = whole-nm grid |
| `ft.nSamples` | 50 | distorted cells (plus the nominal) |
| `ft.weights`, `ft.sigmaFrac` | `'uniform'`, 0.5 | `'gauss'` = truncated normal |
| `ft.corr` | `{'beamW','th',0.8}` | correlated pairs; `{}` = independent |
| `ft.seed` | 1 | random seed of the sample plan |
| `ft.doOptics` | true | X-point optical solve (cheap: 1 eigen-solve against 18 mechanical ones) |
| `ft.skipUnfab` | true | record unfabricable samples without solving them |
| `ft.retryFailed` | true | resume retries `failed:` samples |
| `ft.maxConsecutiveFail` | 3 | stop after this many failures in a row |
| `ft.minGapSize` | 1 GHz | yield threshold |
| `ft.midGapBand` | [8 9] GHz | yield band |
| `ft.resumeFrom` | `''` | run folder to continue |
| `ft.dryRunFailEvery` | 0 | surrogate only: inject a failure every N samples (testing) |

---

## 9. Limitations

- **Mesh noise:** the FEM mesh changes from sample to sample, which adds numerical scatter to the figures of merit. The nominal-vs-log check is the only measure of it.
- **Duplicated helpers:** the per-design evaluation is re-expressed here, because `unitCellObjective`, `synthBands` and `makeSector` are local functions of `bayesoptUnitCell.m`. If a third script needs the same path, expose a public evaluate entry point instead of copying again.
- **The correlation model is simple:** only the beamW–thickness correlation is built in. Etch bias also couples the notch size to the beam width (over-etch enlarges the notch and narrows the beam). Add it as another `ft.corr` row with a **negative** rho, e.g. `{'beamW','notchHy',-0.5}`, if you want that effect.
- **Surrogate numbers are fake.** The surrogate's model of eval 89 has almost no gap, so a dry run shows mostly `no_gap` and NaN relative spreads. That is a property of the fake model, not of the design.

See also `bayesopt_rib2.m`, `unitCellAdapter_rib2.m`, `completeGap.m`, `bayesopt_README.md`.
