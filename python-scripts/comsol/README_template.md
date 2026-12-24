# Building the COMSOL unit-cell template (`omc_unitcell.mph`)

Build this ONCE in the COMSOL 6.2 GUI on your Mac, then the Python/MATLAB
drivers just set parameters and solve. One geometry serves BOTH the optical and
mechanical studies, so fabrication corrections (fillets, sidewall angle) are
applied identically to both physics -- this is the main reason to do optics in
COMSOL too rather than only MPB.

## 1. Global parameters  (Model > Parameters)
| name | expr | meaning |
|------|------|---------|
| a  | 500[nm]  | lattice constant (period along z) |
| w  | 700[nm]  | beam width (y) |
| t  | 220[nm]  | beam thickness (x) |
| hx | 150[nm]  | hole semi-axis along z |
| hy | 250[nm]  | hole semi-axis along y |
| kF | 0[1/m]   | Floquet wavevector along z (swept by driver) |

## 2. Geometry  (one period; meshable as a single unit cell)
1. Block: width = w (y), depth/length = a (z), height = t (x), centered at origin.
2. Elliptic cylinder (or revolved ellipse) through the thickness x, semi-axes
   hx (z) and hy (y), centered at origin; subtract (Boolean Difference) from the
   block to make the air hole.
3. (Fabrication option) add fillets to hole/edges; add a slight sidewall angle
   by drafting the block faces. Keep these parametric.

## 3. Material
Diamond: density 3515[kg/m^3]. The shipped hole templates
(`omc_unitcell.mph`, `omc_unitcell_iso.mph`) are saved with an ISOTROPIC
diamond (material `mat1` "Diamond (100)", group "Young's modulus and
Poisson's ratio": E = 1050[GPa], nu = 0.1; Linear Elastic Material `lemm1`
Isotropic). The Python pipeline replaces it at run time, before every
mechanical solve, with the cubic tensor of `configs/materials.yaml`
(C11=1076[GPa], C12=125[GPa], C44=577[GPa]; `comsol_client.set_cubic_elasticity`:
global parameters C11/C12/C44/rxt/Cani/dCrot/gCrot, an "Anisotropic, Voigt
notation" group on the diamond material, `lemm1` Anisotropic / from material),
so a rebuilt template needs no anisotropic material of its own. The model
frame is thickness x, width y, beam z, and the model axes are the cube axes
(beam along <100>); the run config's `rxtal_deg: 45` rotates the crystal
about x (beam along <110>). Keep the material label starting with "Diamond"
and the tags `solid` / `lemm1`: the pipeline finds them by these names.
`elastic: iso` in the run config keeps the template's isotropic material.
This holds for `run_one.py`, `run_loop.py` and `run_opt_comsol.py`.
`comsol_batch.py` can only set global parameters, so it refuses the
mechanical studies of these isotropic templates unless
`--keep-template-elasticity`.
For optics set n = 2.386 (relative permittivity 5.693); the Python drivers
write the value of `configs/materials.yaml` before every optical solve
(`comsol_client.set_diamond_index`), whatever the template stores.

## 4. Mechanical study  ("Study 1")
- Physics: **Solid Mechanics**.
- The two faces normal to z (z = +-a/2): **Periodic Condition > Floquet
  periodicity**, k-vector = (0,0,kF). The x and z... (free surfaces elsewhere:
  the beam is suspended, so y- and x-normal outer faces are FREE/traction-free).
- Study: **Eigenfrequency**. Search for `n_bands` (e.g. 12) eigenfrequencies
  "around" 8[GHz] (use the shift/search-around-value option).
- (Optional) define integration coupling `intop1` over the domain to evaluate
  `ux^2, uy^2, uz^2` so the driver can classify the breathing (even-even) family.

## 5. Optical study  ("Study 2")  -- optional, for fabrication-aware optics
- Physics: **Electromagnetic Waves, Frequency Domain** (or Mode Analysis).
- Floquet periodicity on the z-faces, k = (0,0,kF). Outer x/y faces:
  scattering / PML padding region of air so guided modes decay.
- Study: **Mode Analysis / Eigenfrequency** searching `n_bands` modes near
  193.4[THz] (1550 nm). Filter TE-like (Ey-dominant, y-even) modes.

## 6. Save as `comsol/omc_unitcell.mph`
The drivers (`src/acoustic_comsol.py`, `src/optical_comsol.py`,
`comsol/omc_mechanical_livelink.m`) reference parameter names a,w,t,hx,hy,kF and
study names "Study 1" / "Study 2". Keep these names or update the drivers.

## Sweep convention
The driver sets `kF = pi*s/a` for `s` in (0, 1] to walk Gamma->X, where
`s = k_z*a/pi` is the normalized wavevector and the zone edge X is at `s = 1`.
