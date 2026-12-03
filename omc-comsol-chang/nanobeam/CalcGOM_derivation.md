# How `CalcGOM.m` computes the optomechanical coupling rate $g_0$

This note explains the physics and the arithmetic in
`omc-comsol-chang/nanobeam/CalcGOM.m` (411 lines), line by line where it
matters. The same file is now also at `omc-comsol-master/nanobeam/CalcGOM.m`;
the two copies are byte-identical. It also covers the helper code `CalcGOM`
depends on, all taken from `omc-comsol-chang/nanobeam/`: `SolveNanobeamFEM.m`
(effective mass, $x_\mathrm{zpf}$), `SetupNanobeamFEM.m` (materials, symmetry
boundary conditions, mechanical PML), `BuildNanobeamFEM.m` (reduced geometry,
boundary selections), `RotateXtalTensor.m` and `LoadMaterialParams.m`.

Each section first says **what the code does** and then, in a separate
**Possible issue** note, anything that looks questionable. All possible issues
are collected again in Section 8. Section 9 lists what changed relative to the
older `omc-comsol-master` version of `CalcGOM.m` (325 lines). That includes
the $\lvert\hat n\cdot\mathbf D\rvert^2$ fix of 2026-12-03 (branch `In_dev`),
which changes `gMB`/`gOM` on curved and tilted faces.

Coordinates used throughout the code: $x$ = beam axis, $y$ = beam width,
$z$ = thickness (the normal of the diamond film).

---

## 0. Where `CalcGOM` sits in the pipeline

`RunNanobeamFEM.m:170` calls

```matlab
[ds,model] = CalcGOM(ds,model,1,ds.mfem.locInd);
```

The same call appears in `OptimizeNanobeamRect.m`, `OptimizeNanobeamTri.m` and
`OptimizeNanobeamSnowflake.m`. It runs after `SolveNanobeamFEM` has computed the
optical eigenmodes (dataset `odset`) and the mechanical eigenmodes (dataset
`mdset`) on **the same COMSOL geometry** (tag `P.geomname = 'beam'`,
`BuildNanobeamFEM.m:53`). So in normal use, `oModes = 1` (the first optical
solution) and `mModes` = the localized mechanical modes.

`CalcGOM` builds **Join datasets** (`CalcGOM.m:106-156`): `jdset_bnd` for
surfaces and `jdset_vol` for volumes. Each pairs one optical solution
(`data1(...)`, set with `solnum`) with one mechanical solution (`data2(...)`,
set with `solnum2`, lines 212-213 and 219-220). With them, a single COMSOL
expression can multiply optical fields and mechanical displacements or strains
and integrate the product with `mphint2`.

---

## 1. Setup and definitions

### 1.1 The coupling rate and its sign

Let $\omega_o(\alpha)$ be the optical resonance frequency as a function of a
mechanical amplitude coordinate $\alpha$. Then

$$
g_\mathrm{OM} \equiv \frac{d\omega_o}{d\alpha},\qquad g_0 = g_\mathrm{OM}\,x_\mathrm{zpf}.
$$

Many reviews (e.g. Aspelmeyer, Kippenberg, Marquardt, RMP 2014) write
$g_0 = -(\partial\omega/\partial x)\,x_\mathrm{zpf}$.

**What the code does.** Both contributions come from first-order perturbation
theory for $\delta\omega$, and nothing flips the sign afterwards. So the code's
`cpl.gOM` is $+\,(d\omega_o/d\alpha)\,x_\mathrm{zpf}$ (the convention of Chan
et al. 2012). The explicit `-` on line 226 is the minus sign of the Johnson
formula, not a convention flip (see Section 2).

**Physical meaning of the sign.** A COMSOL eigenvector is defined only up to a
factor ($\mathbf u\to-\mathbf u$ is an equally valid eigenvector). So the
absolute sign of `gOM` carries no meaning. Only the **relative** sign of `gMB`
and `gPE` is physical, because both are computed from the same $\mathbf u$.

### 1.2 Units: the code uses $\nu_o$, not $\omega_o$

`wO = c./lambdaAll` (`CalcGOM.m:160`), with
`ofem.lambdaAll = -2*pi*c./Im(eig)` (`SolveNanobeamFEM.m:201`). So `wO` is the
ordinary frequency $\nu_o=\omega_o/2\pi$ in Hz, not the angular frequency.
Every $g$ is linear in $\omega_o$, so **all `cpl.g*` fields are $g/2\pi$ in Hz**.
The `cpl.breakdown` columns named `*_Hz` (Section 7.2) are the same thing. The
printout at lines 316-319 multiplies by `1e-3` and labels the result "kHz", so
it shows $g_0/2\pi$ in kHz. This is consistent and is the usual reporting
convention. Keep it in mind if you reuse the numbers in a formula that expects
$\omega$.

### 1.3 Zero-point fluctuation and effective mass (`mfem.xzpf`)

`CalcGOM.m:167` only copies `mfem.xzpf`. The value is computed in
`SolveNanobeamFEM.m:425-428`:

```matlab
dispSqInt = mphint2(model,'solid.disp^2','volume','dataset','mdset','selection',bdom,'solnum','all');
dispSqMax = mphmax (model,'solid.disp^2','volume','dataset','mdset','selection',bdom,'solnum','all');
mfem.meff = symFac*P.rho*(dispSqInt./dispSqMax);
mfem.xzpf = sqrt(hbar./(2.*mfem.meff.*2.*pi.*mfem.freqs));
```

In formulas:

$$
m_\mathrm{eff} = \mathrm{symFac}\;\rho\,
\frac{\int_{V_\mathrm{red}}\lvert\mathbf u\rvert^2\,dV}{\max\lvert\mathbf u\rvert^2}
= \frac{\int_{V_\mathrm{full}}\rho\lvert\mathbf u\rvert^2\,dV}{\max\lvert\mathbf u\rvert^2},
\qquad
x_\mathrm{zpf} = \sqrt{\frac{\hbar}{2\,m_\mathrm{eff}\,\Omega_m}},\quad \Omega_m = 2\pi f_m .
$$

Here $f_m$ = `mfem.freqs` $=\lvert\mathrm{Im}\,\lambda_\mathrm{eig}\rvert/2\pi$
in Hz (`SolveNanobeamFEM.m:393`), and $\Omega_m=2\pi f_m$ is correctly angular.
$\rho = 3500$ kg/m³ for diamond (`LoadMaterialParams.m:16-18`). `symFac` is
the same factor as `CalcGOM.m:48` (`SolveNanobeamFEM.m:25`). It turns the
integral over the simulated reduced domain into the full-structure mass
(Section 4). `bdom = mfem.dia_domind` (`SolveNanobeamFEM.m:39`). When
`P.solveMechPML` is set, this includes the mechanical PML pads
(`SetupNanobeamFEM.m:141-143`).

This is the **max-displacement convention** (Eichenfield et al. 2009; Chan
et al. 2012). The amplitude coordinate $\alpha$ is the largest displacement
anywhere in the beam, and the mode energy is
$\tfrac12 m_\mathrm{eff}\Omega_m^2\alpha^2$.

**Possible issue (mechanical PML).** When `P.solveMechPML = 1` (used e.g. by
`optimize_oblong_maxdef.m:285` and `test_nanobeamRectFEM_withPML.m:68`),
`bdom` includes the PML pads. Both $\int\lvert\mathbf u\rvert^2$ and
$\max\lvert\mathbf u\rvert^2$ are then taken over the stretched-coordinate
region too. For a well-localized mode with a well-absorbing PML the pads carry
little displacement, so this should be a small effect, but it is not physical
mass.

### 1.4 The `maxDisp` normalization (`CalcGOM.m:168`) and why it cancels

`maxDisp = max|u|` is taken from the same mechanical solution. Every coupling
integral below is linear in $\mathbf u$. Dividing by `maxDisp` therefore gives
the response per unit $\alpha$, which is the same as using a mode shape
normalized to $\max\lvert\mathbf Q\rvert=1$, exactly as in Chan's formulas.
Combine this with Section 1.3:

$$
\frac{x_\mathrm{zpf}}{\max\lvert\mathbf u\rvert}
= \sqrt{\frac{\hbar}{2\,\Omega_m\int_{V_\mathrm{full}}\rho\lvert\mathbf u\rvert^2 dV}} .
$$

The reference point therefore **drops out**: $g_0$ does not depend on where the
maximum displacement sits, as a physical quantity must not. Two conditions are
needed: `maxDisp^2` must equal `dispSqMax`, and both $\mathbf u$ fields must be
the same eigenvector. In the code, `dispSqMax` is evaluated on `bdom`
(= `mfem.dia_domind`), while `maxDisp` uses `'selection','all'` on `mdset`.
Solid mechanics exists only on `mfem.dia_domind` (`SetupNanobeamFEM.m:219`), so
the two maxima should agree. The code does not check this.

### 1.5 Optical normalization and $V_\mathrm{eff}$ (`CalcGOM.m:159-164`)

$$
\texttt{LV} = \mathrm{symFac}\int_{V_\mathrm{red}}\varepsilon_0\varepsilon_r\lvert\mathbf E\rvert^2\,dV
= \int_{V_\mathrm{full}}\varepsilon\lvert\mathbf E\rvert^2\,dV .
$$

**What the code does (lines 162-163).** The integral and the maximum are taken
over the explicit domain list `[adomO, bdomO]`:

* `ofem.air_domind = P.domSel.cyl`, the air cylinder minus the beam
  (`SetupNanobeamFEM.m:184`, `BuildNanobeamFEM.m:345-358`);
* `ofem.dia_domind = P.domSel.beam` (`SetupNanobeamFEM.m:178`).

These are exactly the domains where Electromagnetic Waves is solved
(`emw.selection.set([ofem.dia_domind, ofem.air_domind])`,
`SetupNanobeamFEM.m:382`). The older master version used `'selection','all'`.

What this means for the normalization:

* **Physically, nothing changes.** The optical energy lives only where the
  optical field is solved. The scattering boundary at the cylinder surface
  (not a PML) terminates the optical domain, so there is no optical PML to
  exclude. `LV` remains $\int\varepsilon\lvert\mathbf E\rvert^2$ over the
  modelled optical volume.
* **Practically, it excludes domains that are in the geometry but not in
  `emw`.** In this tree those are the mechanical PML pads (diamond blocks at
  the beam end, `BuildNanobeamFEM.m:233-281`, present only when
  `P.solveMechPML`). `emw.normE` is not defined there. With `'all'` they would
  either add nothing or trigger an evaluation problem. The code alone does not
  show which COMSOL did. With the explicit list they are cleanly excluded.
* `LVmax` (and so `Veff`) is the maximum of $\varepsilon\lvert\mathbf E\rvert^2$
  over the same domains.

`emw.epsrAv` is the (average) relative permittivity, which equals
$\varepsilon_r$ for these isotropic materials. With the complex-amplitude
convention, `LV` is $4\times$ the time-averaged electric energy. The numerators
use the same convention, so no stray factor of 2 appears.

`cpl.Veff = (LV/max(ε|E|²)) / (λ/2n)³` (line 164) is the usual mode volume,
in units of $(\lambda/2n)^3$.

---

## 2. Moving-boundary contribution (`CalcGOM.m:172-183, 224-226`)

### 2.1 Derivation (Johnson et al. 2002)

First-order perturbation theory for Maxwell's equations (Hellmann-Feynman)
gives

$$
\delta\omega = -\frac{\omega}{2}\,
\frac{\int \mathbf E^*\cdot\delta\varepsilon\,\mathbf E\,dV}{\int\varepsilon\lvert\mathbf E\rvert^2 dV}.
$$

When a boundary moves, $\delta\varepsilon$ is nonzero only in a thin shell
around the interface. There $E_\perp$ is discontinuous, so a naive substitution
is ill-defined. Johnson et al. (PRE 65, 066611, 2002) showed that the correct
first-order result uses only the continuous field components $\mathbf E_\parallel$
and $D_\perp$:

$$
\frac{d\omega}{dq} = -\frac{\omega}{2}\,
\frac{\displaystyle\oint dA\;\frac{dh}{dq}\left[\Delta\varepsilon\,\lvert\mathbf E_\parallel\rvert^2
      - \Delta(\varepsilon^{-1})\,\lvert D_\perp\rvert^2\right]}
     {\displaystyle\int\varepsilon\lvert\mathbf E\rvert^2 dV},
\qquad
\Delta\varepsilon=\varepsilon_1-\varepsilon_2,\;\;
\Delta(\varepsilon^{-1})=\varepsilon_1^{-1}-\varepsilon_2^{-1}.
$$

Here $dh$ is the local displacement of the interface from material 1 into
material 2. For an OMC (Eichenfield et al. 2009; Chan et al. 2012), material 1
is diamond ($\varepsilon_1=\varepsilon_0 n^2$) and material 2 is air
($\varepsilon_2=\varepsilon_0$). The interface displacement is
$dh=\mathbf u\cdot\hat n$, with $\hat n$ the outward normal of the diamond.
Normalizing $\mathbf u$ by its maximum (Section 1.4):

$$
g_\mathrm{MB} = -\frac{\omega_o}{2}\,x_\mathrm{zpf}\,
\frac{\oint (\mathbf u\cdot\hat n)\left[\varepsilon_0(n^2-1)\lvert\mathbf E_\parallel\rvert^2
      - \varepsilon_0^{-1}(n^{-2}-1)\lvert D_\perp\rvert^2\right] dA}
     {\max\lvert\mathbf u\rvert\;\int\varepsilon\lvert\mathbf E\rvert^2 dV}.
$$

Both terms in the bracket are $\ge 0$, because $n^{-2}-1<0$. So moving the
diamond surface outward ($\mathbf u\cdot\hat n>0$) adds dielectric where the
field is, and $\omega$ decreases.

### 2.2 Symbol-to-code map

| Symbol | Code | Line |
|---|---|---|
| $\mathbf u\cdot\hat n$ | `data2(u*nX + v*nY + w*nZ)` (mechanical solution, material-frame normal) | 172 |
| $\lvert\mathbf E_\parallel\rvert^2$ | `abs(emw.normE)^2 - abs(nx*emw.Ex+ny*emw.Ey+nz*emw.Ez)^2` $=\lvert\mathbf E\rvert^2-\lvert\hat n\cdot\mathbf E\rvert^2$ | 173-174 |
| $\Delta\varepsilon=\varepsilon_0(n^2-1)$ | `(num2str(Dn2))*epsilon0_const`, `Dn2 = n^2-1` | 44, 173 |
| $\lvert D_\perp\rvert^2=\lvert\hat n\cdot\mathbf D\rvert^2$ | `abs(nx*emw.Dx+ny*emw.Dy+nz*emw.Dz)^2` (fixed 2026-12-03, see 2.3) | 181-182 |
| $\Delta(\varepsilon^{-1})=\varepsilon_0^{-1}(n^{-2}-1)$ | `(num2str(Dn2_1))/epsilon0_const`, `Dn2_1 = 1/n^2-1` | 45, 181 |
| $\oint\ldots dA$ over the diamond-air interface | `mphint2(model,MB,'surface','dataset','jdset_bnd',...)` on boundaries `bndsM` | 78-98, 224 |
| $\int\varepsilon\lvert\mathbf E\rvert^2 dV$ (full structure) | `LV(oIdx)` | 162 |
| $\max\lvert\mathbf u\rvert$ | `maxDisp(mIdx)` | 168 |
| $\omega_o/2$ | `0.5*wO(oi)` (that is, $\nu_o/2$, see Section 1.2) | 160, 226 |
| leading $-$ and the symmetry multiplicity | `-sgnCpl` | 61, 226 |
| $x_\mathrm{zpf}$ | `cpl.xzpf(mi)` | 167 |

The resulting line is

```matlab
cpl.gMB(oi,mi) = -sgnCpl*cpl.xzpf(mi)*0.5*wO(oi)*(LMB/LV(oIdx)/maxDisp(mIdx));   % line 226
```

which is the formula above, with the reduced-domain surface integral `LMB`
multiplied by `sgnCpl` to obtain the full-structure integral (Section 4).

`n = ofem.n{end}` = `P.nbeam` (`CalcGOM.m:42`, `SetupNanobeamFEM.m:162`).
`omc-comsol-chang/nanobeam/LoadMaterialParams.m:29-31` sets `P.nbeam = 2.386`
**only if `P.nbeam` is absent**. A value set by the caller (e.g. the visible
2.4028) is kept and enters $g_0$ through $n^2-1$, $n^{-2}-1$, $n^4$ and the
optical mode itself (see Section 9). The permittivity contrast is written as
numeric literals via `num2str`, which keeps about 5 significant digits. The
resulting relative error is about $10^{-5}$, which is negligible.

### 2.3 Remarks

* $\mathbf E_\parallel$ and $D_\perp$ are continuous across the interface, so
  the exact Johnson integrand does not depend on which side COMSOL evaluates on.
* Only $\mathbf u\cdot\hat n$ is odd in $\hat n$. The optical bracket uses $\hat n$
  only quadratically. So the **sign** of `gMB` depends on `nX,nY,nZ` pointing
  out of the diamond on every face of `bndsM`.
* **$D_\perp$ term (lines 175-182).** The code now evaluates
  $\lvert\hat n\cdot\mathbf D\rvert^2$ as `abs(nx*emw.Dx+ny*emw.Dy+nz*emw.Dz)^2`
  (lines 181-182). This mirrors the $\hat n\cdot\mathbf E$ term on line 174 and
  matches the Johnson formula on every face, including curved and tilted ones.
  $\hat n\cdot\mathbf D$ is continuous across the interface, so the term no
  longer depends on which side COMSOL evaluates. Lines 175-180 are a dated
  comment recording the change.
* **History (fixed 2026-12-03, branch `In_dev`).** Before the fix, the
  expression was `abs(nx*emw.Dx)^2+abs(ny*emw.Dy)^2+abs(nz*emw.Dz)^2`, i.e.
  $\sum_i n_i^2\lvert D_i\rvert^2$. That form is wrong for two reasons:
  * $\lvert\hat n\cdot\mathbf D\rvert^2=\sum_i n_i^2\lvert D_i\rvert^2
    +2\sum_{i<j}n_in_j\,\mathrm{Re}(D_iD_j^*)$, so the old form dropped the
    cross terms. It was exact only on faces whose normal lies along a
    coordinate axis (top, bottom and sidewalls of a rectangular beam), and
    wrong on the **elliptical hole walls** and the tilted sidewalls of
    `'tri'` cross-sections.
  * On such faces it also mixed in tangential components of $\mathbf D$. These
    are discontinuous across the interface, so the old result depended on the
    evaluation side.

  `gMB` and `gOM` values computed before 2026-12-03 are therefore **not
  comparable** to new values for geometries with curved or tilted faces.
  Contributions from axis-aligned faces are unchanged.
* **Possible issue (normal orientation, line 172).** `nX` is evaluated on the
  beam-air faces. In the geometry these are interior boundaries, because the
  air cylinder is a domain. The code does not show whether COMSOL orients `nX`
  outward from the diamond on every one of these faces, or by each face's
  up/down orientation. If any face is oriented inward, its contribution to `gMB`
  has the wrong sign. A quick check: compare against `solid.nX` (the
  physics-defined outward normal), or run a uniform-dilation sanity test where
  $d\omega/d\alpha<0$ is known.

---

## 3. Photoelastic contribution (`CalcGOM.m:185-206, 230-289`)

### 3.1 Derivation

Write the optical impermeability as $B=\varepsilon_r^{-1}$. The strain-optic
(Pockels) relation is

$$
\Delta B_{ij} = p_{ijkl}\,S_{kl}.
$$

For an optically isotropic background $\varepsilon_r=n^2$, so
$\Delta\varepsilon_r=-\varepsilon_r\,\Delta B\,\varepsilon_r$ and

$$
\Delta\varepsilon_{ij} = -\varepsilon_0\,n^4\,p_{ijkl}\,S_{kl}.
$$

Insert this into the perturbation formula of Section 2.1:

$$
\delta\omega = -\frac{\omega}{2}\frac{\int E_i^*\Delta\varepsilon_{ij}E_j\,dV}{\int\varepsilon\lvert\mathbf E\rvert^2dV}
= +\frac{\omega}{2}\,\frac{\varepsilon_0 n^4\int E_i^*\,(pS)_{ij}\,E_j\,dV}{\int\varepsilon\lvert\mathbf E\rvert^2dV},
$$

$$
\boxed{\,g_\mathrm{PE} = \frac{\omega_o}{2}\,x_\mathrm{zpf}\,n^4\,
\frac{\varepsilon_0\int_\mathrm{dia}\mathbf E^*\cdot(p\,S)\cdot\mathbf E\,dV}
     {\max\lvert\mathbf u\rvert\;\int\varepsilon\lvert\mathbf E\rvert^2dV}\,}
$$

This is equivalent to Chan et al. 2012,
$g_\mathrm{PE}=-\tfrac{\omega}{2}\langle\mathbf E\lvert\partial\varepsilon/\partial\alpha\rvert\mathbf E\rangle/\int\mathbf E\cdot\mathbf D$
with $\langle\mathbf E\lvert\partial\varepsilon/\partial\alpha\rvert\mathbf E\rangle=-\varepsilon_0n^4\int E_iE_jp_{ijkl}S_{kl}$.
The volume integral runs only over diamond. `jdset_vol` joins `odset_vol` on
`ofem.dia_domind` with `mdset_vol` on `mfem.dia_domind` (lines 134-156). Since
`odset_vol` is restricted to the optical diamond domain, mechanical PML pads do
not contribute to the PE integral.

### 3.2 Voigt notation used by the code

Index map (the same in COMSOL, in `RotateXtalTensor.m` and in `CalcGOM`):
$1=xx,\ 2=yy,\ 3=zz,\ 4=yz,\ 5=xz,\ 6=xy$.

* **Strain (lines 186-192):** engineering strain, $S_1=\varepsilon_{xx}$,
  $S_2=\varepsilon_{yy}$, $S_3=\varepsilon_{zz}$, $S_4=2\varepsilon_{yz}$,
  $S_5=2\varepsilon_{xz}$, $S_6=2\varepsilon_{xy}$. COMSOL's `solid.eYZ` is the
  tensor component, so `2*solid.eYZ` is the engineering shear.
* **Strain-optic matrix:** $p_{IJ}=p_{ijkl}$ with **no** factors (Nye's
  convention for the strain-optic $p$; the piezo-optic $\pi$ would carry factors
  of 2). Then $\Delta B_I=\sum_J p_{IJ}S_J$ reproduces the full tensor
  contraction. For example,
  $\Delta B_{23}=p_{2323}S_{23}+p_{2332}S_{32}=p_{44}\cdot 2\varepsilon_{yz}=p_{44}S_4$.
  The code builds $\Delta B_I$ as the string `pS{I}` (lines 249-271), keeping
  only nonzero $p'_{IJ}$.
* **Field contraction (lines 195-200, 278-280):** $\Delta B$ is a real symmetric
  matrix, so

$$
\mathbf E^*\cdot\Delta B\cdot\mathbf E
= \Delta B_1\lvert E_x\rvert^2+\Delta B_2\lvert E_y\rvert^2+\Delta B_3\lvert E_z\rvert^2
+2\Delta B_4\,\mathrm{Re}(E_yE_z^*)+2\Delta B_5\,\mathrm{Re}(E_xE_z^*)+2\Delta B_6\,\mathrm{Re}(E_xE_y^*).
$$

  `EpSEDiv` holds the first three terms and `EpSEShear` the last three. The
  explicit `2*` on the shear products is the $(ij)+(ji)$ pair. It is
  independent of the engineering-strain factor 2 inside $S_{4..6}$. Both
  factors are correct.

For the unrotated cubic tensor (`rxtal = 0`) the integrand is

$$
\begin{aligned}
\mathbf E^*\!\cdot pS\cdot\mathbf E =\;&\lvert E_x\rvert^2[p_{11}S_{xx}+p_{12}(S_{yy}+S_{zz})]
+\lvert E_y\rvert^2[p_{11}S_{yy}+p_{12}(S_{xx}+S_{zz})]
+\lvert E_z\rvert^2[p_{11}S_{zz}+p_{12}(S_{xx}+S_{yy})]\\
&+2p_{44}\left[\gamma_{yz}\mathrm{Re}(E_yE_z^*)+\gamma_{xz}\mathrm{Re}(E_xE_z^*)+\gamma_{xy}\mathrm{Re}(E_xE_y^*)\right],
\qquad \gamma_{ij}=2\varepsilon_{ij}.
\end{aligned}
$$

### 3.3 Consistency check of the prefactors

Code (line 284):

```matlab
cpl.gPEc(oi,mi,pci) = sgnCpl*cpl.xzpf(mi)*0.5*wO(oi)*(n^4*(LPEDc+LPESc)/LV(oIdx)/maxDisp(mIdx));
```

| Item | Code | Verdict |
|---|---|---|
| $\varepsilon_0$ | inside `Ex2 ... Exy` (`data1(epsilon0_const*...)`, lines 195-200) | Equivalent to $\varepsilon_0$ outside the integral. `LPED`/`LPES` then have units of energy per unit strain, just like `LV`. Consistent. |
| $n^4$ | outside, line 284; `n = P.nbeam` | Consistent with $\Delta\varepsilon=-\varepsilon_0n^4pS$. |
| $\omega/2$ | `0.5*wO(oi)` | Same as the MB term. |
| Sign | `+sgnCpl` (PE) vs `-sgnCpl` (MB) | Both follow from $\delta\omega=-\tfrac{\omega}{2}\langle\delta\varepsilon\rangle/\langle\varepsilon\rangle$. $\delta\varepsilon_\mathrm{PE}=-\varepsilon_0n^4pS$ flips the PE sign. **The relative sign is consistent.** |
| $x_\mathrm{zpf}/\max\lvert\mathbf u\rvert$ | same as MB | Consistent. |
| Denominator | `LV` (full structure) | Same as MB. |
| Completeness of $\mathbf E^*\cdot pS\cdot\mathbf E$ | 3 diagonal + 3 off-diagonal (×2) terms, with all 6×6 $p'$ entries allowed after rotation | Complete. |
| `real(Ei*conj(Ej))` | lines 198-200 | Correct for a symmetric $\Delta B$: $\Delta B_{23}(E_y^*E_z+E_z^*E_y)=2\Delta B_{23}\mathrm{Re}(E_yE_z^*)$. This holds even if $\Delta B$ carries a global complex phase from the mechanical eigenvector, because that phase factors out. The complex optical (leaky-mode) fields are handled correctly. |

**Possible issue (literature comparison, not a code bug).** Chan's published
expression (APL 2012 / thesis) has shear terms of the form
$2\,\mathrm{Re}\{E_x^*E_y\}\,p_{44}\,S_{xy}$. That is correct only if $S_{xy}$
means the **engineering** shear $\gamma_{xy}$. The code uses
$2\,\mathrm{Re}\{E_xE_y^*\}\,p_{44}\,(2\varepsilon_{xy})$, which matches the
tensor derivation above. If you compare against Chan's formula read with tensor
shear strain, the code's shear part comes out 2× larger. Check your copy of the
reference. The derivation here supports the code.

**Possible issue (phase).** If COMSOL returns a mechanical eigenvector with a
global complex phase $e^{i\phi}$, then `LMB`, `LPED` and `LPES` all carry that
phase. Everything downstream works with real parts:

* the printout (lines 316-319);
* the mechanism breakdown (lines 300-313);
* the `gMax` search (line 326);
* `cpl.breakdown` (lines 383-393).

Taking the real part shrinks the magnitude by $\cos\phi$, and the code does
not normalize the phase. With `P.solveMechPML = 1` (native COMSOL PML,
`SetupNanobeamFEM.m:318-`) the mechanical eigenproblem is non-Hermitian, so
complex eigenvectors are expected rather than exceptional. Inspecting
`imag(cpl.gOM)` will tell.

---

## 4. Symmetry handling (`CalcGOM.m:47-61, 86-98`)

### 4.1 What is actually simulated

* $x$: the half-beam $x\ge 0$ is built unless `P.asymCav`
  (`BuildNanobeamFEM.m:12-20`, `geomHalf`).
* $y$: the half-width $y\ge 0$ is always built (`BuildNanobeamFEM.m:100`,
  rectangle `[beamLen wid/2]`).
* $z$: the half-thickness is built only if `symZOn`, i.e. a `'rect'` cross-section
  with both `mevenz` and `oevenz` nonzero when both physics are solved
  (`BuildNanobeamFEM.m:286-289`).
* Mechanical BCs on the cut planes: `meven = +1` uses `SymmetrySolid`
  ($\mathbf u\cdot\hat n=0$, `SetupNanobeamFEM.m:266-`), and `meven = -1` uses
  `Antisymmetry` (`SetupNanobeamFEM.m:292-`).
* Optical BCs: PMC for `oeven = +1` (`SetupNanobeamFEM.m:390-`) and PEC for
  `oeven = -1`. `P.oeveny = -1` is labelled "TE-like" in
  `OptimizeNanobeamRect.m:128` and `test_nanobeamRectFEM.m:100`. With PEC at
  $y=0$, $E_x$ and $E_z$ are odd in $y$ and $E_y$ is even.

### 4.2 `symFac` (line 48)

$$
\mathrm{symFac}=2^{\lvert m_x\rvert+\lvert m_y\rvert+\lvert m_z\cdot[\mathrm{rect}]\rvert}
$$

This is the number of mirror copies of the reduced domain. It multiplies
integrals of **always-even** integrands ($\varepsilon\lvert\mathbf E\rvert^2$
for `LV` at line 162, $\rho\lvert\mathbf u\rvert^2$ for $m_\mathrm{eff}$), turning
them into full-structure integrals.

### 4.3 `sgnAll`, `sgnCpl` (lines 53-61)

Take a mirror $\sigma$ (for example $y\to-y$). An optical mode of definite
parity $s_o=\pm1$ transforms as $\mathbf E\to s_o\,\sigma\mathbf E(\sigma\mathbf r)$.
So the tensor $E_iE_j^*$ picks up $s_o^2=+1$ and is mirror-invariant whatever
the optical parity. A mechanical mode with parity $s_m$ gives a strain tensor,
and a scalar $\mathbf u\cdot\hat n$, that pick up $s_m$. Contract with a
mirror-invariant $p$ (see the caveat in Section 6.5) and the coupling integrand
satisfies $f(\sigma\mathbf r)=s_m f(\mathbf r)$. Hence

$$
\int_{V_\mathrm{full}} f = \Big[\sum_{\text{octants}}\;\prod_{i\in\{x,y,z\}} s_i^{(\text{octant})}\Big]\int_{V_\mathrm{red}} f
= \underbrace{\prod_{i}(1+s_{m,i})}_{\texttt{sgnCpl}}\int_{V_\mathrm{red}} f .
$$

The code builds this by brute force. `meshgrid([1 mx],[1 my],[1 mz])` lists
the 8 octants, `prod` gives each octant's sign (`sgnAll`), and `sum` gives
`sgnCpl`. A direction without a symmetry cut ($m_i=0$) contributes a factor
$(1+0)=1$. Examples:

* all three mechanical parities even: `sgnCpl = 8 = symFac`;
* `mevenx = 0` (asymmetric cavity), $y,z$ even: `sgnCpl = 4 = symFac`;
* **any** parity odd: `sgnCpl = 0`.

In $g$ the code therefore evaluates
$\mathrm{sgnCpl}\int_\mathrm{red}(\ldots)\,/\,(\mathrm{symFac}\int_\mathrm{red}\varepsilon\lvert E\rvert^2)$,
which is the full-structure ratio. $x_\mathrm{zpf}$ already uses the
full-structure mass.

**Why `sgnCpl = 0` means zero coupling.** The coupling of an optical mode to
itself involves $\lvert\mathbf E\rvert^2$-like quantities, which are even under
every mirror. A mechanical mode that is odd about any mirror plane gives equal
and opposite contributions from the two halves. This is the usual selection
rule: only mechanical modes that are fully symmetric under the cavity's point
group have nonzero $g_0$. The code still runs the integrals but multiplies them
by 0.

* `gTot = 0`, so `gMBfrac`/`gPEfrac` become `NaN` and `gCancel` becomes
  `0/eps = 0` (lines 303-313).
* Lines 343-353 store the (zero) values of the `mfem.locInd` modes as the "max".

### 4.4 Excluding the symmetry planes from the moving-boundary surface (lines 77-98)

**What the code does.** Lines 78-84 create an `AdjacentSelection` named
`beamBndsAll` on `model.geom(P.geomname)`. Its input is `beamSel` (the beam
domains, `BuildNanobeamFEM.m:333-340`) and its output is the adjacent
boundaries. Line 83 then calls `beam.runCurrent`, which rebuilds the geometry
sequence so the new selection is evaluated before line 84 reads its entities.
This set contains **all** faces of the beam domains, including the cut planes
$x=0$, $y=0$ (and $z=0$).

Lines 86-98 then remove, for each mirror plane on which both the mechanical and
the optical parity are nonzero, the faces in `P.bndSel.cylXsym`, `cylYsym` or
`cylZsym`. These are the **air-cylinder** symmetry-plane selections,
`BuildNanobeamFEM.m:431-470`. Each is a `BoxSelection` with condition
`'allvertices'` that covers the whole plane within the cylinder radius:

* `cylXsym`: $x\in[-\delta,\delta]$, $y\in[-\delta,r_\mathrm{air}+\delta]$,
  $z\in[-r_\mathrm{air}-\delta,r_\mathrm{air}+\delta]$;
* `cylYsym` and `cylZsym`: the analogous boxes for $y=0$ (over the full beam
  length, $z$ range halved if `symZOn`) and for $z=0$.

**Which faces are removed, and is `cyl*sym` a superset of the beam faces?**
Yes, as long as the air radius exceeds the beam half-width and half-thickness.
That always holds in practice: e.g. `P.airrad = 2*P.lambda + P.w/2`
(`test_nanobeamRectFEM_withPML.m:101`, `optimize_oblong_maxdef.m:316`). The
box then contains every face lying in that plane: the beam's diamond faces and
the air faces of the cylinder. `bndsM` only contains faces adjacent to the beam
domain, so `setdiff(bndsM, cylXsym)` removes exactly the beam faces on that
plane. For $x$ and $y$ this is the same set as the older `beamXsym`/`beamYsym`
(`BuildNanobeamFEM.m:392-399, 412-419`). For $z$ it is **more complete**:
`beamZsym` (`BuildNanobeamFEM.m:422-429`) uses a tiny box with
`'intersects'` near $(x,y)=(\delta,\,\min(w)/2)$, so it picks only the face(s)
touching that point. `cylZsym` picks every face on $z=0$.

**Why the planes are removed.** In the full structure these cut faces have
diamond on both sides, so $\Delta\varepsilon=0$. They are not moving dielectric
interfaces and must not enter the Johnson integral. For an even mechanical mode
$\mathbf u\cdot\hat n=0$ there anyway (SymmetrySolid), and for an odd one
`sgnCpl = 0`. So in exact arithmetic the exclusion changes nothing. Its job is
to make the result independent of how well these cancellations hold
numerically, and of the optical field values on the PMC/PEC planes. The
condition "mechanical and optical parity both nonzero" matches when the plane
is really a cut:

* always for $x$ and $y$ (except with `asymCav`, where the $x$ parities are
  forced to 0 and the full length is built);
* for $z$, exactly when `symZOn` is true.

**Dependency on `P.airrad` / `P.solveOpt`.** `P.bndSel.cylXsym`, `cylYsym` and
`cylZsym` are created only inside `if isfield(P,'airrad') && P.solveOpt`
(`BuildNanobeamFEM.m:431`). If they are absent and the corresponding parity
condition is true, MATLAB stops at line 89, 93 or 97 with "Reference to
non-existent field". In the standard flow this cannot happen, because
`CalcGOM` needs optical results, and optics in this builder already needs
`P.airrad` (`P.domSel.cyl` is also created only in that branch,
`BuildNanobeamFEM.m:345`). It does matter for other builders:

* `BuildNanobeamSnowflakeFEM.m` defines only `P.bndSel.Ysym`/`Zsym`. So
  `OptimizeNanobeamSnowflake.m`'s calls to `CalcGOM` would hit this error
  whenever the parities are nonzero. That was equally true for the older
  `beam*sym` names.
* `BuildNanobeamFEMGen.m`, `BuildNanobeamCrossShieldFEM.m` and
  `buildRibCavity.m` do define `cyl*sym`.

**The beam-end face stays in the set.** `beamXend` (the beam truncation at
$x=$ `beamLen`) is not a symmetry plane and remains in `bndsM`.

* With the default fixed end (`P.mEndBC = 'fixed'`, no mechanical PML;
  `SetupNanobeamFEM.m:238-240`), $\mathbf u=0$ there and it contributes nothing.
* With `P.solveMechPML = 1`, the beam end is glued to the PML pad. With
  `P.mEndBC = 'lowreflecting'` (default for `celltype = 'rib'`), it carries a
  low-reflecting BC. In both cases $\mathbf u\neq0$ on that face, so it adds a
  term to `LMB`. Physically it is a truncation face (diamond continues into the
  PML, or the beam is notionally infinite), not a diamond-air interface. The
  term is weighted by the optical field at the truncation, which is
  exponentially small for a cavity mode localized well inside the mirrors. It
  is therefore normally negligible, but strictly spurious. See Section 8.

---

## 5. Total coupling, mechanism breakdown and per-component split

### 5.1 $g_0=g_\mathrm{MB}+g_\mathrm{PE}$ (line 290)

The two mechanisms add as two first-order shifts of the same eigenvalue.

**Why they can partly cancel.** $g_\mathrm{MB}$ follows the sign of
$\mathbf u\cdot\hat n$ weighted by the field at the surfaces.
$g_\mathrm{PE}$ follows the sign of $-pS$ weighted by $\lvert E\rvert^2$ inside.
For diamond $p_{11}<0$ and $p_{12}>0$. Take a TE-like mode
($\lvert E_y\rvert^2$ dominant). Tensile $S_{yy}>0$ in the high-field region
gives $\delta\varepsilon_{yy}=-\varepsilon_0n^4(p_{11}S_{yy}+\ldots)>0$, so
$\omega$ decreases: the same direction as an outward-moving sidewall. In a
breathing mode, however, Poisson contraction makes $S_{xx}$ and $S_{zz}$ (and
the top/bottom surface motion $\mathbf u\cdot\hat z$) the opposite sign, and
hole walls can move in either direction. These pieces enter with opposite
signs. The net relative sign of `gMB` and `gPE` depends on the mode and must be
read from the output. As noted in 1.1, only the relative sign is meaningful.

### 5.2 Mechanism breakdown and cancellation diagnostics (lines 292-323)

**What the code does.** For each pair it takes the real parts
$G_\mathrm{MB}=\mathrm{Re}\,g_\mathrm{MB}$, $G_\mathrm{PE}=\mathrm{Re}\,g_\mathrm{PE}$
and $G=\mathrm{Re}\,g_\mathrm{OM}$ (lines 300-302) and stores

$$
\texttt{gMBfrac}=\frac{G_\mathrm{MB}}{G},\qquad
\texttt{gPEfrac}=\frac{G_\mathrm{PE}}{G},\qquad
\texttt{gCancel}=\frac{\lvert G_\mathrm{MB}\rvert+\lvert G_\mathrm{PE}\rvert}{\max(\lvert G\rvert,\mathrm{eps})}.
$$

* `gMBfrac + gPEfrac = 1`. If $G=0$ exactly, both are `NaN` (lines 303-310).
* `gCancel = 1` when MB and PE have the same sign (they reinforce).
  `gCancel > 1` when they oppose. For example, `gCancel = 3` means
  $\lvert G_\mathrm{MB}\rvert+\lvert G_\mathrm{PE}\rvert$ is three times the net,
  and one fraction is then negative.
* When `gCancel > 1.5`, lines 320-323 print an extra line
  `(MB/PE oppose: |MB|+|PE| is <x>x the net)` under the usual output.

**Interpretation.** A large `gCancel` means the design sits in a cancellation
notch: both mechanisms are individually large, but the net $g_0$ is small and
sensitive to small geometry or material errors. The two contributions scale
differently with sidewall angle, hole size, $n$ and $p$.

**Possible issue (comment only).** The code comment at lines 293-295 says the
mechanisms "routinely partially cancel" *because* `gMB` carries `-sgnCpl` and
`gPEc` carries `+sgnCpl`. Those explicit signs are just the physical
prefactors (Section 3.3). Whether the contributions actually oppose depends on
the signs of the integrals `LMB` and `LPED+LPES`, which are mode-dependent.
The diagnostic itself is computed correctly; only the stated reason is
misleading.

### 5.3 `gPEc(:,:,1..3)`: switching $p_{11}$, $p_{12}$, $p_{44}$ on one at a time (lines 202-206, 230-289)

`pcompts` is diagonal. Pass `pci` builds a cubic tensor with only one crystal
constant nonzero, rotates it with `RotateXtalTensor` and integrates. Rotation
and integration are both **linear in $p$**, so

$$
g_\mathrm{PE}(p_{11},p_{12},p_{44}) = g_\mathrm{PE}(p_{11},0,0)+g_\mathrm{PE}(0,p_{12},0)+g_\mathrm{PE}(0,0,p_{44}),
$$

and lines 287-289 just sum. The commented-out row at line 205 is the
"all-at-once" alternative. The same three numbers appear in `cpl.breakdown` as
`gPE_p11_Hz`, `gPE_p12_Hz` and `gPE_p44_Hz` (lines 391-393).

How to read the slots: they are labelled by **crystal-frame** constants, not by
the rotated matrix entries. At `rxtal = 45`, for instance, the "$p_{11}$ slot"
uses the rotated tensor of $(p_{11},0,0)$, which has
$p'_{11}=p'_{12}=p'_{66}=p_{11}/2$ and $p'_{33}=p_{11}$. The "$p_{44}$ slot"
has $p'_{11}=p_{44}$, $p'_{12}=-p_{44}$, $p'_{66}=0$ and $p'_{44}=p'_{55}=p_{44}$.
So at 45° the $p_{44}$ slot contains no in-plane-shear ($\gamma_{xy}$)
coupling at all.

---

## 6. `P.rxtal` (file-name tag `rxt45o`): crystal orientation

### 6.1 Input format

`rxtal` is **one scalar angle in degrees**. `RotateXtalTensor.m:10` converts it
with `rxtal*pi/180`. It is not a set of Euler angles and not a matrix. It is a
single rotation about the film normal $z\parallel[001]$. Typical settings:

* `OptimizeNanobeamRect.m` assigns `P.rxtal = 45` twice (lines 122 and 147);
* `OptimizeNanobeamTri.m:141` uses `P.rxtal = 45`;
* `test_nanobeamRectFEM.m:94` and `test_nanobeamRectFEM_withPML.m:90` use `0`.

`CreateFileBase.m:209` prefixes file names with `rxt<angle>o_` when
`P.rxtalInFilename` is set. `RotateXtalTensor.m` is identical in
`omc-comsol-chang/nanobeam/`, `omc-comsol-chang/` and
`omc-comsol-master/nanobeam/`.

### 6.2 What rotation it applies

`RotateXtalTensor.m:16-21` builds

$$
K(\theta)=\begin{pmatrix}
c^2 & s^2 & 0 & 0 & 0 & 2sc\\
s^2 & c^2 & 0 & 0 & 0 & -2sc\\
0&0&1&0&0&0\\
0&0&0&c&-s&0\\
0&0&0&s&c&0\\
-sc & sc & 0&0&0& c^2-s^2
\end{pmatrix},\quad c=\cos\theta,\ s=\sin\theta,
$$

and line 39 applies $T' = K\,T\,K^\mathsf T$. A $1\times21$ COMSOL-ordered
input (the elasticity `P.D`) is first unpacked to $6\times6$ (lines 24-33), and
the second output `TL` repacks it.

$K$ is the **Bond stress-transformation matrix** (Nye; Auld; Ting) for the
direction-cosine matrix
$a=\begin{pmatrix}c&s&0\\-s&c&0\\0&0&1\end{pmatrix}$. I checked this
numerically: $KpK^\mathsf T$ agrees with the full fourth-rank transformation
$p'_{ijkl}=a_{i\alpha}a_{j\beta}a_{k\gamma}a_{l\delta}p_{\alpha\beta\gamma\delta}$
to $10^{-16}$ at $\theta=30^\circ$, and **not** with the opposite rotation sense
($a^\mathsf T$). The simulation axes, expressed in crystal coordinates, are
therefore

$$
\hat x_\mathrm{sim}=\cos\theta\,[100]+\sin\theta\,[010],\quad
\hat y_\mathrm{sim}=-\sin\theta\,[100]+\cos\theta\,[010],\quad
\hat z_\mathrm{sim}=[001].
$$

* `rxtal = 0`: beam along [100], width along [010] (a (001) film, beam on a cube axis).
* `rxtal = 45`: beam along [110], width along $[\bar110]$, thickness along [001].
  `rxtal = -45` gives the identical tensor because of the cubic 4-fold axis.

The same $K$ is correct for both $c_{IJ}$ and $p_{IJ}$. Each relates a
"tensor-like" Voigt quantity (stress, or $\Delta B$, with no factors) to
**engineering** strain, and both are contracted without factors.

### 6.3 Rotated cubic tensor

With the anisotropy $A \equiv p_{11}-p_{12}-2p_{44}$ (isotropy means
$p_{44}=(p_{11}-p_{12})/2$; the factor 2 comes from $p_{44}$ multiplying the
engineering shear on the Voigt diagonal), the nonzero entries are:

$$
\begin{aligned}
p'_{11}=p'_{22}&=p_{11}-\tfrac{A}{2}\sin^2 2\theta, &
p'_{12}&=p_{12}+\tfrac{A}{2}\sin^2 2\theta, &
p'_{66}&=p_{44}+\tfrac{A}{2}\sin^2 2\theta,\\
p'_{16}=-p'_{26}&=-\tfrac{A}{4}\sin 4\theta, &
p'_{13}=p'_{23}&=p_{12},\;\;p'_{33}=p_{11}, &
p'_{44}=p'_{55}&=p_{44}.
\end{aligned}
$$

(I verified these closed forms against `K*p*K'`, including the sign of $p'_{16}$.)

At $\theta=45^\circ$:

$$
p'(45^\circ)=\begin{pmatrix}
\tfrac{p_{11}+p_{12}}{2}+p_{44} & \tfrac{p_{11}+p_{12}}{2}-p_{44} & p_{12} &0&0&0\\
\tfrac{p_{11}+p_{12}}{2}-p_{44} & \tfrac{p_{11}+p_{12}}{2}+p_{44} & p_{12} &0&0&0\\
p_{12}&p_{12}&p_{11}&0&0&0\\
0&0&0&p_{44}&0&0\\0&0&0&0&p_{44}&0\\
0&0&0&0&0&\tfrac{p_{11}-p_{12}}{2}
\end{pmatrix}.
$$

**Diamond values used by the code.** `omc-comsol-chang/nanobeam/LoadMaterialParams.m:34-41`
gives $p_{11}=-0.25$, $p_{12}=0.043$, $p_{44}=-0.172$. They are forced to
these values even if `P` had others. The values are the same in
`omc-comsol-chang/LoadMaterialParams.m` and in the master copy. So $A=+0.051$.
Numbers from the code's own $K$:

| entry | 0° ([100] beam) | 22.5° | 45° ([110] beam) |
|---|---|---|---|
| $p'_{11}=p'_{22}$ | −0.2500 | −0.26275 | −0.2755 |
| $p'_{12}$ | 0.0430 | 0.05575 | 0.0685 |
| $p'_{13}=p'_{23}$ | 0.0430 | 0.0430 | 0.0430 |
| $p'_{33}$ | −0.2500 | −0.2500 | −0.2500 |
| $p'_{44}=p'_{55}$ | −0.1720 | −0.1720 | −0.1720 |
| $p'_{66}$ | −0.1720 | −0.15925 | −0.1465 |
| $p'_{16}=-p'_{26}$ | 0 | −0.01275 | 0 (about $10^{-18}$ round-off) |

At 45° the round-off $p'_{16}\sim10^{-18}$ passes the `~= 0` test (line 254)
and is written into the COMSOL expression. It is harmless.

### 6.4 How the orientation changes $g_\mathrm{PE}$

Going from 0° to 45° changes
$\Delta p'=\tfrac{A}{2}\,(-1,+1,+1)$ on the $(11,22)$, $(12,21)$ and $(66)$
entries. The integrand changes by

$$
\Delta\!\left[\mathbf E^*\!\cdot pS\cdot\mathbf E\right]_{45^\circ-0^\circ}
= \frac{A}{2}\Big[(\lvert E_y\rvert^2-\lvert E_x\rvert^2)(S_{xx}-S_{yy})
+2\,\mathrm{Re}(E_xE_y^*)\,\gamma_{xy}\Big].
$$

Terms involving $E_z$, $S_{zz}$, $\gamma_{yz}$ and $\gamma_{xz}$ are unchanged.
For a **TE-like ($E_y$-dominated) mode** the dominant integrand is
$\lvert E_y\rvert^2[p'_{12}S_{xx}+p'_{11}S_{yy}+p_{12}S_{zz}]$, i.e.

$$
\lvert E_y\rvert^2\,[\,0.043\to0.0685\;S_{xx}\;\;-0.25\to-0.2755\;S_{yy}\;+0.043\,S_{zz}\,].
$$

A breathing mode puts large strain into $S_{yy}$ (the width), often with
$S_{xx}$ of the opposite sign. Then both changes push in the same direction as
the leading $p_{11}S_{yy}$ term. The [110] orientation increases
$\lvert g_\mathrm{PE}\rvert$ by roughly $(A/2)\lvert S_{xx}-S_{yy}\rvert$ relative
to $\lvert p_{11}S_{yy}+p_{12}(S_{xx}+S_{zz})\rvert$, at most about 10-20% for
diamond. The real change needs the simulated fields. For diamond $A$ is only
about 20% of $\lvert p_{11}\rvert$, so the photoelastic anisotropy itself is
modest. The larger orientation effect usually comes from the stiffness tensor
(6.6). The `gPE_p11/p12/p44_Hz` columns of `cpl.breakdown` let you see which
crystal constant carries the change.

At intermediate angles, $p'_{16}\neq0$ couples $\lvert E_x\rvert^2,\lvert E_y\rvert^2$
to $\gamma_{xy}$ and $\mathrm{Re}(E_xE_y^*)$ to $S_{xx},S_{yy}$.

### 6.5 Caveat: symmetry reduction requires a multiple of 45°

The parity argument in 4.3 and the mirror BCs in `SetupNanobeamFEM.m` require
the rotated $p'$ and $c'$ to be invariant under $x\to-x$ and $y\to-y$. That
holds only when $p'_{16}=c'_{16}=0$, i.e. $\theta\in\{0^\circ,45^\circ,90^\circ,\ldots\}$,
where the cut planes are crystal mirror planes ({100} or {110}). For other
angles the quarter-model with symmetric/antisymmetric BCs is not a valid
reduction, and neither are `symFac`/`sgnCpl`. The code does not check this.

### 6.6 Moving-boundary term: unaffected directly; rxtal also rotates the stiffness

* **MB:** lines 172-183 involve only geometry, $\hat n$, $\mathbf u$ and the
  isotropic optical $n$. Diamond is optically isotropic, so `rxtal` does not
  enter $g_\mathrm{MB}$ explicitly.
* **Indirect effect through the mechanics.** `SetupNanobeamFEM.m:112-117`
  rotates the elasticity tensor `P.D` with the same function, and lines 208-211
  switch Solid Mechanics to "Anisotropic, Voigt", **but only if `P.D` exists**.
  `P.D` exists when `P.anisoMat` is set (`LoadMaterialParams.m:80-82`; e.g.
  `test_nanobeamRectFEM_withPML.m:10`, `optimize_oblong_maxdef.m:244`) or when it
  is set explicitly (e.g. `OptimizeNanobeamRect.m:145`). With
  $c_{11},c_{12},c_{44}=1076,125,578$ GPa ($A_c=c_{11}-c_{12}-2c_{44}=-205$ GPa,
  `LoadMaterialParams.m:24-26`), I computed from the same $K$:

  | | 0° | 45° |
  |---|---|---|
  | $c'_{11}=c'_{22}$ (GPa) | 1076 | 1178.5 |
  | $c'_{12}$ (GPa) | 125 | 22.5 |
  | $c'_{66}$ (GPa) | 578 | 475.5 |
  | Young's modulus along the beam (GPa) | 1050 | 1164 |
  | in-plane Poisson $\nu_{xy}$ | 0.104 | 0.007 |
  | $\nu_{xz}$ | 0.104 | 0.115 |

  So rotating to [110] stiffens the beam axis and nearly removes in-plane
  Poisson coupling. This shifts $\Omega_m$, changes $m_\mathrm{eff}$ (through
  the mode shape) and therefore $x_\mathrm{zpf}$, and changes the
  $S_{xx}/S_{yy}$ ratio and the surface motion. Both $g_\mathrm{MB}$ and
  $g_\mathrm{PE}$ change through $\mathbf u$. The $p$ and $c$ rotations use the
  same $\theta$ and are consistent.
* If `P.D` is **absent**, the mechanics is isotropic ($E=1050$ GPa, $\nu=0.2$,
  `SetupNanobeamFEM.m:128-132`), while `CalcGOM` still rotates $p$. The model
  is then only partly anisotropic.
* The rotated `P.D` is also what the native mechanical PML uses for its
  reference wave speed when `P.PMLWaveSpeed` is not given
  (`v_ref = sqrt(P.D(1)/P.rho)`, `SetupNanobeamFEM.m:342`). At 45°, `P.D(1)`
  is $c'_{11}=1178.5$ GPa rather than 1076 GPa.
* `SetupNanobeamFEM.m:115-116` stores the **rotated** `P.D` back into `ds.P`.
  Calling Setup again with `ds.P` would rotate it twice. `CalcGOM` reads
  `P.p11/p12/p44`, which are never rotated in place, so `CalcGOM` itself cannot
  double-rotate.
* **Elsewhere:** `CalcStrCplSiV.m:35, 119-121` and `rotateStrainIntoSiV.m:46,
  122-123` build `RZ` from `cos(rxtal)` with `rxtal = P.rxtal` in **degrees**,
  and I see no deg-to-rad conversion in those files. This does not affect
  $g_0$, but it looks like a bug in the SiV strain-coupling path.

---

## 7. Reference tables

### 7.1 Code variable to symbol

| Variable | Symbol / meaning | Defined at |
|---|---|---|
| `c`, `hbar` | $c$, $\hbar$ | 33-34 |
| `n` | $n_\mathrm{dia}$ = `P.nbeam` (2.386 by default) | 42 |
| `Dn2`, `Dn2_1` | $n^2-1$, $n^{-2}-1$ | 44-45 |
| `rho` | $\rho$ (unused in `CalcGOM`; $m_\mathrm{eff}$ comes from Solve) | 43 |
| `symFac` | number of mirror copies, $2^{\sum\lvert m_i\rvert}$ | 48 |
| `sgnAll`, `sgnCpl` | octant signs; $\prod_i(1+m_i)$ | 60-61 |
| `bdomM`, `adomO`, `bdomO` | mechanical diamond domains; optical air and diamond domains | 68-70 |
| `bndsM` | beam faces minus the cut planes (diamond-air interfaces + beam end) | 78-98 |
| `wO` | $\nu_o=c/\lambda$ (Hz, **not** $\omega$) | 160 |
| `LV` | $\int_\mathrm{full}\varepsilon\lvert\mathbf E\rvert^2dV$ over `[adomO,bdomO]` | 162 |
| `LVmax` | $\max\varepsilon\lvert\mathbf E\rvert^2$ over `[adomO,bdomO]` | 163 |
| `cpl.xzpf` | $x_\mathrm{zpf}=\sqrt{\hbar/2m_\mathrm{eff}\Omega_m}$ | 167 (from `SolveNanobeamFEM.m:428`) |
| `maxDisp` | $\max\lvert\mathbf u\rvert$ | 168 |
| `mDispExpr` | $\mathbf u\cdot\hat n$ | 172 |
| `oEtExpr` | $\Delta\varepsilon\lvert\mathbf E_\parallel\rvert^2$ | 173-174 |
| `oDnExpr` | $\Delta(\varepsilon^{-1})\lvert D_\perp\rvert^2$ $=\lvert\hat n\cdot\mathbf D\rvert^2$ (fixed 2026-12-03; see 2.3) | 181-182 |
| `MB` | Johnson integrand | 183 |
| `S{1..6}` | Voigt engineering strain $S_I$ | 186-192 |
| `Ex2..Exy` | $\varepsilon_0\lvert E_i\rvert^2$, $\varepsilon_0\mathrm{Re}(E_iE_j^*)$ | 195-200 |
| `pcompts` | one-at-a-time switches for $p_{11},p_{12},p_{44}$ | 202-204 |
| `wM` | $f_m$ (Hz) | 221 |
| `p`, `pR` | cubic $p_{IJ}$ (crystal frame), rotated $p'_{IJ}=KpK^\mathsf T$ | 236-242 |
| `pS{I}` | $\Delta B_I=\sum_J p'_{IJ}S_J$ | 249-271 |
| `EpSEDiv`, `EpSEShear` | diagonal and off-diagonal parts of $\varepsilon_0\mathbf E^*\cdot pS\cdot\mathbf E$ | 278-280 |
| `gMBr`, `gPEr`, `gTot` | $\mathrm{Re}\,g_\mathrm{MB}$, $\mathrm{Re}\,g_\mathrm{PE}$, $\mathrm{Re}\,g_\mathrm{OM}$ | 300-302 |

### 7.2 Fields of `ds.cpl` and the printed line

All `g*` values are $g/2\pi$ in **Hz**. They may be complex unless the name
says "real". Matrices are indexed by absolute solution numbers `(oi, mi)`, and
entries not computed are zero-filled by MATLAB. Because `cpl` is initialized
from an existing `ds.cpl` (lines 18-22), entries can also be left over from an
earlier call. `cpl.breakdown` lists only the pairs computed in this call. All
integrals are over the **reduced** domain unless stated otherwise.

| Field | Meaning |
|---|---|
| `Veff` | optical mode volume in units of $(\lambda/2n)^3$, one per `oModes` entry |
| `xzpf` | $x_\mathrm{zpf}$ (m) for every mechanical solution |
| `LMB(oi,mi)` | $\oint_\mathrm{red}(\mathbf u\cdot\hat n)[\ldots]dA$, raw (un-normalized $\mathbf u$, no `sgnCpl`) |
| `gMB(oi,mi)` | moving-boundary $g_0/2\pi$ |
| `gPEc(oi,mi,k)` | photoelastic $g_0/2\pi$ from crystal-frame constant $k$ = 1: $p_{11}$, 2: $p_{12}$, 3: $p_{44}$ (each rotated by `rxtal`) |
| `LPED(oi,mi)`, `LPES(oi,mi)` | raw volume integrals of the diagonal and shear parts, summed over $k$ (no $n^4$, no `sgnCpl`, un-normalized) |
| `gPE(oi,mi)` | $\sum_k$ `gPEc` = photoelastic $g_0/2\pi$ |
| `gOM(oi,mi)` | `gMB + gPE` = total $g_0/2\pi$ |
| `gMBfrac(oi,mi)`, `gPEfrac(oi,mi)` | $\mathrm{Re}\,g_\mathrm{MB}/\mathrm{Re}\,g_\mathrm{OM}$ and $\mathrm{Re}\,g_\mathrm{PE}/\mathrm{Re}\,g_\mathrm{OM}$; they sum to 1; `NaN` if $\mathrm{Re}\,g_\mathrm{OM}=0$ (lines 303-310) |
| `gCancel(oi,mi)` | $(\lvert\mathrm{Re}\,g_\mathrm{MB}\rvert+\lvert\mathrm{Re}\,g_\mathrm{PE}\rvert)/\max(\lvert\mathrm{Re}\,g_\mathrm{OM}\rvert,\mathrm{eps})$: 1 = reinforcing, >1 = opposing; a warning is printed if > 1.5 (lines 313, 320-323); 0 when `sgnCpl = 0` |
| `gMax` | $\max\lvert\mathrm{Re}\,g_\mathrm{OM}\rvert$ over the loop (only if `sgnCpl ~= 0`, line 326). If `sgnCpl == 0` it is set from `mfem.locInd` (lines 343-353) and can be a vector |
| `gOMmax`, `gMBmax`, `gPEmax` | real parts of `gOM`, `gMB`, `gPE` at the `gMax` pair |
| `oSol`, `mSol` | optical and mechanical solution numbers of that pair |
| `optWvl`, `mechFreq`, `Q` | $\lambda_o$ (m), $f_m$ (Hz) and optical $Q$ of that pair |
| `breakdown` | MATLAB `table`, one row per computed `(oModes × mModes)` pair, **sorted by** $\lvert\mathrm{Re}\,g_\mathrm{OM}\rvert$ descending (lines 358-407); columns below |

`cpl.breakdown` columns (all real parts):

| Column | Content |
|---|---|
| `oSol`, `mSol` | optical and mechanical solution numbers |
| `wM_Hz` | mechanical frequency $f_m$ in Hz (ordinary frequency despite the `w`) |
| `lambda_nm` | optical wavelength in nm |
| `gMB_Hz`, `gPE_Hz`, `gOM_Hz` | $g_\mathrm{MB}/2\pi$, $g_\mathrm{PE}/2\pi$, $g_0/2\pi$ in Hz |
| `fracMB`, `fracPE` | `gMBfrac`, `gPEfrac` |
| `cancelRatio` | `gCancel` |
| `gPE_p11_Hz`, `gPE_p12_Hz`, `gPE_p44_Hz` | `gPEc(:,:,1..3)`: PE contribution of the crystal-frame $p_{11}$, $p_{12}$, $p_{44}$ (after rotation; Section 5.3) |

Row 1 of `cpl.breakdown` is the pair with the largest $\lvert g_0\rvert$, i.e.
the same pair as `gMax`/`oSol`/`mSol` when `sgnCpl ~= 0`.

Printed lines (316-323):
`wM = <f_m in GHz> GHz, g0 = <Re gMB> + <Re gPE> = <Re gOM> kHz`, plus
`(MB/PE oppose: |MB|+|PE| is <gCancel>x the net)` when `gCancel > 1.5`.
These are $g/2\pi$ in kHz, real parts only.

---

## 8. Possible issues (summary, by priority)

1. **FIXED 2026-12-03 (branch `In_dev`): $\lvert D_\perp\rvert^2$ cross
   terms.** The old code evaluated $\sum n_i^2\lvert D_i\rvert^2$. That was
   wrong on non-axis-aligned faces (elliptical hole walls, `'tri'` sidewalls)
   and depended on the evaluation side. `CalcGOM.m:181-182` now uses
   `abs(nx*emw.Dx+ny*emw.Dy+nz*emw.Dz)^2` $=\lvert\hat n\cdot\mathbf D\rvert^2$.
   **`gMB`/`gOM` values computed before this fix are not comparable** to new
   ones for geometries with curved or tilted faces. Axis-aligned faces (top,
   bottom and sidewalls of a rectangular beam) are unchanged. `gPE` is
   unaffected.
2. **Normal orientation not verified**, `CalcGOM.m:172`. The sign of each face's
   MB contribution relies on `nX,nY,nZ` pointing out of the diamond on faces
   that are interior to the geometry. Compare with `solid.nX` or run a dilation
   test.
3. **`real()` drops the eigenvector phase**: printout 316-319, breakdown
   300-313, `gMax` test 326, `cpl.breakdown` 383-393. If the mechanical
   eigenvector is complex, `|g|` is underestimated and the fractions and
   `gCancel` are computed from projected values. This is more likely with
   `P.solveMechPML = 1`. Check `imag(cpl.gOM)`.
4. **Beam-end face in the MB integral** (lines 78-98). `beamXend` is kept in
   `bndsM`. With a mechanical PML or a low-reflecting end, $\mathbf u\neq0$
   there, so a truncation face that is not a diamond-air interface adds to
   `LMB`. It is weighted by the optical field at the beam end, which is
   normally negligible for a localized cavity.
5. **Mechanical PML in $m_\mathrm{eff}$** (`SolveNanobeamFEM.m:425-427`, via
   `SetupNanobeamFEM.m:141-143`). With `P.solveMechPML`, the PML pads are
   included in $\int\rho\lvert\mathbf u\rvert^2$ and in the maximum.
6. **Symmetry and rotation**: `symFac` and `sgnCpl` (and the quarter or eighth
   model) are only valid for `rxtal` a multiple of 45° (Section 6.5). Nothing
   enforces this.
7. **z-symmetry bookkeeping**: `symFac` (line 48) masks `mevenz` by `'rect'`,
   but `ZsymVec` (line 55) uses the raw `P.mevenz`. This is consistent only
   because `SetupNanobeamFEM.m:28-29` overwrites `P.mevenz`. Separately, if
   `mevenz ~= 0` but `oevenz == 0` with both physics,
   `BuildNanobeamFEM.m:286-289` does not cut $z$, yet `symFac`/`sgnCpl` count a
   z mirror. Then `LV` and $m_\mathrm{eff}$ are doubled and $g_0$ comes out low
   by $\sqrt2$. This is a configuration edge case.
8. **Symmetry-plane selections must exist** (lines 89, 93, 97): `P.bndSel.cyl*sym`
   is defined only when `isfield(P,'airrad') && P.solveOpt`
   (`BuildNanobeamFEM.m:431`). Builders without these fields error out here;
   e.g. `BuildNanobeamSnowflakeFEM.m` defines only `Ysym`/`Zsym`.
9. **Units**: `wO` is $\nu$, not $\omega$. The outputs are $g_0/2\pi$, which
   matches the "kHz" label and the `*_Hz` breakdown columns. This is a
   convention to remember, not a bug.
10. **Robustness on repeated calls**. The hard-coded `'beam'` tag of the older
    version is gone: lines 78-84 use `P.geomname`. But line 78 still calls
    `create('beamBndsAll', ...)` unconditionally, so a second `CalcGOM` call
    on the same model fails with a duplicate-tag error. `beam.runCurrent`
    (line 83) does not change that. Separately:
    * `beam` (line 75) is the *first* geometry in the model, while the
      selection is created on `P.geomname`. These are the same object only
      when the model has one geometry, as built by `BuildNanobeamFEM.m`.
    * If `jdset_bnd` already exists (lines 129-130), `bndsM` is not re-applied.
    * Stale entries from a previous `ds.cpl` can remain in the `(oi,mi)`
      matrices (lines 18-22). `cpl.breakdown` avoids this.
11. **Misleading comment** (lines 293-295): the opposite explicit signs on
    `gMB`/`gPEc` do not by themselves imply cancellation (Section 5.2). The
    diagnostic values are correct.
12. **Minor**: `num2str` precision (about 5 significant digits) for `Dn2`,
    `Dn2_1` and `pR` (relative error about $10^{-5}$). `maxDisp` (selection
    `'all'`) and `dispSqMax` (selection `bdom`) are assumed equal (Section 1.4).
    `gMax` can be a vector when `sgnCpl == 0` (lines 343-353).
13. **Outside `CalcGOM`**: `CalcStrCplSiV.m:119-121` and
    `rotateStrainIntoSiV.m:122-123` use `cos(rxtal)` with `rxtal` in degrees.
    Rotating `P.D` inside `ds.P` (`SetupNanobeamFEM.m:115-116`) can cause a
    double rotation if Setup is re-run from `ds.P`.

---

## 9. Differences from the older `omc-comsol-master` `CalcGOM.m`

Apart from the $D_\perp$ fix (first row), the physics is unchanged. The PE
expression, all prefactors and signs, `symFac` and `sgnCpl` are textually
identical. Relative to the old master file, lines 78-172 are shifted by +2
and everything from the old line 175 onward by +8. The differences are:

| Old (master, 325 lines) | Now (chang + fix, 411 lines) | Effect on $g_0$ |
|---|---|---|
| `oDnExpr` = `abs(nx*emw.Dx)^2+abs(ny*emw.Dy)^2+abs(nz*emw.Dz)^2` (old lines 173-174) | `abs(nx*emw.Dx+ny*emw.Dy+nz*emw.Dz)^2` (181-182), plus a dated comment (175-180); fixed 2026-12-03 on `In_dev`, in both trees | **Changes $g_0$.** `gMB`, and hence `gOM`, `gMBfrac`, `gPEfrac` and `gCancel`, change wherever a diamond-air face is not normal to a coordinate axis: elliptical hole walls, `'tri'` sidewalls. Axis-aligned faces and `gPE` are unchanged. Results from before 2026-12-03 are not comparable for such geometries. |
| `model.geom('beam')...`, no rebuild, `model.selection('beam_beamBndsAll')` | `model.geom(P.geomname)...`, `beam.runCurrent`, `model.selection([P.geomname,'_beamBndsAll'])` (78-84) | Same faces when the tag is `'beam'` and the selection was already built. The rebuild guarantees the selection is evaluated before it is read. If the old version ever read an unbuilt or stale selection, its `gMB` would have been wrong; the code alone cannot tell whether that happened. |
| exclude `P.bndSel.beamXsym/beamYsym/beamZsym` | exclude `P.bndSel.cylXsym/cylYsym/cylZsym` (86-98) | Same beam faces for $x$, $y$. More complete for $z$. Negligible, because $\mathbf u\cdot\hat n=0$ on symmetric planes. New dependency on `P.airrad`/`solveOpt`. |
| `LV`, `LVmax` over `'selection','all'` | over `[adomO, bdomO]` (162-163) | None physically. Excludes non-optical domains such as mechanical PML pads. |
| — | mechanism breakdown `gMBfrac`, `gPEfrac`, `gCancel` + warning (292-323) | New outputs only. |
| — | `cpl.breakdown` table (358-407) | New output only. |

**Helper-code differences in `omc-comsol-chang/nanobeam/` that can change
$g_0$ values** (outside `CalcGOM.m`, but on the path that produces its
inputs):

* **Refractive index not forced.**
  `omc-comsol-chang/nanobeam/LoadMaterialParams.m:29-31` keeps any
  caller-supplied `P.nbeam`. The master copy, and
  `omc-comsol-chang/LoadMaterialParams.m`, overwrite it with 2.386. A run that
  sets `P.nbeam` (e.g. 2.4028) gets a different $n$ in $\Delta\varepsilon$,
  $\Delta(\varepsilon^{-1})$ and $n^4$.
* **No `'diamond_telecom'` alias.** The nanobeam copy accepts only `'diamond'`
  or `'dia'` (line 7). `'diamond_telecom'` sets no material. The root
  `omc-comsol-chang/LoadMaterialParams.m` accepts it and also has a
  lithium-niobate branch, which sets no $p_{ij}$, so `CalcGOM` cannot use it.
  Which copy MATLAB uses depends on the current folder and path order. When
  you run from `omc-comsol-chang/nanobeam/`, the current-folder copy wins.
* **Silicon Young's modulus** is 130 GPa in the nanobeam copy
  (`LoadMaterialParams.m:56`) vs 168.5 GPa in the master and root copies. This
  matters only for isotropic silicon runs without `P.D`.
* **Native mechanical PML and end BC options**
  (`SetupNanobeamFEM.m:224-262, 318-`, `BuildNanobeamFEM.m:233-281`). These
  change the mechanical eigenproblem (complex modes), the beam-end face
  contribution and $m_\mathrm{eff}$ (Section 8, items 3-5).

---

## References

* S. G. Johnson, M. Ibanescu, M. A. Skorobogatiy, O. Weisberg, J. D. Joannopoulos,
  Y. Fink, "Perturbation theory for Maxwell's equations with shifting material
  boundaries," *Phys. Rev. E* **65**, 066611 (2002).
* M. Eichenfield, J. Chan, R. M. Camacho, K. J. Vahala, O. Painter,
  "Optomechanical crystals," *Nature* **462**, 78 (2009); M. Eichenfield, J. Chan,
  A. H. Safavi-Naeini, K. J. Vahala, O. Painter, "Modeling dispersive coupling
  and losses of localized optical and mechanical modes in optomechanical
  crystals," *Opt. Express* **17**, 20078 (2009).
* J. Chan, A. H. Safavi-Naeini, J. T. Hill, S. Meenehan, O. Painter, "Optimized
  optomechanical crystal cavity with acoustic radiation shield," *Appl. Phys.
  Lett.* **101**, 081115 (2012); J. Chan, PhD thesis, Caltech (2012).
* J. F. Nye, *Physical Properties of Crystals* (Oxford), for the Voigt
  contraction of strain-optic coefficients and tensor rotation; T. C. T. Ting,
  *Anisotropic Elasticity* (cited in `RotateXtalTensor.m`); B. A. Auld,
  *Acoustic Fields and Waves in Solids*, for the Bond matrix.
* M. Aspelmeyer, T. J. Kippenberg, F. Marquardt, "Cavity optomechanics,"
  *Rev. Mod. Phys.* **86**, 1391 (2014), for the $g_0=-\partial\omega/\partial x\,x_\mathrm{zpf}$ convention.
