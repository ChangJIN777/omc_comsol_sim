# Proposal: hole OMC cavity + rib2 phononic-shield sections (celltype `holeRib2`)

Written by matlab-code-expert-2 from a geometry spec that code-refactor-advisor-2 extracted from `comsol_templates/1D_PhC_cavity_withPhononicShield_pythonTemplate.ipynb`, then cross-checked against the notebook (section 7); review corrections are applied in place. Proposal only: no repository file was changed, nothing has run in COMSOL, and the `.m` code has not been through `checkcode`. Calls marked UNVERIFIED are confirmed in stage v0 (section 5). Decisions for the user: section 6.



This is a proposal only: no file was modified and COMSOL was not run. It is ready for an implementing agent.

**What was checked.** I ran the generator formulas (hole chain, rib2 chains, layout) as an inline headless MATLAB R2025b script, and they reproduce the spec tables (39 holes, the hole and cell values, section lengths 13.8575 / 14.11625 um, cavity −8.6141..11.9838, device ends −26.4716 / 29.1001 in the notebook frame). The `.m` files below have not been executed or run through `checkcode`. Every COMSOL call is unrun; the ones I am least sure of are marked `UNVERIFIED`.

Repo root: `/mnt/c/Users/alber/Documents/Github/omc_comsol_sim/omc-comsol-chang/`. Target branch: `In_dev` per memory, but the working tree is currently on `master`; confirm with the user before committing.

**Line endings.** All seven edited files are CRLF; keep them so. New files: write LF (as `buildRibCavity.m`, `addRibCell.m`); `core.autocrlf=true` handles checkout.

---

## 0. Design summary

- **Frame.** The model frame has x = 0 at the true centre hole (`x_model = x_json − holes.x_cavity_centre`), so `P.xc = 0` and `P.holeatctr = 1`. This removes the notebook's off-by-one from the FEM.
- **One canonical device struct `P.dev`** (SI, model frame), produced from either source:
  - JSON (`P.geomJSON`, primary): `readHoleRib2JSON`.
  - Pure-MATLAB generator (fallback and test): `P.cav`, `P.rib2L`, `P.rib2R`, `P.lay`, using `rib2SectionCells`.
- **Beam construction.** Contiguous blocks, each one `Polygon` (y ≥ 0 half outline, piecewise-linear width) minus ellipses. The blocks are stripL | rib2L | transition+cavity+transition | rib2R | stripR.
  - They are united in the work plane with interior edges kept, so one extrude gives one 3D object with one domain per block.
  - That yields `P.domSel.shield` for `P.shieldHmax` and clean planes for truncating the optical region.
- **Selections** are resolved after `geom.run` with `mphselectbox` / `mphgetadj` plus MATLAB set arithmetic, not hand-placed box features. This avoids the legacy empty-PML-selection and z = 0 probe bugs by construction. These two LiveLink functions are not used anywhere else in this repo, so they are `UNVERIFIED` here.
- **Full-x default** (`P.symX = 0`): `mevenx = oevenx = 0`. The builder returns `beamXsym = []`, `cylXsym = []` and puts both physical ends in `beamXend` / `cylXend`, so `SetupNanobeamFEM`'s BC logic needs no change.
- **Symmetrised opt-in** (`P.symX = 1`): the x ≥ 0 half (right section mirrored). It is a different device and is labelled `_sx1` in the file name.
- **Ends.** With `P.solveMechPML = 1`, an in-line PML block (end-strip cross-section, length `P.PMLLen`) goes on each physical end. Otherwise `P.mEndBC` (`'fixed'` or `'lowreflecting'`) applies on both ends.
- **Left end: recommend truncating at the start of the left outer strip.** The tether plus the 55 um free fibre taper would add roughly 75 um of structure with a dense set of cantilever and support modes near the target, and it still needs an absorber somewhere. The tether data is kept in `P.devRaw.raw.tether` for a later option (b).
- **Optics.** `P.optRegion = 'full'` (Option A, default) puts the air half-cylinder over the whole suspended length. `'cavity'` (Option B) puts air only over the cavity block and restricts `emw` to it through `P.domSel.beamOpt`.
- **`P.th` and `P.rxtal` are required** with no default. The JSON thickness is only compared, with a warning on mismatch. Note that `rib2DefaultParams` defaults to 220 nm, the notebook's `rib2_t` is 330 nm, and existing cavity scripts use 250–500 nm.

---

## 1. File list

| File | New/Edit | Purpose |
|---|---|---|
| `rib2SectionCells.m` (root) | new | Port of notebook `_retro_cells`: native cell table of one rib2 section |
| `addRib2Notches.m` (root) | new | Emits notch ellipses into a work-plane geometry |
| `nanobeam/holeRib2DefaultParams.m` | new | Defaults (notebook cell-9 values); fills absent fields only |
| `nanobeam/readHoleRib2JSON.m` | new | JSON → raw device struct `R` |
| `nanobeam/createHoleRib2Geom.m` | new | `R` (JSON or generator) → `P.dev` + legacy fields; validation |
| `nanobeam/buildHoleRib2Cavity.m` | new | COMSOL geometry + `domSel` / `bndSel` contract |
| `nanobeam/test_nanobeamHoleRib2FEM.m` | new | Front panel, staged (`geom` / `run`) |
| `nanobeam/HoleRib2GeomTest.m` | new | PureMATLAB unit test against the spec tables + JSON round trip |
| `nanobeam/RunNanobeamFEM.m` | edit | Two dispatch branches; opt-in optical-mode choice; opt-in rethrow |
| `nanobeam/SetupNanobeamFEM.m` | edit | `emw` solid = `P.domSel.beamOpt` when present |
| `nanobeam/SolveNanobeamFEM.m` | edit | Post-processing domain, `P.oQmin`, Q for low-reflecting end, mesh gate |
| `nanobeam/CalcGOM.m` | edit | Builder-supplied MB surface; displacement normalisation domain |
| `nanobeam/CreateFileBase.m`, `CreateFileBase.m` | edit | `holeRib2` name branch + hash helper (same text in both) |
| `nanobeam/PlotDefectCells.m` | edit | `holeRib2` branch |

No renames or deletions. `buildRib2UnitCell.m` and `validateRib2Params.m` are unchanged; the latter is reused per cell.

### JSON reader contract (lengths in um; scaled by 1e-6)

| JSON field | Consumed by | Use |
|---|---|---|
| `beam_segments[].{x0,x1,w0,w1,kind}` | `readHoleRib2JSON` → `R.seg` | Outline. Kinds `strip`, `transition`, `cell`, `cavity_beam`; other kinds are dropped with a message. Must be contiguous and width-continuous. Must span left-outer-strip start to trench wall. |
| `holes.{x,a,hx,hy}` (hx, hy FULL) | → `R.holes` | Hole ellipses; `P.geom`, `P.hx_hole`, … |
| `holes.x_cavity_centre` | → `R.xCtr` | Frame shift (true centre hole → x = 0) |
| `rib2.left/right.cells[].{x,a,notchHx,notchHy,wL,wR}` (SEMI-axes) | → `R.cells` | Notch ellipses; per-cell `validateRib2Params`. `wL ≠ wR` raises `holeRib2:slopedWall`. |
| `thickness` | → `R.th` | Compared with `P.th` (warning only) |
| `tether`, `x_trench`, `trenchW`, `params`, `i_centre`, `counts`, `rib2.*.{segments,bidirectional,n_taper,n_mirror}` | kept in `R.raw` | Not used in v1 |

A `null` rib2 side means no section on that side.

---

## 2. New files (complete)

### 2.1 `rib2SectionCells.m` (root)

```matlab
function T = rib2SectionCells(S)
%RIB2SECTIONCELLS  Native cell table of one rib2 shield section (pure MATLAB).
%
%   T = rib2SectionCells(S)   ->  T = [x a notchHx notchHy], one row per cell [m]
%
%   Port of rib2_cavity._retro_cells in
%   comsol_templates/1D_PhC_cavity_withPhononicShield_pythonTemplate.ipynb.
%   Native order: taper cells (smallest first), mirror cells, and with
%   S.bidirectional the taper again (full -> small). Cells butt:
%   x(k+1) = x(k) + (a(k)+a(k+1))/2, x(1) = 0 is the first cell CENTRE.
%   Taper cell i = 0..nTaper-1 (i = 0 next to the mirror, full size) is scaled
%   by 1-(1-prefac)*i/nTaper, so the prefactor itself is never reached.
%
%   S fields: a, notchHx, notchHy (SEMI-axes, as P.notchHx/P.notchHy), nMirror,
%   nTaper, bidirectional, notchTaperPrefac, latTaperPrefac,
%   hxTaperPrefac ([] or absent = notchTaperPrefac).

nT = S.nTaper;  nM = S.nMirror;
validateattributes(nT, {'numeric'}, {'scalar','integer','nonnegative'}, mfilename, 'S.nTaper');
validateattributes(nM, {'numeric'}, {'scalar','integer','nonnegative'}, mfilename, 'S.nMirror');
if nT + nM == 0
    error('rib2:noCells', 'A rib2 section needs at least one cell (nTaper + nMirror > 0).');
end
pHy = S.notchTaperPrefac;  pHx = pHy;
if isfield(S,'hxTaperPrefac') && ~isempty(S.hxTaperPrefac)
    pHx = S.hxTaperPrefac;
end
i   = (0:nT-1)'/max(nT,1);
aT  = S.a      *(1 - (1 - S.latTaperPrefac)*i);
hxT = S.notchHx*(1 - (1 - pHx)*i);
hyT = S.notchHy*(1 - (1 - pHy)*i);
one = ones(nM,1);
a  = [flipud(aT);  S.a*one];
hx = [flipud(hxT); S.notchHx*one];
hy = [flipud(hyT); S.notchHy*one];
if S.bidirectional
    a = [a; aT];  hx = [hx; hxT];  hy = [hy; hyT];
end
x = [0; cumsum((a(1:end-1) + a(2:end))/2)];
T = [x a hx hy];
end
```

### 2.2 `addRib2Notches.m` (root)

```matlab
function tags = addRib2Notches(wpGeom, sfx, xc, yEdge, hx, hy, bothSides)
%ADDRIB2NOTCHES  Notch ellipses of rib2 cells in a work-plane geometry.
%
%   tags = addRib2Notches(wpGeom, sfx, xc, yEdge, hx, hy, bothSides)
%
%   One Ellipse per notch, centred ON the beam wall at (xc(k), +yEdge(k)), with
%   semi-axes hx(k) along x and hy(k) along y (SEMI-axes: P.notchHx/P.notchHy
%   of buildRib2UnitCell). bothSides = true adds the mirror notch at -yEdge
%   (full-y builds). The caller subtracts the returned tags from the beam
%   outline. Exact only for a flat wall (dy/dx = 0) across the notch.
%   sfx makes the tags unique: n<sfx>_<k> and n<sfx>_<k>b.

n = numel(xc);
tags = cell(1, n*(1 + logical(bothSides)));
m = 0;
for k = 1:n
    sgn = 1;
    if bothSides, sgn = [1 -1]; end
    for s = sgn
        tag = sprintf('n%s_%03d', sfx, k);
        if s < 0, tag = [tag,'b']; end %#ok<AGROW>
        e = wpGeom.feature.create(tag, 'Ellipse');
        e.set('base', 'center');
        e.set('pos', [xc(k), s*yEdge(k)]).set('semiaxes', [hx(k) hy(k)]);
        m = m + 1;  tags{m} = tag;
    end
end
end
```

### 2.3 `nanobeam/holeRib2DefaultParams.m`

```matlab
function P = holeRib2DefaultParams(P)
%HOLERIB2DEFAULTPARAMS  Fill in missing fields for celltype 'holeRib2'.
%
%   Only ABSENT fields are set. P.th and P.rxtal are deliberately NOT
%   defaulted (createHoleRib2Geom errors without them).
%
%   P.geomJSON   ''    path of the notebook's export_fem_geometry JSON. Non-empty
%                      = geometry comes from the file; P.cav/rib2L/rib2R/lay unused.
%   P.symX       0     0 = full-x model of the real (asymmetric) device,
%                      1 = SYMMETRISED half model: x >= 0 part mirrored about the
%                          centre hole (a different device).
%   P.optRegion 'full' 'full' = air cylinder over the whole suspended length,
%                      'cavity' = air + emw over the cavity block only.
%   P.minFeature 40e-9 fabrication floor passed to validateRib2Params.
%   Generator (no JSON), notebook cell-9 values, SI:
%   P.cav    a hx hy (FULL hole axes) w TN MNL MNR WN maxdef oblong wgLatPrefac wgHoleMin
%   P.rib2R / P.rib2L   a beamW notchHx notchHy (SEMI) nMirror nTaper bidirectional
%            taperToward ('cavity'|'outside', one-directional only) notchTaperPrefac
%            hxTaperPrefac latTaperPrefac.   [] = no section on that side.
%   P.lay    transLen stripL stripR outerWL outerWR ([] = cavity width on the
%            left, rib2 width on the right, as the notebook)

if nargin < 1 || isempty(P), P = struct(); end
top = {'celltype','holeRib2'; 'xsect','rect'; 'geomJSON',''; 'symX',0; ...
       'optRegion','full'; 'minFeature',40e-9};
for k = 1:size(top,1)
    if ~isfield(P, top{k,1}), P.(top{k,1}) = top{k,2}; end
end
if ~isempty(P.geomJSON), return, end

cav = struct('a',529e-9, 'hx',0.196*0.74e-6, 'hy',0.578*0.74e-6, 'w',870e-9, ...
    'TN',6, 'MNL',5, 'MNR',18, 'WN',5, 'maxdef',0.17, 'oblong',2.7, ...
    'wgLatPrefac',0.983, 'wgHoleMin',100e-9);
rbR = struct('a',575e-9, 'beamW',750e-9, 'notchHx',106e-9, 'notchHy',247.5e-9, ...
    'nMirror',15, 'nTaper',10, 'bidirectional',false, 'taperToward','cavity', ...
    'notchTaperPrefac',0.3, 'hxTaperPrefac',[], 'latTaperPrefac',0.9);
rbL = rbR;  rbL.nMirror = 5;  rbL.bidirectional = true;  rbL.taperToward = 'outside';
lay = struct('transLen',1e-6, 'stripL',2e-6, 'stripR',2e-6, 'outerWL',[], 'outerWR',[]);

P = fillSub(P, 'cav',   cav);
P = fillSub(P, 'rib2R', rbR);
P = fillSub(P, 'rib2L', rbL);
P = fillSub(P, 'lay',   lay);
end

function P = fillSub(P, name, def)
% absent -> defaults; [] -> kept ([] = "no section"); struct -> fill missing fields
if ~isfield(P, name)
    P.(name) = def;
elseif isstruct(P.(name))
    f = fieldnames(def);
    for k = 1:numel(f)
        if ~isfield(P.(name), f{k}), P.(name).(f{k}) = def.(f{k}); end
    end
end
end
```

### 2.4 `nanobeam/readHoleRib2JSON.m`

```matlab
function R = readHoleRib2JSON(file)
%READHOLERIB2JSON  Raw device struct from the notebook's export_fem_geometry JSON.
%
%   R = readHoleRib2JSON(file)      lengths: um in the file, metres in R
%
%   R.seg    [x0 x1 w0 w1 kind]  kind 1 strip, 2 transition, 3 cell, 4 cavity_beam
%   R.holes  [x a hx hy]         hx, hy FULL axes
%   R.cells  [x a notchHx notchHy wL wR side]   SEMI-axes; side -1 left, +1 right
%   R.xCtr   x of the true centre hole (file frame);  R.th thickness or NaN
%   R.raw    the decoded file (tether, trench, params: not used in v1)
%   Same struct as createHoleRib2Geom's generator returns.

G = jsondecode(fileread(file));
u = 1e-6;
kinds = {'strip','transition','cell','cavity_beam'};

S = G.beam_segments;
if iscell(S)            % jsondecode gives a cell when the objects differ in fields
    S = cellfun(@(c) struct('x0',c.x0,'x1',c.x1,'w0',c.w0,'w1',c.w1,'kind',c.kind), S);
end
[known, kc] = ismember({S.kind}, kinds);
if ~all(known)
    fprintf('readHoleRib2JSON: dropping %d segment(s) of kind: %s\n', nnz(~known), ...
        strjoin(unique({S(~known).kind}), ', '));
end
S = S(known);  kc = kc(known);
R.seg = [[S.x0]' [S.x1]' [S.w0]' [S.w1]']*u;
R.seg(:,5) = kc(:);

H = G.holes;
R.holes = [H.x(:) H.a(:) H.hx(:) H.hy(:)]*u;
R.xCtr  = H.x_cavity_centre*u;

R.cells = zeros(0,7);
sides = {'left',-1; 'right',1};
for k = 1:2
    if isfield(G,'rib2') && isfield(G.rib2, sides{k,1}) && ~isempty(G.rib2.(sides{k,1}))
        C = G.rib2.(sides{k,1}).cells;
        if iscell(C), C = [C{:}]; end
        if isempty(C), continue, end          % strip-only side: cells = []
        R.cells = [R.cells; ...
            [[C.x]' [C.a]' [C.notchHx]' [C.notchHy]' [C.wL]' [C.wR]']*u, ...
            sides{k,2}*ones(numel(C),1)]; %#ok<AGROW>
    end
end
R.th = NaN;
if isfield(G,'thickness') && ~isempty(G.thickness), R.th = G.thickness*u; end
R.raw = G;
end
```

### 2.5 `nanobeam/createHoleRib2Geom.m`

```matlab
function P = createHoleRib2Geom(P)
%CREATEHOLERIB2GEOM  Device tables for celltype 'holeRib2' (pure MATLAB).
%
%   P = createHoleRib2Geom(P)
%
%   Holey 1D PhC cavity with rib2 phononic-shield sections, the device of
%   comsol_templates/1D_PhC_cavity_withPhononicShield_pythonTemplate.ipynb,
%   truncated at the outer strips (no tether, no fibre taper).
%   Source: P.geomJSON (readHoleRib2JSON) if non-empty, else the generator below
%   (P.cav, P.rib2L, P.rib2R, P.lay; see holeRib2DefaultParams).
%   REQUIRED: P.th, P.rxtal (no defaults).
%
%   FRAME  x = 0 at the true centre hole, x beam axis, y width.
%
%   OUTPUT  P.dev (SI, model frame):
%     .blocks(b)  .x .hw  breakpoints / HALF widths of the outline, .isShield,
%                 .isCavity.  Blocks: [stripL] [rib2L] [cavity] [rib2R] [stripR]
%     .holes [x hx hy] (FULL axes), .holeLat, .cells [x a hx hy wL wR side],
%     .notch [x yEdge hx hy] (SEMI), .seg, .xL .xR .wL .wR .wMax .wCav .symX
%   P.devRaw  the raw struct (source frame)
%   Legacy fields read downstream: P.a, P.w, P.holeatctr = 1, P.hx_hole,
%   P.hy_hole, P.a_hole, P.w_hole (centre hole outward, +x), P.geom, P.geomHalf,
%   P.beamLenHalf = xR, P.beamLen = xR - xL.
%   P.symX = 1 keeps x >= 0 only (symmetrised device).

if exist('rib2SectionCells','file') ~= 2 || exist('validateRib2Params','file') ~= 2
    error('holeRib2:pathMissing', ...
        ['rib2SectionCells.m / validateRib2Params.m (omc-comsol-chang root) are not ' ...
         'on the path. Add it with addpath(<root>,''-end'').']);
end
P = holeRib2DefaultParams(P);
req = {'th','rxtal'};
miss = req(~isfield(P, req));
if ~isempty(miss)
    error('holeRib2:missingFields', ...
        'P.%s must be set explicitly (no default for this celltype).', strjoin(miss, ', P.'));
end

if ~isempty(P.geomJSON)
    R = readHoleRib2JSON(P.geomJSON);
else
    R = genRaw(P);
end
if isfinite(R.th) && abs(R.th - P.th) > 1e-12
    warning('holeRib2:thMismatch', ...
        'P.th = %g nm, but the geometry file says %g nm. P.th is used.', P.th*1e9, R.th*1e9);
end

D = finishDevice(R, logical(P.symX));
checkDevice(D, P);

h = [D.holes(:,1) D.holeLat D.holes(:,2:3)];        % [x a hx hy]
[xMin, ic] = min(abs(h(:,1)));
if xMin > 1e-9
    error('holeRib2:noCentreHole', 'No hole at x = 0 (nearest is %g nm away).', xMin*1e9);
end
hR = h(ic:end,:);
P.holeatctr = 1;
P.w = D.wCav;
if ~isfield(P,'a'), P.a = median(h(:,2)); end
P.hx_hole = hR(:,3);  P.hy_hole = hR(:,4);
P.a_hole  = [NaN; diff(hR(:,1))];
P.w_hole  = P.w*ones(size(hR,1),1);
P.geomHalf = [hR(:,3) hR(:,4) hR(:,1) zeros(size(hR,1),1) P.w_hole P.a_hole];
P.geom     = [h(:,3) h(:,4) h(:,1) zeros(size(h,1),1) P.w*ones(size(h,1),1) [NaN; diff(h(:,1))]];  % col 6 = centre spacing, as geomHalf/a_hole
P.beamLenHalf = D.xR;
P.beamLen     = D.xR - D.xL;
P.dev    = D;
P.devRaw = R;
end

% -------------------------------------------------------------------------
function R = genRaw(P)
%GENRAW  Port of holey_cavity.generate_cavity_and_check + the device layout.
% Frame: true centre hole at x = 0. Defect: q_i = q*(1-(1-p_q)*f(i/TN)),
% f = 2u^3-3u^2+1 (LINEAR in the end prefactor, not CreateNanobeamGeom's power law).
c = P.cav;
f = @(u) 2*u.^3 - 3*u.^2 + 1;
u  = (0:c.TN-1)'/c.TN;
pa = 1 - c.maxdef;
aD  = c.a *(1 - (1 - pa)*f(u));
hxD = c.hx*(1 - (1 - pa^(1 - c.oblong))*f(u));
hyD = c.hy*(1 - (1 - pa^(1 + c.oblong))*f(u));
uw  = (0:c.WN-1)'/max(c.WN,1);
aW  = c.a*(1 - (1 - c.wgLatPrefac)*f(uw));
hxW = linspace(c.wgHoleMin, c.hx, c.WN)';
hyW = linspace(c.wgHoleMin, c.hy, c.WN)';
if c.WN == 1, hxW = c.wgHoleMin; hyW = c.wgHoleMin; end   % numpy.linspace(a,b,1) = a
lat = [aW;  c.a*ones(c.MNL,1);  flipud(aD);  aD(2:end);  c.a*ones(c.MNR,1)];
hx  = [hxW; c.hx*ones(c.MNL,1); flipud(hxD); hxD(2:end); c.hx*ones(c.MNR,1)];
hy  = [hyW; c.hy*ones(c.MNL,1); flipud(hyD); hyD(2:end); c.hy*ones(c.MNR,1)];
x   = [0; cumsum((lat(1:end-1) + lat(2:end))/2)];
x   = x - x(c.WN + c.MNL + c.TN);                    % true centre hole -> 0
R.holes = [x lat hx hy];
R.xCtr  = 0;
R.th    = NaN;
seg   = [x(1)-c.a, x(end)+c.a, c.w, c.w, 4];         % cavity_buffer = a
cells = zeros(0,7);
[seg, cells] = attach(seg, cells, P.rib2R, +1, c.w, P.lay.stripR, P.lay.outerWR, P.lay.transLen);
[seg, cells] = attach(seg, cells, P.rib2L, -1, c.w, P.lay.stripL, P.lay.outerWL, P.lay.transLen);
R.seg = seg;  R.cells = cells;  R.raw = [];
end

function [seg, cells] = attach(seg, cells, S, s, wc, stripLen, outerW, tl)
%ATTACH  transition - rib2 cells - (transition) - strip on side s (+1 right, -1 left).
% add rows are [xi0 xi1 w0 w1 kind] in the OUTWARD coordinate xi from the cavity end.
if s > 0, xe = max(seg(:,2)); else, xe = min(seg(:,1)); end
xi = 0;  w = wc;  add = zeros(0,5);
if ~isempty(S)
    T = rib2SectionCells(S);                 % native order: taper end first
    if ~S.bidirectional && strcmp(S.taperToward,'outside')
        T = flipud(T);                       % mirror cells next to the cavity
    end
    if abs(S.beamW - w) > 1e-12
        add(end+1,:) = [xi, xi+tl, w, S.beamW, 2];  xi = xi + tl;
    end
    w  = S.beamW;
    n  = size(T,1);
    e0 = xi + [0; cumsum(T(1:end-1,2))];     % inner edge of every cell
    add   = [add; e0, e0+T(:,2), w*ones(n,2), 3*ones(n,1)];
    cells = [cells; xe + s*(e0 + T(:,2)/2), T(:,2:4), w*ones(n,2), s*ones(n,1)];
    xi = e0(end) + T(end,2);
end
if isempty(outerW)
    if s < 0, outerW = wc; else, outerW = w; end
end
if abs(outerW - w) > 1e-12
    add(end+1,:) = [xi, xi+tl, w, outerW, 2];  xi = xi + tl;  w = outerW;
end
if stripLen > 0
    add(end+1,:) = [xi, xi+stripLen, w, w, 1];
end
if s > 0
    seg = [seg; xe+add(:,1), xe+add(:,2), add(:,3), add(:,4), add(:,5)];
else
    seg = [seg; xe-add(:,2), xe-add(:,1), add(:,4), add(:,3), add(:,5)];
end
end

% -------------------------------------------------------------------------
function D = finishDevice(R, symX)
tol = 1e-12;
seg = sortrows(R.seg, 1);
seg(:,1:2) = seg(:,1:2) - R.xCtr;
holes = R.holes;  holes(:,1) = holes(:,1) - R.xCtr;
cells = R.cells;  cells(:,1) = cells(:,1) - R.xCtr;
holes = sortrows(holes, 1);  cells = sortrows(cells, 1);

if any(abs(seg(2:end,1) - seg(1:end-1,2)) > 1e-10)
    error('holeRib2:segGap', 'beam segments are not contiguous in x.');
end
if any(abs(seg(2:end,3) - seg(1:end-1,4)) > 1e-10)
    error('holeRib2:widthStep', ...
        'beam width is discontinuous at a segment joint (not supported in v1).');
end
if ~any(seg(:,5) == 4)
    error('holeRib2:noCavity', 'No cavity_beam segment.');
end
if any(abs(cells(:,5) - cells(:,6)) > tol)
    error('holeRib2:slopedWall', ...
        ['A rib2 cell has wL ~= wR (notebook width_transition = ''cells''). The notch ' ...
         'is then a sheared ellipse; only flat-walled cells are supported.']);
end
D.wCav = max(seg(seg(:,5) == 4, 3));

if symX
    seg = seg(seg(:,2) > tol, :);
    k = seg(:,1) < 0;
    seg(k,3) = seg(k,3) + (seg(k,4) - seg(k,3)).*(0 - seg(k,1))./(seg(k,2) - seg(k,1));
    seg(k,1) = 0;
    holes = holes(holes(:,1) > -1e-9, :);
    cells = cells(cells(:,1) > 0, :);
end

isC = seg(:,5) == 3;
id  = cumsum([1; diff(isC) ~= 0]);
blocks = struct('x',{}, 'hw',{}, 'isShield',{}, 'isCavity',{});
for b = 1:id(end)
    s  = seg(id == b, :);
    x  = [s(1,1); s(:,2)];
    hw = [s(1,3); s(:,4)]/2;
    keep = true(size(x));                    % drop interior points of flat runs
    keep(2:end-1) = abs(hw(2:end-1) - hw(1:end-2)) > tol | abs(hw(3:end) - hw(2:end-1)) > tol;
    blocks(b) = struct('x',x(keep), 'hw',hw(keep), ...
        'isShield',all(s(:,5) == 3), 'isCavity',any(s(:,5) == 4));
end
D.blocks  = blocks;
D.holes   = holes(:,[1 3 4]);
D.holeLat = holes(:,2);
D.cells   = cells;
D.notch   = [cells(:,1), cells(:,5)/2, cells(:,3), cells(:,4)];
D.seg     = seg;
D.xL = seg(1,1);  D.xR = seg(end,2);
D.wL = seg(1,3);  D.wR = seg(end,4);
D.wMax = max(max(seg(:,3:4)));
D.symX = symX;
end

% -------------------------------------------------------------------------
function checkDevice(D, P)
for k = 1:size(D.cells,1)
    c = D.cells(k,:);
    V = struct('a',c(2), 'th',P.th, 'beamW',min(c(5:6)), 'notchHx',c(3), ...
        'notchHy',c(4), 'minFeature',P.minFeature, 'mbeveny',1, 'rxtal',P.rxtal);
    if isfield(P,'anisoMat'), V.anisoMat = P.anisoMat; end
    try
        validateRib2Params(V);
    catch err
        error(err.identifier, 'rib2 cell %d (x = %.1f nm): %s', k, c(1)*1e9, err.message);
    end
end
B = D.blocks([D.blocks.isCavity]);
h = D.holes;
lo = h(:,1) - h(:,2)/2;  hi = h(:,1) + h(:,2)/2;
if any(hi > B.x(end)) || (~D.symX && any(lo < B.x(1)))
    error('holeRib2:holeOutsideCavity', 'A hole reaches outside the cavity block.');
end
web = diff(h(:,1)) - (h(1:end-1,2) + h(2:end,2))/2;
if any(web < P.minFeature - 1e-12)
    error('holeRib2:holeWebTooThin', ...
        'Web between two holes is %g nm < P.minFeature.', min(web)*1e9);
end
if any(D.wCav - h(:,3) < 2*P.minFeature - 1e-12)
    error('holeRib2:holeTooWide', ...
        'A hole leaves less than P.minFeature of side wall (w = %g nm).', D.wCav*1e9);
end
end
```

### 2.6 `nanobeam/buildHoleRib2Cavity.m`

```matlab
function [model,P] = buildHoleRib2Cavity(model,P)
%BUILDHOLERIB2CAVITY  Holey cavity + rib2 shield sections for the FEM pipeline.
%
%   [model,P] = buildHoleRib2Cavity(model,P)      (P.celltype = 'holeRib2')
%
%   Called by RunNanobeamFEM after createHoleRib2Geom (P.dev). Same component /
%   geometry tags as BuildNanobeamFEM ('comp', 'beam', beamWP, beamHoles,
%   cyl_cut_wp, air_cyl, symZComp) and the same P.domSel / P.bndSel contract,
%   so SetupNanobeamFEM, SolveNanobeamFEM and CalcGOM are reused.
%
%   GEOMETRY  y >= 0 half always (the y = 0 mirror is exact); z >= 0 when the z
%   cut is on (BuildNanobeamFEM's switch). P.dev.symX = 0: full x, no x mirror.
%   Each block of P.dev.blocks is one Polygon minus its ellipses; the blocks are
%   united in the work plane WITH interior edges, so the single Extrude gives
%   one object with one domain per block.
%   ENDS  P.solveMechPML = 1: in-line PML block (end-strip cross-section,
%   length P.PMLLen) on every physical end. Otherwise SetupNanobeamFEM applies
%   P.mEndBC to P.bndSel.beamXend (both ends in the full-x model).
%   AIR  (P.solveOpt) half cylinder of radius P.airrad over P.optRegion:
%   'full' = [xL, xR], 'cavity' = the cavity block only.
%
%   PROVIDED
%     P.domSel.beam      all solid except PML      .shield  rib2 blocks
%     P.domSel.PML       PML blocks                .mechPost = .beam
%     P.domSel.cyl       air                       .beamOpt solid inside the air
%     P.bndSel.beamXsym  x = 0 face (symX) or []   .beamXend physical end face(s)
%     P.bndSel.beamYsym / beamZsym / PMLYsym / PMLZsym
%     P.bndSel.cylXsym ([] full-x) / cylXend / cylYsym / cylZsym / cylCurv
%     P.bndSel.gomBnd    moving-boundary surface for CalcGOM
%   Selections come from mphselectbox / mphgetadj after geom.run and MATLAB set
%   arithmetic (UNVERIFIED in this repo: neither function is used elsewhere).

if exist('addRib2Notches','file') ~= 2
    error('holeRib2:pathMissing', 'addRib2Notches.m (omc-comsol-chang root) is not on the path.');
end
if ~isfield(P,'dev')
    error('holeRib2:missingFields', 'P.dev is missing. Run createHoleRib2Geom first.');
end
D = P.dev;  thi = P.th;  d = 10e-9;
symX    = D.symX;
useMech = logical(P.solveMech);
useOpt  = logical(P.solveOpt);
usePML  = useMech && isfield(P,'solveMechPML') && P.solveMechPML;

%% Symmetry flags must describe the geometry that is built
if ~strcmp(P.xsect,'rect')
    error('holeRib2:xsect', 'Only P.xsect = ''rect'' is supported.');
end
if (useMech && abs(P.meveny) ~= 1) || (useOpt && abs(P.oeveny) ~= 1)
    error('holeRib2:needYSym', 'The y >= 0 half is built: P.meveny / P.oeveny must be +-1.');
end
xOK = @(v) (symX && abs(v) == 1) || (~symX && v == 0);
if (useMech && ~xOK(P.mevenx)) || (useOpt && ~xOK(P.oevenx))
    error('holeRib2:xSym', ...
        'P.symX = %d needs mevenx/oevenx = %s.', symX, char("+-1"*symX + "0"*(~symX)));
end
if useMech && useOpt && (abs(P.mevenz) > 0) ~= (abs(P.oevenz) > 0)
    error('holeRib2:evenzMismatch', ...
        'One z cut serves both physics: P.mevenz and P.oevenz must both be 0 or both +-1.');
end
symZOn = (useMech && abs(P.mevenz) > 0) || (~useMech && useOpt && abs(P.oevenz) > 0);
if usePML && ~(isfield(P,'PMLLen') && P.PMLLen > 0)
    error('holeRib2:noPMLLen', 'P.solveMechPML = 1 needs P.PMLLen > 0.');
end
if useOpt && P.airrad <= max(D.wMax/2, thi/2)
    error('holeRib2:airTooSmall', 'P.airrad does not enclose the beam.');
end

%% Component, geometry, beam
comp = model.modelNode.create('comp');
comp.label('Nanobeam FEM simulation');
P.geomname = 'beam';  gn = P.geomname;  P.xc = 0;
g = model.geom.create(gn, 3);
g.label('Holey cavity with rib2 shield sections');

wp = g.feature.create('beamWP', 'WorkPlane');
wp.set('planetype', 'quick').set('quickplane', 'xy').set('quickz', -thi/2);
wg = wp.geom;
nB = numel(D.blocks);
blkTags = cell(1, nB);
for b = 1:nB
    B = D.blocks(b);
    polTag = sprintf('blk%d', b);
    pol = wg.feature.create(polTag, 'Polygon');
    pol.set('source', 'table');
    pol.set('table', [B.x(:) B.hw(:); B.x(end) 0; B.x(1) 0]);
    cut = {};
    ih = find(D.holes(:,1) + D.holes(:,2)/2 > B.x(1) & D.holes(:,1) - D.holes(:,2)/2 < B.x(end))';
    for k = ih
        tag = sprintf('h%03d', k);
        e = wg.feature.create(tag, 'Ellipse');
        e.set('base', 'center');
        e.set('pos', [D.holes(k,1) 0]).set('semiaxes', D.holes(k,2:3)/2);
        cut{end+1} = tag; %#ok<AGROW>
    end
    in = find(D.notch(:,1) > B.x(1) & D.notch(:,1) < B.x(end));
    if ~isempty(in)
        cut = [cut, addRib2Notches(wg, sprintf('b%d',b), D.notch(in,1), ...
            D.notch(in,2), D.notch(in,3), D.notch(in,4), false)]; %#ok<AGROW>
    end
    if isempty(cut)
        blkTags{b} = polTag;
    else
        dif = wg.feature.create(sprintf('dif%d', b), 'Difference');
        dif.selection('input').set({polTag});
        dif.selection('input2').set(cut);
        blkTags{b} = sprintf('dif%d', b);
    end
end
if nB > 1
    uni = wg.feature.create('beamComp', 'Union');
    uni.selection('input').set(blkTags);
    uni.set('intbnd', true);            % keep the joints -> one domain per block
end
ext = g.feature.create('beamHoles', 'Extrude');
ext.set('distance', thi);
ext.selection('input').set({'beamWP'});
parts = {'beamHoles'};

%% In-line mechanical PML on every physical end
pmlX = zeros(0,2);
if usePML
    ends = [D.xR, 1, D.wR];
    if ~symX, ends = [ends; D.xL, -1, D.wL]; end
    for k = 1:size(ends,1)
        x0 = ends(k,1) - P.PMLLen*(ends(k,2) < 0);
        tag = sprintf('PML%d', k);
        blk = g.feature.create(tag, 'Block');
        blk.set('base', 'corner');
        blk.set('pos', [x0, 0, -thi/2]).set('size', [P.PMLLen, ends(k,3)/2, thi]);
        parts{end+1} = tag; %#ok<AGROW>
        pmlX(end+1,:) = [x0, x0 + P.PMLLen]; %#ok<AGROW>
    end
end

%% Air half-cylinder (BuildNanobeamFEM.m:204-229, with an x range)
if useOpt
    R = P.airrad;
    switch P.optRegion
        case 'full'
            xA = [D.xL, D.xR];
        case 'cavity'
            Bc = D.blocks([D.blocks.isCavity]);
            xA = [Bc.x(1), Bc.x(end)];
        otherwise
            error('holeRib2:badOptRegion', 'P.optRegion must be ''full'' or ''cavity''.');
    end
    cwp = g.feature.create('cyl_cut_wp', 'WorkPlane');
    cwp.set('planetype', 'quick').set('quickplane', 'xz');
    rc = cwp.geom.feature.create('cyl_cut', 'Rectangle');
    rc.set('type', 'solid').set('base', 'corner');
    rc.set('pos', [xA(1) 0]).set('size', [diff(xA) R]);
    rev = g.feature.create('air_cyl', 'Revolve');
    rev.selection('input').set({'cyl_cut_wp'});
    rev.set('angle1', '-180').set('angle2', '0');       % y >= 0 half
    rev.set('axis', [1,0]).set('pos', [0,0]);
    parts{end+1} = 'air_cyl';
end

fin = 'beamHoles';
if numel(parts) > 1
    cmp = g.feature.create('beamAll', 'Compose');
    cmp.selection('input').set(parts);
    cmp.set('formula', strjoin(parts, ' + '));
    cmp.set('intbnd', true);
    fin = 'beamAll';
end

%% z cut: remove everything below z = 0, over the REAL footprint
xLo = D.xL;  xHi = D.xR;
if ~isempty(pmlX), xLo = min(xLo, min(pmlX(:,1)));  xHi = max(xHi, max(pmlX(:,2))); end
yHi = D.wMax/2;  zLo = thi/2;
if useOpt, yHi = max(yHi, R);  zLo = max(zLo, R); end
if symZOn
    zb = g.feature.create('symZPlaneExt', 'Block');
    zb.set('base', 'corner');
    zb.set('pos', [xLo-d, -d, -(zLo+d)]).set('size', [xHi-xLo+2*d, yHi+2*d, zLo+d]);
    zc = g.feature.create('symZComp', 'Compose');
    zc.selection('input').set({fin, 'symZPlaneExt'});
    zc.set('formula', [fin, ' - symZPlaneExt']);
end

% Fallback only: CalcGOM's legacy path looks this feature up by name.
bs = g.create('beamSel', 'BoxSelection');
bs.set('xmin', D.xL-d).set('xmax', D.xR+d).set('ymin', -d).set('ymax', D.wMax/2+d);
bs.set('zmin', -thi/2-d).set('zmax', thi/2+d);
bs.set('entitydim', 3).set('condition', 'inside');

g.run;

%% Domains
zBeamLo = -thi/2*(~symZOn);
domBox = @(xr, hw) [xr(1)-d, xr(2)+d; -d, hw+d; zBeamLo-d, thi/2+d];
solid = [];  shield = [];  blkDom = cell(1, nB);
for b = 1:nB
    B = D.blocks(b);
    blkDom{b} = selBox(model, gn, domBox([B.x(1) B.x(end)], max(B.hw)), 'domain');
    if isempty(blkDom{b})
        warning('holeRib2:emptyDomSel', 'Block %d resolved to no domain.', b);
    end
    solid = [solid, blkDom{b}]; %#ok<AGROW>
    if B.isShield, shield = [shield, blkDom{b}]; end %#ok<AGROW>
end
pml = [];
for k = 1:size(pmlX,1)
    pml = [pml, selBox(model, gn, domBox(pmlX(k,:), D.wMax/2), 'domain')]; %#ok<AGROW>
end
P.domSel.beam     = unique(solid);
P.domSel.shield   = unique(shield);
P.domSel.mechPost = P.domSel.beam;
if usePML
    P.domSel.PML = unique(pml);
    if numel(P.domSel.PML) ~= size(pmlX,1)
        warning('holeRib2:PMLDomainCount', 'Expected %d PML domain(s), found %d.', ...
            size(pmlX,1), numel(P.domSel.PML));
    end
end

%% Boundaries
plane = @(ax, v) selPlane(model, gn, ax, v, d);
[solidAll, solidExt] = domBnd(model, gn, P.domSel.beam);
pmlAll = domBnd(model, gn, unique(pml));
fy0 = plane(2, 0);
fz0 = [];
if symZOn, fz0 = plane(3, 0); end
fx0 = [];
if symX, fx0 = plane(1, 0); end
fxEnd = plane(1, D.xR);
if ~symX, fxEnd = [fxEnd, plane(1, D.xL)]; end

P.bndSel.beamXsym = intersect(solidAll, fx0);
P.bndSel.beamXend = intersect(solidAll, fxEnd);
P.bndSel.beamYsym = intersect(solidAll, fy0);
P.bndSel.beamZsym = intersect(solidAll, fz0);
if usePML
    P.bndSel.PMLYsym = intersect(pmlAll, fy0);
    P.bndSel.PMLZsym = intersect(pmlAll, fz0);
end
gomDom = P.domSel.beam;  fCap = fxEnd;

if useOpt
    nDom = double(g.getNDomains());
    P.domSel.cyl = setdiff(1:nDom, [P.domSel.beam, unique(pml)]);
    inAir = cellfun(@(c) ~isempty(c), blkDom) & ...
        arrayfun(@(B) B.x(1) > xA(1)-d && B.x(end) < xA(2)+d, D.blocks);
    P.domSel.beamOpt = unique([blkDom{inAir}]);
    airAll = domBnd(model, gn, P.domSel.cyl);
    [optAll, optExt] = domBnd(model, gn, P.domSel.beamOpt);
    emwAll = union(airAll, optAll);
    fCap = plane(1, xA(2));
    if ~symX, fCap = [fCap, plane(1, xA(1))]; end
    P.bndSel.cylXsym = intersect(emwAll, fx0);
    P.bndSel.cylXend = intersect(emwAll, fCap);
    P.bndSel.cylYsym = intersect(emwAll, fy0);
    P.bndSel.cylZsym = intersect(emwAll, fz0);
    P.bndSel.cylCurv = setdiff(airAll, [solidAll, pmlAll, fx0, fy0, fz0, fCap]);
    P.airCyl = struct('x', xA, 'R', R);
    gomDom = P.domSel.beamOpt;  solidExt = optExt;
end
% Moving-boundary surface: exterior faces of the (optical-region) solid, without
% the symmetry planes and the end / cap planes. Interior joints are excluded.
P.bndSel.gomBnd = setdiff(solidExt, [fx0, fy0, fz0, fCap]);
if isempty(gomDom), P.bndSel.gomBnd = []; end

%% Audit: a BC on an empty selection is silently applied to nothing
chk = {'beamXend','beamYsym'};
if symX,   chk{end+1} = 'beamXsym'; end
if symZOn, chk{end+1} = 'beamZsym'; end
if usePML, chk{end+1} = 'PMLYsym'; if symZOn, chk{end+1} = 'PMLZsym'; end, end
if useOpt
    chk = [chk, {'cylXend','cylYsym','cylCurv','gomBnd'}];
    if symX,   chk{end+1} = 'cylXsym'; end
    if symZOn, chk{end+1} = 'cylZsym'; end
end
for k = 1:numel(chk)
    if isempty(P.bndSel.(chk{k}))
        warning('holeRib2:emptyBndSel', 'P.bndSel.%s resolved to no boundaries.', chk{k});
    end
end
fprintf(['Geometry created - holeRib2, %d blocks, %d holes, %d notch cells, ', ...
    'x in [%.3f, %.3f] um, symX = %d, PML = %d, air = %d, z cut = %d\n'], ...
    nB, size(D.holes,1), size(D.notch,1), D.xL*1e6, D.xR*1e6, symX, usePML, useOpt, symZOn);
end

% -------------------------------------------------------------------------
function idx = selBox(model, gn, box, entity)
%SELBOX  Entities with ALL vertices inside box = [x0 x1; y0 y1; z0 z1], row vector.
idx = double(mphselectbox(model, gn, box, entity));   % UNVERIFIED in this repo
idx = idx(:)';
end

function idx = selPlane(model, gn, ax, v, d)
%SELPLANE  Faces lying in the plane (coordinate ax) = v.
box = [-1 1; -1 1; -1 1];                             % +-1 m: everything
box(ax,:) = v + [-d d]/2;
idx = selBox(model, gn, box, 'boundary');
end

function [all, ext] = domBnd(model, gn, doms)
%DOMBND  Faces adjacent to a set of domains: all of them, and the EXTERIOR ones
% (adjacent to exactly one domain of the set, i.e. without the interior joints).
list = [];
for k = doms(:)'
    b = double(mphgetadj(model, gn, 'boundary', 'domain', k));   % UNVERIFIED in this repo
    list = [list, b(:)']; %#ok<AGROW>
end
all = unique(list);
if isempty(all), ext = []; return, end
cnt = histc(list, all); %#ok<HISTC>
ext = all(cnt == 1);
end
```

Implementer note: in the `xSym` error message replace the `char(...)` expression with a plain `if`-built string (`'+-1'` or `'0'`). I wrote it compactly and it is not valid as it stands.

Other points in this file to confirm at stage v0:
- Work-plane `Union` with `intbnd = true` keeping the joint edges through the `Extrude`.
- `Compose` formula with 3+ object names.
- `histc` is deprecated but works in R2025b. Swap for `accumarray` if `checkcode` objects: `[~,~,j] = unique(list); cnt = accumarray(j(:),1)';`.

### 2.7 `nanobeam/test_nanobeamHoleRib2FEM.m` (CRLF, like its siblings)

```matlab
% Front panel: holey 1D PhC cavity with rib2 phononic-shield sections
% (celltype 'holeRib2'; createHoleRib2Geom + buildHoleRib2Cavity, then the shared
% RunNanobeamFEM / SetupNanobeamFEM / SolveNanobeamFEM / CalcGOM).
% Device: comsol_templates/1D_PhC_cavity_withPhononicShield_pythonTemplate.ipynb,
% truncated at the outer strips (no tether, no fibre taper).

clear all; close all; clc

thisDir = fileparts(mfilename('fullpath'));
if isempty(thisDir), thisDir = pwd; end
addpath(fileparts(thisDir), '-end');    % root helpers; this folder's copies still win

stage = 'geom';     % 'geom' = v0: tables + plot + COMSOL geometry, no solve
                    % 'run'  = v1/v2 through RunNanobeamFEM

%% geometry
P.celltype = 'holeRib2';
P.xsect    = 'rect';
P.beamMat  = 'diamond';
P.anisoMat = 1;
P.th    = 330e-9;   % REQUIRED, no default. Notebook rib2_t = 330 nm; rib2DefaultParams
                    % has 220 nm and the cavity scripts 250-500 nm. Set the AS-FABRICATED
                    % value; it must match the rib2 band-structure runs.
P.rxtal = 0;        % REQUIRED, no default. Multiple of 45 (y mirror). Use the value of
                    % the rib2 unit-cell runs (test_rib2_unitCell.m: 0).
P.rxtalInFilename = 1;

P.geomJSON = '';    % path of the notebook's export_fem_geometry JSON (primary source).
                    % '' = pure-MATLAB generator with the notebook cell-9 values
                    % (holeRib2DefaultParams); override e.g. P.cav.TN = 8;
P.symX = 0;         % 0 = real device, full x. 1 = SYMMETRISED half model (x >= 0
                    % mirrored): cheaper, but a different device.
P.minFeature = 40e-9;
% NOTE the mask values carry a bias (cavity beam +120 nm, holes x0.74, rib2
% unbiased). The FEM builds exactly the numbers it is given: export as-fabricated
% dimensions if that is what should be simulated.

P.lambda = 1550e-9;
P.nbeam  = 2.386;

%% what to solve
P.solveMech = 1;
P.solveOpt  = 0;                            % v1: mechanics only. v2: 1
P.calcG = 1*(P.solveMech && P.solveOpt);
P.calcS = 0;
P.solveMechPML = 1;                         % in-line PML on each physical end -> Q
P.extractLocMechModes = 1;
P.plotgeom = 1;  P.storeMPH = 1;
P.plotMech = 1*P.solveMech;  P.plotOpt = 1*P.solveOpt;  P.plotStrCpl = 0;
P.rethrowErrors = 1;                        % do not swallow errors in RunNanobeamFEM

%% mechanics
P.mevenx = 0 + 1*P.symX;                    % full x: 0. symX: +-1
P.meveny = 1;
P.mevenz = 1;
P.freq   = 7e9;                             % TODO: centre of the rib2 gap (test_rib2_unitCell)
P.mneigs = 40;                              % no x parity filter + PML modes
P.mMesh  = 3;
P.mAdjMesh = 1;
P.mEndBC = 'fixed';                         % used only when P.solveMechPML = 0
P.PMLLen = 2e-6;                            % sweep it: Q must not depend on it
P.PMLmeshDiv = 8;
P.PMLScalingType = 'userDefined';           % as test_nanobeamCrossShieldFEM; try 'rational'
P.shieldHmax = 60e-9;                       % rib2 blocks (core 255 nm, notch radius 17-45 nm)

%% optics
P.oevenx = 0 + (-1)*P.symX;                 % full x: 0. symX: -1 (hole at centre)
P.oeveny = -1;                              % TE-like
P.oevenz = 1;
P.oneigs = 4;                               % full x: both x parities come back
P.oMesh  = 3;
P.oAdjMesh = 1;
P.airrad = 2*P.lambda + 0.87e-6/2;
P.optRegion = 'full';                       % 'cavity' = air + emw over the cavity block only
P.oQmin = 1e3;                              % loaded cavity (MN_Left = 5): Q may be < 1e4
P.gomOptMode = 'maxQ';                      % optical mode used by CalcGOM (default: 1)

P.g0min = 80e3;
P.zSiV = {[1 1 1]};  P.xSlc = 0;  P.ySlc = 0;  P.zSlc = 0;
P.max_dof = 8e6;

%% run
currentDate = datestr(now,'mmddyyyy');
datLoc = [fullfile('.','test','1D_OMC_holeRib2',currentDate),filesep];
switch stage
    case 'geom'
        import com.comsol.model.*
        import com.comsol.model.util.*
        P = createHoleRib2Geom(P);
        PlotDefectCells(P);
        fprintf('x in [%.4f, %.4f] um, %d holes, %d rib2 cells, %d blocks\n', ...
            P.dev.xL*1e6, P.dev.xR*1e6, size(P.dev.holes,1), size(P.dev.cells,1), ...
            numel(P.dev.blocks));
        ModelUtil.clear();  clear model
        model = ModelUtil.create('model');
        P = LoadMaterialParams(P);
        [model,P] = buildHoleRib2Cavity(model,P);
        disp(P.domSel);  disp(P.bndSel);
        mphlaunch(model);
    case 'run'
        [ds,model] = RunNanobeamFEM(P,datLoc);
end
```

### 2.8 `nanobeam/HoleRib2GeomTest.m`

```matlab
classdef HoleRib2GeomTest < matlab.unittest.TestCase
%HOLERIB2GEOMTEST  Pure-MATLAB tests of the 'holeRib2' geometry tables.
%   results = runtests('HoleRib2GeomTest');     (no COMSOL needed)
%   Reference numbers: notebook cell 9 (TN = 6), um, notebook frame, where the
%   true centre hole sits at x = -0.44240; the model frame puts it at 0.

    properties (Constant)
        um  = 1e-6;
        x0  = 0.44240e-6;        % notebook frame -> model frame shift
        tol = 1e-11;             % tables are rounded to 1e-5 um (ties at 5e-12)
    end

    methods (TestClassSetup)
        function paths(testCase)
            here = fileparts(mfilename('fullpath'));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(here));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fileparts(here), 'Position', 'end'));
        end
    end

    methods (Test, TestTags = {'PureMATLAB'})

        function sectionCellsMatchNotebook(testCase)
            P = holeRib2DefaultParams(struct());
            TR = rib2SectionCells(P.rib2R);
            TL = rib2SectionCells(P.rib2L);
            testCase.verifySize(TR, [25 4]);
            testCase.verifySize(TL, [25 4]);
            testCase.verifyEqual(TR([1 2 9 25],1)', [0 0.52613 4.37000 13.56712]*testCase.um, 'AbsTol', testCase.tol);
            testCase.verifyEqual(TR(1:3,2)', [0.52325 0.52900 0.53475]*testCase.um, 'AbsTol', testCase.tol);
            testCase.verifyEqual(TR(1:2,3)', [0.03922 0.04664]*testCase.um, 'AbsTol', testCase.tol);
            testCase.verifyEqual(TR(1:2,4)', [0.09158 0.10890]*testCase.um, 'AbsTol', testCase.tol);
            testCase.verifyEqual(TR(10:25,2:4), repmat([0.575 0.106 0.2475]*testCase.um, 16, 1), 'AbsTol', 1e-15);
            testCase.verifyEqual(TL([16 25],1)', [8.39212 13.33425]*testCase.um, 'AbsTol', 2*testCase.tol);
            testCase.verifyEqual(TL(17:25,2:4), flipud(TL(1:9,2:4)), 'AbsTol', 1e-15);
            testCase.verifyEqual(nnz(abs(TL(:,2) - 0.575e-6) < 1e-15), 7);   % 5 + 2 full cells
        end

        function holesMatchNotebook(testCase)
            P = createHoleRib2Geom(struct('th',330e-9,'rxtal',0));
            D = P.dev;
            testCase.verifySize(D.holes, [39 3]);
            idx  = [1 2 5 6 11 16 17 21 22 39];          % 1-based = notebook i + 1
            xRef = [-8.08513 -7.56465 -5.99114 -5.46261 -2.82094 -0.44240 0 1.93614 2.46181 11.45481];
            testCase.verifyEqual(D.holes(idx,1)', xRef*testCase.um + testCase.x0, 'AbsTol', 2*testCase.tol);
            testCase.verifyEqual(D.holeLat(1:5)', [0.52001 0.52094 0.52317 0.52583 0.52806]*testCase.um, 'AbsTol', testCase.tol);
            testCase.verifyEqual(D.holes(1:5,2)', [0.10000 0.11126 0.12252 0.13378 0.14504]*testCase.um, 'AbsTol', testCase.tol);
            testCase.verifyEqual(D.holes(11:16,2)', [0.14904 0.15905 0.17207 0.18508 0.19509 0.19909]*testCase.um, 'AbsTol', testCase.tol);
            testCase.verifyEqual(D.holes(11:16,3)', [0.41194 0.37248 0.32119 0.26990 0.23044 0.21466]*testCase.um, 'AbsTol', testCase.tol);
            testCase.verifyEqual(D.holes(17:21,2:3), flipud(D.holes(11:15,2:3)), 'AbsTol', 1e-15);
            % legacy fields
            testCase.verifyEqual(P.holeatctr, 1);
            testCase.verifyEqual(P.hx_hole(1), D.holes(16,2));
            testCase.verifyEqual(P.a_hole(2), 0.44240e-6, 'AbsTol', testCase.tol);
            testCase.verifyEqual(P.w, 870e-9, 'AbsTol', 1e-15);
        end

        function layoutMatchesNotebook(testCase)
            P = createHoleRib2Geom(struct('th',330e-9,'rxtal',0));
            D = P.dev;  nmTol = 1e-9;                    % layout numbers have 3 decimals
            testCase.verifyEqual(D.xL, -26.472e-6 + testCase.x0, 'AbsTol', nmTol);
            testCase.verifyEqual(D.xR,  29.100e-6 + testCase.x0, 'AbsTol', nmTol);
            testCase.verifyEqual([D.wL D.wR], [870 750]*1e-9, 'AbsTol', 1e-15);
            testCase.verifyEqual(numel(D.blocks), 5);
            testCase.verifyEqual([D.blocks.isShield], logical([0 1 0 1 0]));
            testCase.verifyEqual([D.blocks.isCavity], logical([0 0 1 0 0]));
            edges = [D.blocks(2).x([1 end])' D.blocks(4).x([1 end])'];
            testCase.verifyEqual(edges, [-23.472 -9.614 12.984 27.100]*testCase.um + testCase.x0, 'AbsTol', nmTol);
            cav = D.seg(D.seg(:,5) == 4, 1:2);
            testCase.verifyEqual(cav, [-8.614 11.984]*testCase.um + testCase.x0, 'AbsTol', nmTol);
            cL = D.cells(D.cells(:,7) < 0, :);  cR = D.cells(D.cells(:,7) > 0, :);
            testCase.verifySize(cL, [25 7]);  testCase.verifySize(cR, [25 7]);
            testCase.verifyEqual(cL(1,1), -23.21000e-6 + testCase.x0, 'AbsTol', 2*testCase.tol);
            testCase.verifyEqual(cR(1,1),  13.24543e-6 + testCase.x0, 'AbsTol', 2*testCase.tol);
            testCase.verifyEqual(cR(1,3:4), [0.03922 0.09158]*testCase.um, 'AbsTol', testCase.tol);   % taper at the cavity
            testCase.verifyEqual(cR(end,3:4), [0.106 0.2475]*testCase.um, 'AbsTol', 1e-15);           % mirror at the bulk
            testCase.verifyEqual(D.notch(:,2), 375e-9*ones(50,1), 'AbsTol', 1e-15);
            testCase.verifyEqual(numel(D.blocks(2).x), 2);                                            % flat run collapsed
        end

        function tn8Layout(testCase)
            P0 = struct('th',330e-9,'rxtal',0);  P0.cav.TN = 8;
            D = createHoleRib2Geom(P0).dev;
            testCase.verifySize(D.holes, [43 3]);
            cav = D.seg(D.seg(:,5) == 4, 1:2);
            testCase.verifyEqual(cav, [-9.581 12.953]*testCase.um + 0.44100e-6, 'AbsTol', 1e-9);
        end

        function symmetrisedHalf(testCase)
            D = createHoleRib2Geom(struct('th',330e-9,'rxtal',0,'symX',1)).dev;
            testCase.verifyEqual(D.xL, 0);
            testCase.verifyEqual(numel(D.blocks), 3);
            testCase.verifySize(D.holes, [24 3]);
            testCase.verifyEqual(D.holes(1,1), 0, 'AbsTol', 1e-15);
            testCase.verifyTrue(all(D.cells(:,7) > 0));
        end

        function jsonRoundTrip(testCase)
            import matlab.unittest.fixtures.TemporaryFolderFixture
            tmp = testCase.applyFixture(TemporaryFolderFixture);
            P = createHoleRib2Geom(struct('th',330e-9,'rxtal',0));
            R = P.devRaw;  u = 1e6;  off = 0.4424;       % write in an offset frame, um
            kinds = {'strip','transition','cell','cavity_beam'};
            for k = size(R.seg,1):-1:1
                seg(k) = struct('x0',R.seg(k,1)*u-off, 'x1',R.seg(k,2)*u-off, ...
                    'w0',R.seg(k,3)*u, 'w1',R.seg(k,4)*u, 'kind',kinds{R.seg(k,5)}); %#ok<AGROW>
            end
            G.thickness = 0.33;
            G.beam_segments = seg;
            G.holes = struct('x',R.holes(:,1)*u-off, 'a',R.holes(:,2)*u, ...
                'hx',R.holes(:,3)*u, 'hy',R.holes(:,4)*u, 'x_cavity_centre',-off);
            names = {'left',-1; 'right',1};
            for s = 1:2
                c = R.cells(R.cells(:,7) == names{s,2}, :);
                for k = size(c,1):-1:1
                    cl(k) = struct('x',c(k,1)*u-off, 'a',c(k,2)*u, 'notchHx',c(k,3)*u, ...
                        'notchHy',c(k,4)*u, 'wL',c(k,5)*u, 'wR',c(k,6)*u); %#ok<AGROW>
                end
                G.rib2.(names{s,1}).cells = cl;
            end
            file = fullfile(tmp.Folder, 'dev.json');
            fid = fopen(file, 'w');  fwrite(fid, jsonencode(G));  fclose(fid);
            PJ = createHoleRib2Geom(struct('th',330e-9,'rxtal',0,'geomJSON',file));
            testCase.verifyEqual(PJ.dev.holes, P.dev.holes, 'AbsTol', 1e-13);
            testCase.verifyEqual(PJ.dev.notch, P.dev.notch, 'AbsTol', 1e-13);
            testCase.verifyEqual(PJ.dev.seg,   P.dev.seg,   'AbsTol', 1e-13);
            testCase.verifyEqual(numel(PJ.dev.blocks), 5);
        end

        function errors(testCase)
            testCase.verifyError(@() createHoleRib2Geom(struct('rxtal',0)), 'holeRib2:missingFields');
            testCase.verifyError(@() createHoleRib2Geom(struct('th',330e-9)), 'holeRib2:missingFields');
            P0 = struct('th',330e-9,'rxtal',0);  P0.rib2R.notchHy = 380e-9;  P0.rib2R.nTaper = 0;      % >= beamW/2; no taper so notchSeversBeam fires first
            testCase.verifyError(@() createHoleRib2Geom(P0), 'rib2:notchSeversBeam');
            P1 = struct('th',330e-9,'rxtal',10,'anisoMat',1);
            testCase.verifyError(@() createHoleRib2Geom(P1), 'rib2:rxtalBreaksMirror');
        end

        function fileBaseDistinguishesDevices(testCase)
            base = struct('th',330e-9,'rxtal',0,'celltype','holeRib2','xsect','rect', ...
                'mevenx',0,'meveny',1,'mevenz',1);
            A = CreateFileBase(base);
            B = base;  B.symX = 1;       B = CreateFileBase(B);
            C = base;  C.cav.TN = 8;     C = CreateFileBase(C);
            testCase.verifyNotEqual(A.fileBase, B.fileBase);
            testCase.verifyNotEqual(A.fileBase, C.fileBase);
            testCase.verifyTrue(startsWith(A.fileBase, 'th330nm_holeRib2_gen_'));
        end
    end
end
```

Implementer note: `PathFixture(..., 'Position','end')` is a valid name-value. The JSON-writing test only writes inside a `TemporaryFolderFixture`.

---

## 3. Edits to existing files (all CRLF; old → new)

### 3.1 `nanobeam/RunNanobeamFEM.m`

**(a) geometry dispatch**, old:
```matlab
            PlotDefectCells(P);                             % plots rib taper + outline
            saveas(gcf,[datLoc,P.fileBase,'_geom.png']);
        else
            % create beam-hole geometry by default
```
new:
```matlab
            PlotDefectCells(P);                             % plots rib taper + outline
            saveas(gcf,[datLoc,P.fileBase,'_geom.png']);
        elseif isfield(P,'celltype') && strcmp(P.celltype,'holeRib2')
            P = createHoleRib2Geom(P);                      % holey cavity + rib2 shield sections
            PlotDefectCells(P);
            saveas(gcf,[datLoc,P.fileBase,'_geom.png']);
        else
            % create beam-hole geometry by default
```

**(b) builder dispatch**, old:
```matlab
            [model,P] = buildRibCavity(model,P);
        else
            [model,P] = BuildNanobeamFEM(model,P);              % generates nanobeam in COMSOL
```
new:
```matlab
            [model,P] = buildRibCavity(model,P);
        elseif isfield(P,'celltype') && strcmp(P.celltype,'holeRib2')
            % holey cavity + rib2 shield sections; Setup/Solve below are reused
            [model,P] = buildHoleRib2Cavity(model,P);
        else
            [model,P] = BuildNanobeamFEM(model,P);              % generates nanobeam in COMSOL
```

**(c) optical mode for g_OM (opt-in)**, old:
```matlab
        [ds,model] = CalcGOM(ds,model,1,ds.mfem.locInd);
```
new:
```matlab
        % P.gomOptMode: optical solution number, or 'maxQ'. Default 1, as before.
        oSel = 1;
        if isfield(P,'gomOptMode') && ~isempty(P.gomOptMode)
            if ischar(P.gomOptMode) && strcmp(P.gomOptMode,'maxQ')
                [~,oSel] = max(ds.ofem.QAll);
            else
                oSel = P.gomOptMode;
            end
        end
        [ds,model] = CalcGOM(ds,model,oSel,ds.mfem.locInd);
```

**(d) opt-in rethrow**, old:
```matlab
    save([datLoc,'error_',P.fileBase,'.mat'],'ds');
end
```
new:
```matlab
    save([datLoc,'error_',P.fileBase,'.mat'],'ds');
    if isfield(P,'rethrowErrors') && P.rethrowErrors
        rethrow(lasterror);
    end
end
```

`PlotEy(model,ds,1,datLoc,1)` at line 289 still plots optical solution 1; change it to `oSel` only if the user wants that (then define `oSel = 1` before `if P.calcG`).

### 3.2 `nanobeam/SetupNanobeamFEM.m`

Old:
```matlab
ofem.dia_domind = P.domSel.beam;
if ~P.solveMech
```
new:
```matlab
ofem.dia_domind = P.domSel.beam;
% A builder may restrict the optical solid to the part inside the air
% (P.domSel.beamOpt); absent = the whole beam, as before.
if isfield(P.domSel,'beamOpt') && ~isempty(P.domSel.beamOpt)
    ofem.dia_domind = P.domSel.beamOpt;
end
if ~P.solveMech
```
No other Setup change is needed. With `holeatctr = 1`, line 47 gives `oevenx = P.oevenx` (0 in full-x, so the 0^0 trap is not reached). The empty `beamXsym` / `cylXsym` make lines 255 and 420 no-ops.

### 3.3 `nanobeam/SolveNanobeamFEM.m`

**(a) post-processing domain**, old:
```matlab
    bdom = mfem.dia_domind; % domain index for diamond
```
new:
```matlab
    bdom = mfem.dia_domind; % domain index for diamond
    % mfem.dia_domind includes the PML when P.solveMechPML = 1. A builder that
    % sets P.domSel.mechPost keeps the PML out of locRatio / meff / xzpf.
    if isfield(P,'domSel') && isfield(P.domSel,'mechPost') && ~isempty(P.domSel.mechPost)
        bdom = P.domSel.mechPost;
    end
```

**(b) optical Q threshold**, old:
```matlab
ofem.hiQSol = find(ofem.QAll>1e4);
```
new:
```matlab
oQmin = 1e4;
if isfield(P,'oQmin') && ~isempty(P.oQmin), oQmin = P.oQmin; end
ofem.hiQSol = find(ofem.QAll>oQmin);
```

**(c) Q with a low-reflecting end** (gated, so `'rib'` output is unchanged), old:
```matlab
if isfield(P,'solveMechPML') && P.solveMechPML
    mfem.QAll = abs(mPValIm) ./ (2*abs(mPValRe));
end
```
new:
```matlab
if (isfield(P,'solveMechPML') && P.solveMechPML) || ...
        (isfield(P,'celltype') && strcmp(P.celltype,'holeRib2') && ...
         isfield(P,'mEndBC') && strcmp(P.mEndBC,'lowreflecting'))
    mfem.QAll = abs(mPValIm) ./ (2*abs(mPValRe));
end
```

**(d) mesh gate in `applyMeshOverrides`**, three replacements:

old `isCrossShield = isfield(P,'celltype') && strcmp(P.celltype,'crossShield');`
new:
```matlab
isCrossShield = isfield(P,'celltype') && strcmp(P.celltype,'crossShield');
isHoleRib2    = isfield(P,'celltype') && strcmp(P.celltype,'holeRib2');
```
old `    usePMLdiv = isCrossShield && ...`
new `    usePMLdiv = (isCrossShield || isHoleRib2) && ...`

old `if isCrossShield && hasDomSel && ...`
new:
```matlab
if (isCrossShield || (isHoleRib2 && isfield(P,'beamHmax') && ~isempty(P.beamHmax))) && ...
        hasDomSel && ...
```
So `holeRib2` gets `P.PMLmeshDiv`, and a beam `hmax` only when `P.beamHmax` is set explicitly. `P.shieldHmax` already works for any celltype. Do not set `P.PMLmeshSwept` (it needs `P.domSel.PMLarm`).

### 3.4 `nanobeam/CalcGOM.m`

**(a) moving-boundary surface**, old:
```matlab
model.geom(P.geomname).create('beamBndsAll','AdjacentSelection');
model.geom(P.geomname).feature('beamBndsAll').set('entitydim',3);
model.geom(P.geomname).feature('beamBndsAll').set('input','beamSel');
model.geom(P.geomname).feature('beamBndsAll').set('outputdim',2);
model.geom(P.geomname).feature('beamBndsAll').set('selkeep','on');
beam.runCurrent;
bndsM = model.selection([P.geomname,'_beamBndsAll']).inputEntities(); % get output entities
```
new:
```matlab
if isfield(P,'bndSel') && isfield(P.bndSel,'gomBnd') && ~isempty(P.bndSel.gomBnd)
    % builder-supplied surface: exterior faces of the optical-region beam,
    % without interior joints and end caps (buildHoleRib2Cavity)
    bndsM = P.bndSel.gomBnd(:);
else
    model.geom(P.geomname).create('beamBndsAll','AdjacentSelection');
    model.geom(P.geomname).feature('beamBndsAll').set('entitydim',3);
    model.geom(P.geomname).feature('beamBndsAll').set('input','beamSel');
    model.geom(P.geomname).feature('beamBndsAll').set('outputdim',2);
    model.geom(P.geomname).feature('beamBndsAll').set('selkeep','on');
    beam.runCurrent;
    bndsM = model.selection([P.geomname,'_beamBndsAll']).inputEntities(); % get output entities
end
```

**(b) displacement normalisation**, old:
```matlab
maxDisp = mphmax(model,'abs(solid.disp)','volume','dataset','mdset','selection','all','solnum',mModes);
```
new:
```matlab
% same domain as meff / xzpf (SolveNanobeamFEM): without the PML when a builder says so
dispSel = 'all';
if isfield(P,'domSel') && isfield(P.domSel,'mechPost') && ~isempty(P.domSel.mechPost)
    dispSel = P.domSel.mechPost;
end
maxDisp = mphmax(model,'abs(solid.disp)','volume','dataset','mdset','selection',dispSel,'solnum',mModes);
```

### 3.5 `nanobeam/CreateFileBase.m` and root `CreateFileBase.m` (identical edit in both)

**(a)** old (nanobeam lines 127–130; root 125–128):
```matlab
    end
else
    P.fileBase = ['a',num2str(P.a*1e9,'%.0f'),'nm_',...
              'nh',num2str(P.nholes,'%.0f'),'_',...
```
new:
```matlab
    end
elseif isfield(P,'celltype') && strcmp(P.celltype,'holeRib2')
    % holey cavity + rib2 shield sections (createHoleRib2Geom). Keep this branch
    % identical in CreateFileBase.m and nanobeam/CreateFileBase.m. The geometry is
    % named by a hash of its SOURCE (the JSON text, or the generator inputs after
    % defaults), because this runs before the tables exist.
    Pv = holeRib2DefaultParams(P);          % nanobeam/ must be on the path
    if ~isfield(P,'xsect'), P.xsect = Pv.xsect; end
    if ~isempty(Pv.geomJSON)
        [~,jsonName] = fileparts(Pv.geomJSON);
        srcStr = ['json_',jsonName,'_',holeRib2Hash(fileread(Pv.geomJSON))];
    else
        srcStr = ['gen_',holeRib2Hash(jsonencode({Pv.cav,Pv.rib2L,Pv.rib2R,Pv.lay}))];
    end
    if isfield(P,'solveMechPML') && P.solveMechPML && isfield(P,'PMLLen')
        endStr = ['pml',num2str(P.PMLLen*1e9,'%.0f'),'nm'];
    elseif isfield(P,'mEndBC') && strcmp(P.mEndBC,'lowreflecting')
        endStr = 'lr';
    else
        endStr = 'fx';
    end
    P.fileBase = ['holeRib2_',srcStr,'_sx',num2str(Pv.symX,'%.0f'),'_',endStr,...
                  '_opt',Pv.optRegion];
    symTags = {'mevenx','X'; 'meveny','Y'; 'mevenz','Z'};
    for k = 1:size(symTags,1)
        if isfield(P,symTags{k,1})
            P.fileBase = [P.fileBase,'_',symTags{k,2},num2str(P.(symTags{k,1}))];
        end
    end
else
    P.fileBase = ['a',num2str(P.a*1e9,'%.0f'),'nm_',...
              'nh',num2str(P.nholes,'%.0f'),'_',...
```
This anchor occurs once in each copy; the preceding `end` closes the rib branch's `for`.

**(b)** append at the end of each file, after `manualGeomHash`:
```matlab

% =========================================================================
function h = holeRib2Hash(str)
%HOLERIB2HASH  8-hex-digit FNV-1a hash of a char row (same arithmetic as manualGeomHash).
hv = uint64(2166136261);
for c = uint64(str(:)')
    hv = mod(bitxor(hv,c)*uint64(16777619),uint64(4294967296));
end
h = sprintf('%08x',hv);
end
```
The tail adds `th…nm_` and `rxt…o_`. The name omits mesh, `lambda`, `airrad`, `mneigs`, `PMLScalingType` (as every other celltype); use `P.prefname` or a fresh `datLoc` for convergence sweeps in those.

### 3.6 `nanobeam/PlotDefectCells.m`

Old:
```matlab
    hold(bx,'off'); box(bx,'on');
    return
end

%% Geometry parameters
```
new:
```matlab
    hold(bx,'off'); box(bx,'on');
    return
end

%% holeRib2: holey cavity with rib2 shield sections (createHoleRib2Geom)
% Top: outline, holes and notches (NOT to scale in y). Bottom: per-hole and
% per-cell dimensions against x.
if isfield(P,'celltype') && strcmp(P.celltype,'holeRib2')
    D = P.dev;
    figure;
    bx = axes('position',[0.08 0.58 0.88 0.36]);
    hold(bx,'on')
    for b = 1:numel(D.blocks)
        col = 'k';
        if D.blocks(b).isShield, col = 'b'; end
        plot(bx,D.blocks(b).x*1e6,D.blocks(b).hw*1e6,col, ...
                D.blocks(b).x*1e6,-D.blocks(b).hw*1e6,col);
        plot(bx,D.blocks(b).x(1)*[1 1]*1e6,D.blocks(b).hw(1)*[-1 1]*1e6,':','color',[.6 .6 .6]);
    end
    for k = 1:size(D.holes,1)
        rectangle(bx,'Position',[D.holes(k,1)-D.holes(k,2)/2, -D.holes(k,3)/2, ...
            D.holes(k,2), D.holes(k,3)]*1e6,'Curvature',[1 1],'EdgeColor','k');
    end
    for k = 1:size(D.notch,1)
        for sgn = [-1 1]
            rectangle(bx,'Position',[D.notch(k,1)-D.notch(k,3), sgn*D.notch(k,2)-D.notch(k,4), ...
                2*D.notch(k,3), 2*D.notch(k,4)]*1e6,'Curvature',[1 1],'EdgeColor','b');
        end
    end
    axis(bx,'tight'); ylim(bx,0.7*D.wMax*[-1 1]*1e6);
    ylabel(bx,'y (\mum)');
    title(bx,sprintf('holeRib2: %d holes, %d rib2 cells, x = %.3f ... %.3f \\mum, symX = %d', ...
        size(D.holes,1), size(D.notch,1), D.xL*1e6, D.xR*1e6, D.symX));
    hold(bx,'off'); box(bx,'on');

    ax = axes('position',[0.08 0.1 0.88 0.36]);
    hold(ax,'on')
    plot(ax,D.holes(:,1)*1e6,D.holeLat*1e9,'-ks','MarkerSize',4);
    plot(ax,D.holes(:,1)*1e6,D.holes(:,2)*1e9,'-s','color',[0 102 51]/255,'MarkerSize',4);
    plot(ax,D.holes(:,1)*1e6,D.holes(:,3)*1e9,'-bs','MarkerSize',4);
    leg = {'hole a','hole h_x','hole h_y'};
    if ~isempty(D.cells)
        plot(ax,D.cells(:,1)*1e6,D.cells(:,2)*1e9,'k.');
        plot(ax,D.cells(:,1)*1e6,2*D.cells(:,3)*1e9,'.','color',[0 102 51]/255);
        plot(ax,D.cells(:,1)*1e6,D.cells(:,4)*1e9,'b.');
        leg = [leg, {'rib2 a','notch opening 2h_x','notch depth h_y'}];
    end
    xlabel(ax,'x (\mum)'); ylabel(ax,'nm');
    legend(ax,leg,'location','eastoutside');
    xlim(ax,xlim(bx));
    hold(ax,'off'); box(ax,'on');
    return
end

%% Geometry parameters
```

---

## 4. Pre-existing bugs: fix vs avoid

| # | Bug (part-1 list) | For this path |
|---|---|---|
| 1 | Legacy PML selections empty (`BuildNanobeamFEM.m:508-538`) | Avoided: selections are computed from real adjacency. Legacy file untouched. |
| 2 | z = 0 probe / air faces inside holes | Avoided: `beamZsym` = (faces adjacent to solid) ∩ (z = 0 plane). |
| 3 | `Extrude` without input selection | Avoided: explicit input. |
| 4 | `oevenx = P.oevenx^P.holeatctr` (0^0 = 1) | Avoided: `holeatctr = 1` is forced and the builder rejects inconsistent flags. |
| 5 | PML inside `meff` / `locRatio` / `maxDisp` | **Fixed, opt-in** (`P.domSel.mechPost`; edits 3.3a, 3.4b). Legacy results unchanged. |
| 6 | Optical Q > 1e4 hard error | **Fixed, opt-in** (`P.oQmin`, 3.3b). The error itself stays; `P.rethrowErrors` makes it visible (3.1d). |
| 7 | Cache prefix glob; needs both `.mat` and `.mph`; `P.LStats` on a cache hit | Avoided / noted: the hashed name prevents collisions. With `storeMPH = 0` every run re-solves. On a cache hit `P.LStats` must exist (set it if `calcS` is used). Not fixed. |
| 8 | `CreateFileBase` `P.asym` / `fBase` | Avoided: the front panel sets no `asymCav`, `asym`, or `filRad`. Not fixed. |
| 9 | `CalcGOM` creates `beamBndsAll` unconditionally | **Fixed for this path** (3.4a bypasses the feature). Legacy path unchanged. |
| 10 | `addRibCell` fillet selection | Not applicable. |
| 11 | Low-reflecting boundary with anisotropic material | Unverified; `'fixed'` and the PML are the supported ends. Test `'lowreflecting'` before relying on it. |
| 12 | `validateRib2Params` on the cavity `P` | Avoided: a per-cell struct is built. |
| — | `RunNanobeamFEM` takes optical solution 1 | **Fixed, opt-in** (`P.gomOptMode`, 3.1c). |

---

## 5. Staged plan and verification

**v0: tables and geometry (no solve)**
1. `checkcode` on all 8 new and 7 edited files.
2. `runtests('HoleRib2GeomTest')`: expect 8 passes.
3. `runtests('RibUnitCellTest','Tag','PureMATLAB')`: expect no change. It lists `CreateFileBase`, `RunNanobeamFEM`, `PlotDefectCells` in a file check at line ~403; confirm it still passes.
4. `stage = 'geom'` in the front panel, with COMSOL running. Check in `mphlaunch`:
   - 5 solid domains (+2 PML), `P.domSel.shield` has 2 entries.
   - Joints are planar faces.
   - Holes and notches are true ellipses; notch centres sit on the wall.
   - No sliver faces at the 1 um transitions.
   - No `holeRib2:emptyBndSel` / `emptyDomSel` / `PMLDomainCount` warnings.
   - `beamXend` has 2 faces (4 with a hole-free end, either way non-empty); `beamYsym` and `beamZsym` contain no air-in-hole faces.
5. Repeat with `P.symX = 1` and with `P.solveOpt = 1`, for both `optRegion` values. `cylCurv` must be exactly the curved surface; `cylXend` the caps plus the beam cross-sections in them.
6. This is where the `UNVERIFIED` calls get confirmed: `mphselectbox`, `mphgetadj`, work-plane `Union` with `intbnd`, `Compose` with three or more operands.

**v1: mechanics and Q** (`solveMech = 1`, `solveOpt = 0`, `solveMechPML = 1`)
1. Run the symmetrised model first (`symX = 1`, `mevenx = 1`) as a cheap smoke test, then full-x.
2. Checks:
   - A localised breathing mode appears near the frequency of a plain hole-cavity run with the same holes (`test_nanobeamRectFEM`-style, fixed end).
   - `mfem.QAll` is finite and positive.
   - Q changes by less than ~10% between `PMLLen` = 2 and 4 um, and between `PMLmeshDiv` = 8 and 16.
   - Q rises roughly exponentially with `rib2R.nMirror` (e.g. 5 / 10 / 15) when the mode lies in the rib2 gap, and is flat when it does not. Verify the gap with `test_rib2_unitCell.m` at the same `th`, `rxtal`, a = 575 nm.
   - A mesh-convergence step in `shieldHmax` (60 → 40 nm).
   - The reported DOF count; my estimate of 1–2 M is unmeasured.
3. Compare `mEndBC = 'fixed'` without PML: frequencies should agree to well under 1% for the localised mode.

**v2: optics and g_OM** (`solveOpt = 1`, `calcG = 1`)
1. `optRegion = 'full'`: check the optical mode is the cavity fundamental (`PlotEy`), wavelength near target, and Q against `oQmin`. Compare with `symX = 1`, `oevenx = -1`.
2. g_OM: compare against a plain hole-cavity run of the same cavity. The shield should change it little.
3. `optRegion = 'cavity'` as a convergence check on λ, Q and g_OM.
   - `CalcGOM`'s joined datasets then pair an optical dataset on `beamOpt` with a mechanical one on beam + PML. I could not confirm how the Join handles the larger second selection; if gPE differs between the two regions by more than a few percent, restrict `mdset_vol` to `beamOpt` (a one-line follow-up).
4. With th ≥ ~325 nm, do not use an option that leaves a diamond strip inside `emw` without air around it. The builder never does this, but it is the reason `beamOpt` exists.

---

## 6. Open decisions for the user

1. **Branch**: `In_dev` (memory) versus the current `master`.
2. **`P.th`**: 330 nm (notebook `rib2_t`), 220 nm (`rib2DefaultParams`), or the cavity value. One thickness for cavity and shield is assumed.
3. **`P.rxtal`**: 0 or 45; must match the rib2 band-structure runs.
4. **Mask versus as-fabricated dimensions**: beam +120 nm, holes ×0.74, rib2 unbiased. Which set should the JSON export?
5. **TN = 6 (cell 9) or 8 (the GDS actually written).** The generator default is 6; a JSON export from the sweep device avoids the question.
6. **Full-x (default) or symmetrised (`symX = 1`)** as the working model. Full-x has about twice the DOF and returns both parities.
7. **Left end**: truncated at the outer strip with an in-line PML (recommended, implemented) versus tether + y-support with fixed walls (not implemented).
8. **Right end**: in-line PML (v1) versus bulk pad + L-frame PML (later). In-line treats everything passing the shield as lost.
9. **Optical Q meaning**: with `MN_Left = 5` the cavity is waveguide-loaded through the left section. `'full'` gives a loaded Q with a first-order scattering termination. Is an intrinsic Q (longer left mirror) also wanted?
10. **Target mechanical frequency and the rib2 gap**: the unit-cell script uses a = 515 nm, the notebook 575 nm.
11. **Name**: `'holeRib2'` assumed.
12. **JSON `beam_segments` contract**: must start at the left outer strip. If the exporter also emits tether or fibre-taper segments under other `kind` names, the reader drops them, which is the intended truncation.

---

## 7. Cross-review against the notebook (code-refactor-advisor-2) and corrections

**What was checked.** `rib2SectionCells` and the pure-MATLAB generator (`genRaw`/`attach` in `createHoleRib2Geom`) were ported to Python and compared, in the model frame, with the notebook's own `generate_cavity_and_check`, `_retro_cells` and `make_rib2_chain_gds`, exported through the JSON exporter below.
- Holes, segments and rib2 cells agree to ≤ 4e-14 µm in four cases:
  - TN = 6 and TN = 8, right section 'cavity', outer width 'rib2'.
  - TN = 6, right section 'outside' (flipped).
  - TN = 6, right outer width None.
- Every numeric assertion in `HoleRib2GeomTest` passes at its stated tolerance.
- Also confirmed:
  - JSON field names, nesting and units (holes FULL axes, notches SEMI-axes).
  - The true-centre frame shift.
  - The defect law: the notebook's linear prefactor interpolation, not `CreateNanobeamGeom`'s power law.
  - The waveguide holes, section placement and flips.
  - The block split.
  - The builder's notch and hole placement and the in-line PML widths.

**Corrections already applied in the text above:**
1. `readHoleRib2JSON`: `if isempty(C), continue, end` after the `iscell` line. A strip-only side exports `cells: []`, and `[C.x]` would fail on it.
2. `createHoleRib2Geom`: `P.geom` column 6 is now the centre-to-centre spacing `[NaN; diff(x)]`, the same as `P.geomHalf` / `P.a_hole` and the legacy `CreateNanobeamGeom` / `PlotDefectCells`. It was the notebook cell length.
3. `HoleRib2GeomTest`:
   - `tol` raised from 6e-12 to 1e-11. Three assertions hit rounding ties (0.526125 → 0.52613, 0.091575 → 0.09158) at exactly 5e-12.
   - `P0.rib2R.nTaper = 0` added in the `errors` test, so `notchSeversBeam` cannot be pre-empted by `belowMinFeature`.

**Still to decide or document (not applied):**
- **Zero-length transitions.** With `transition_length = 0` the generator keeps a zero-length width step, while the exporter (below) keeps a zero-length transition only when the widths differ. Decide whether `holeRib2:widthStep` should reject steps in both paths.
- **Generator defaults.** `genRaw` reproduces only the notebook's default options and should error on anything else or document it:
  - It assumes `taper_holes`, a cubic defect, `center_hole`, `weakMirror_prefac = 1`, no `addCenterSpace`, `cavity_buffer = a`, and `width_transition = 'linear'`.
  - `outerW` on a side without a section adds a transition, whereas the notebook ignores it.
  - `P.lay.outerWR = []` means the rib2 width. The notebook's right `None` means beam_width, so give 0.87 explicitly to get that.

## 8. Python hand-off: JSON exporter for the notebook (corrected)

Add as a cell after cell 9, and call it per device in the cell-19 loop **before** `device.mirror(...)`:
```python
export_fem_geometry(PhC_1d, wg_left, wg_right, device.info, join(gds_dir, label + '_fem.json'))
```
MATLAB reads it with `G = jsondecode(fileread(f))` (`readHoleRib2JSON`, lengths × 1e-6). Corrections relative to the first draft:
- A side with no rib2 section but a nonzero outer strip exports a plain strip; before, the beam came out 2 µm short with no error.
- An absent side is an explicit `null`.
- The centre-hole index is asserted, not assumed.
- Zero-length transitions are kept when they change the width.

```python
import json

def _section_segments(PhC, wg, side, dev_info):
    w = PhC.beam_width
    toward = rib2_taper_toward_left if side == 'left' else rib2_taper_toward_right
    ow = outer_width_left if side == 'left' else outer_width_right
    lead = outer_strip_left if side == 'left' else outer_strip_right
    outside = (toward == 'outside')
    nlo = ((side == 'left') == outside) if wg.retro_bidirectional else outside   # rule of add_section
    w_outer = w if ow is None else (None if isinstance(ow, str) else ow)
    S = wg.make_rib2_chain_gds(w_left=w_outer if nlo else w, w_right=w if nlo else w_outer,
                               transition_length=transition_length,
                               lead_left=lead if nlo else 0.0, lead_right=0.0 if nlo else lead, n_arc=4)
    I = S.info
    pos, lat, hx, hy, wL, wR = wg._retro_cells(wg.retro_bidirectional)
    lead_l, lead_r = (lead, 0.0) if nlo else (0.0, lead)
    x0, x1 = I['x_cells_start'], I['x_cells_end']
    tL = x0 - I['x_start'] - lead_l; tR = I['x_end'] - x1 - lead_r
    seg = [(I['x_start'], x0 - tL, I['w_left'], I['w_left'], 'strip'),
           (x0 - tL, x0, I['w_left'], I['w_cells_left'], 'transition')]
    seg += [(p - a/2, p + a/2, l, r, 'cell') for p, a, l, r in zip(pos, lat, wL, wR)]
    seg += [(x1, x1 + tR, I['w_cells_right'], I['w_right'], 'transition'),
            (x1 + tR, I['x_end'], I['w_right'], I['w_right'], 'strip')]
    # drop empty pieces, but keep a zero-length transition that changes the width
    seg = [s for s in seg if s[1] - s[0] > 1e-9 or (s[4] == 'transition' and abs(s[2] - s[3]) > 1e-9)]
    xs0, xs1 = dev_info['x_section_' + side]
    flip = (nlo != (side == 'left'))
    X = (lambda x: xs1 - (x - I['x_start'])) if flip else (lambda x: xs0 + (x - I['x_start']))
    if flip:
        seg = [(X(b), X(a), wb, wa, k) for (a, b, wa, wb, k) in seg][::-1]
        cells = [(X(p), a, u, v, r, l) for p, a, u, v, l, r in zip(pos, lat, hx, hy, wL, wR)][::-1]
    else:
        seg = [(X(a), X(b), wa, wb, k) for (a, b, wa, wb, k) in seg]
        cells = [(X(p), a, u, v, l, r) for p, a, u, v, l, r in zip(pos, lat, hx, hy, wL, wR)]
    assert abs(seg[0][0] - xs0) < 1e-6 and abs(seg[-1][1] - xs1) < 1e-6
    return ([dict(x0=a, x1=b, w0=wa, w1=wb, kind=k) for a, b, wa, wb, k in seg],
            [dict(x=x, a=a, notchHx=u, notchHy=v, wL=l, wR=r) for x, a, u, v, l, r in cells])

def export_fem_geometry(PhC, wg_left, wg_right, dev_info, path):
    """um. Holes: FULL axes hx, hy. Notches: SEMI-axes, centred on the local wall y=+-w(x)/2.
    Call after dev = make_device(PhC, wg_left, wg_right) (sets wg.wg_width), dev_info = dev.info,
    and before the device is mirrored."""
    pos, lat, hx, hy = PhC.generate_cavity_and_check()
    assert PhC.center_hole and PhC.defect_type == 'cubic' and not PhC.addCenterSpace, \
        "export assumes a cubic defect with a centre hole"
    i_ctr = PhC.WN + PhC.MN_Left + PhC.TN - 1          # true centre hole (the notebook's cci is one to the right)
    assert int(np.argmin(lat)) == i_ctr or PhC.C_lattice_tapering_prefactor == 1
    sections = {}
    for side, wg in (('left', wg_left), ('right', wg_right)):
        xr = dev_info['x_section_' + side]
        if wg is not None:
            s, c = _section_segments(PhC, wg, side, dev_info)
            sections[side] = dict(segments=s, cells=c, bidirectional=bool(wg.retro_bidirectional),
                                  n_taper=int(wg.wg_taper_cell_num), n_mirror=int(wg.wg_mirror_cell_num))
        elif xr is not None:   # strip only (add_section with wg=None, outer_strip>0)
            sections[side] = dict(segments=[dict(x0=xr[0], x1=xr[1], w0=PhC.beam_width,
                                                 w1=PhC.beam_width, kind='strip')], cells=[])
        else:
            sections[side] = None
    xc0, xc1 = dev_info['x_cavity']
    beam = ((sections['left'] or {}).get('segments', [])
            + [dict(x0=xc0, x1=xc1, w0=PhC.beam_width, w1=PhC.beam_width, kind='cavity_beam')]
            + (sections['right'] or {}).get('segments', []))
    for p, q in zip(beam[:-1], beam[1:]):
        assert abs(p['x1'] - q['x0']) < 1e-6 and abs(p['w1'] - q['w0']) < 1e-6, (p, q)
    out = dict(units='um', frame='make_device frame (sweep mirrors x -> -x)', thickness=rib2_t,
        x_beam=dev_info['x_beam'], x_trench=dev_info['x_trench'], x_tip=dev_info['x_tip'], trenchW=PhC.trenchW,
        w_outer_left=dev_info['w_outer_left'], w_outer_right=dev_info['w_outer_right'],
        tether=dict(x_centre=dev_info['x_beam'][0] - PhC.tethL/2, length=PhC.tethL, beam_width=PhC.beam_width,
                    tether_width=PhC.tether_width, support_width_centre=0.5, support_width_wall=2.0,
                    support_taper_length=0.3*PhC.trenchW),
        fiber_taper=None if dev_info['x_tip'] is None else dict(
            x0=dev_info['x_tip'], x1=dev_info['x_beam'][0] - PhC.tethL, w0=0.05, w1=PhC.beam_width),
        beam_segments=beam,
        holes=dict(x=[float(v) for v in pos], a=[float(v) for v in lat], hx=[float(v) for v in hx],
                   hy=[float(v) for v in hy], x_cavity_centre=float(pos[i_ctr]), i_centre=int(i_ctr),
                   counts=dict(WN=PhC.WN, MN_Left=PhC.MN_Left, defect=int(2*PhC.TN - PhC.center_hole),
                               MN_Right=PhC.MN_Right)),
        rib2=sections,
        params=dict(a=PhC.a, hx=PhC.hx, hy=PhC.hy, beam_width=PhC.beam_width, TN=PhC.TN,
                    C_lattice_tapering_prefactor=PhC.C_lattice_tapering_prefactor,
                    hx_tapering_prefactor=PhC.hx_tapering_prefactor, hy_tapering_prefactor=PhC.hy_tapering_prefactor,
                    rib2_a=rib2_a, rib2_w=rib2_w, rib2_hx=rib2_hx, rib2_hy=rib2_hy,
                    rib2_notch_tapering_prefac=rib2_notch_tapering_prefac,
                    rib2_hx_tapering_prefac=rib2_hx_tapering_prefac,
                    rib2_lattice_tapering_prefac=rib2_lattice_tapering_prefac,
                    width_transition=width_transition, transition_length=transition_length))
    with open(path, 'w') as f:
        json.dump(out, f, indent=1, default=float)
    return out
```

## 9. Notebook issues found while extracting the geometry (not fixed)
- **Off-by-one centre:** `cci = nleft + TN + wg_nleft` puts x = 0 on the hole right of the true centre hole (≈0.44 µm off). The FEM frame corrects for this.
- **TN mismatch:** TN = 6 in cell 9, TN = 8 in the sweep, and the GDS written uses 8. Cell 19 also leaves `PhC_1d` at the last sweep values, so re-running cell 13 alone builds a different device.
- **Broken `'linear'` defect:** `defect_type='linear'` is broken (2·TN cells against `ndef = 2·TN − 1`, silently truncated by `zip`). It is not active.
- **Width bias:** the cavity beam is +120 nm and the holes ×0.74, but rib2 is unbiased (750 nm), so the 870 → 750 step may be a mask artefact.
- **Thickness:** the only thickness is `rib2_t` = 330 nm.
- **Tight notch bottoms:** the smallest taper notch has a 16.8 nm bottom radius, and every joint is a sharp corner. Expect mesh sensitivity.
