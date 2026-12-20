function O = solveOpticalX_rib2(P, opt)
%SOLVEOPTICALX_RIB2  TE-like optical eigenfrequencies of the rib2 cell at X only.
%
%   O   = solveOpticalX_rib2(P)
%   O   = solveOpticalX_rib2(P, opt)
%   opt = solveOpticalX_rib2('defaults')
%
%   One COMSOL eigenfrequency solve at kx = pi/a, then the band-1 transparency
%   numbers of opticalTransparencyAtX (f1, f2, x, R, m). The model is
%   solveOpticalX_hole with the hole replaced by the rib2 edge notch.
%
%   MODEL (frame of buildRib2UnitCell: beam along x, width y, thickness z). A
%   QUARTER cell, rect cross-section:
%     diamond  x in [-a/2, a/2], y in [0, beamW/2], z in [0, th/2], minus the
%              elliptic cylinder centred ON THE WALL at (x, y) = (0, beamW/2)
%              with SEMI-axes notchHx (x) and notchHy (y). P.notchHx and
%              P.notchHy are semi-axes already (as buildRib2UnitCell and the
%              Python rib2 hx, hy); nothing is halved.
%     air      y in [0, airYFactor*beamW], z in [0, airZFactor*th]. The notch
%              opens onto the wall, so its air is part of this one domain.
%     x = -a/2, a/2    Floquet periodic, kF = (pi/a, 0, 0)
%     y = 0            PEC  (E_y even in y)
%     z = 0            PMC  (in-plane E even in z: TE-like family)
%                      -> the family the TE0 mode of the feeding strip couples to
%     outer air faces  Scattering (no PML)
%     diamond n = opt.nDiamond on the beam domain ONLY; air n = 1, sigma = 0
%   The builder stops unless it finds exactly two domains and exactly one of
%   them inside the bounding box of the beam (the diamond).
%
%   EIGENVALUE SEARCH. opt.neigs modes around shift = opt.shiftFrac*c/(2a).
%   At X every air-box mode lies above the light line c/(2a) and no mode of
%   the structure lies below c/(2*a*nDiamond), so the guided modes are the few
%   between the two. O.certified is true when the search reached down to
%   c/(2*a*nDiamond), i.e. band 1 cannot have been missed; a warning is issued
%   otherwise (raise opt.neigs or lower opt.shiftFrac).
%
%   NOTCH TIP. The notch bottom has radius of curvature notchHx^2/notchHy
%   (3.2 nm at notchHx = 40, notchHy = 500 nm). The mesh resolves a curve with
%   elements of about hcurve*radius, but never below hmin, so the minimum
%   element size is lowered to hcurve*rTip when that is below opt.hminBeam,
%   down to opt.hminFloor. O.rTip and O.hminUsed report it.
%   unitCellAdapter_rib2 keeps such tips out of the search (cfg.minTipRadius).
%
%   INPUTS
%     P     struct with a, beamW, th, notchHx, notchHy in metres (the P of
%           unitCellAdapter_rib2 / rib2DefaultParams).
%     opt   struct, all fields optional ('defaults' lists them):
%       nDiamond 2.386   neigs 8        shiftFrac 0.7
%       lambdaWindow [1500e-9 1600e-9]  minFreq 10e12   llTol 0
%       airYFactor 1.5   airZFactor 3.5
%       hmaxBeam 129.2e-9  hminBeam 3.875e-9  hminFloor 1.5e-9  hmaxAir 310e-9
%       hgrad 1.5  hcurve 0.6  hnarrow 0.5
%       copyMesh true    identical mesh on the two periodic faces
%       saveMPH  ''      full path of an .mph to write after the solve
%       rethrow  false   true: errors propagate instead of status 'failed'
%
%   OUTPUT  struct O = opticalTransparencyAtX output (freqs, modes, f_LL, f_D,
%     f1, f2, f_t, f_c, h, x, R, D, m, status 'ok' | 'failed', reason,
%     message) plus
%       freqsComplex  eigenfrequencies as returned (Hz)
%       shift         search frequency used (Hz)
%       certified     band 1 cannot have been missed (see above)
%       rTip, hminUsed   notch-tip radius and minimum element size used (m)
%       ndofs, tSolve number of DOFs (NaN if unknown), wall time of the call (s)
%     When COMSOL throws, status is 'failed', reason 'solve_error' and
%     O.message holds the error text.
%
%   Requires COMSOL with LiveLink (RF Module: 'emw'). The model is created
%   under a unique tag and removed on exit; other models on the server are
%   left alone.
%
%   See also OPTICALTRANSPARENCYATX, RIB2SCOREGP, SOLVEOPTICALX_HOLE,
%   BUILDRIB2UNITCELL, BAYESOPTUNITCELL.

if nargin >= 1 && (ischar(P) || isstring(P)) && strcmp(P, 'defaults')
    O = optDefaults();
    return;
end
narginchk(1, 2);
def = optDefaults();
if nargin < 2 || isempty(opt), opt = struct(); end
fn = fieldnames(def);
for k = 1:numel(fn)
    if ~isfield(opt, fn{k}) || (isempty(opt.(fn{k})) && ~ischar(opt.(fn{k})))
        opt.(fn{k}) = def.(fn{k});
    end
end

req = {'a', 'beamW', 'th', 'notchHx', 'notchHy'};
for k = 1:numel(req)
    if ~isfield(P, req{k})
        error('solveOpticalX_rib2:missingField', 'P.%s is missing.', req{k});
    end
    validateattributes(P.(req{k}), {'numeric'}, ...
        {'scalar', 'real', 'finite', 'positive'}, mfilename, ['P.', req{k}]);
end
if 2*P.notchHx >= P.a || P.notchHy >= P.beamW/2
    error('solveOpticalX_rib2:notchTooLarge', ...
        ['The notch (SEMI-axes notchHx = %.1f nm, notchHy = %.1f nm) must satisfy ', ...
         '2*notchHx < a = %.1f nm and notchHy < beamW/2 = %.1f nm.'], ...
        P.notchHx*1e9, P.notchHy*1e9, P.a*1e9, P.beamW/2*1e9);
end

c0      = 299792458;
tStart  = tic;
O       = failedResult(P.a, opt, '');
shift   = opt.shiftFrac*c0/(2*P.a);
rTip    = P.notchHx^2/P.notchHy;
hminUse = min(opt.hminBeam, max(opt.hminFloor, opt.hcurve*rTip));
try
    [fC, ndofs]    = buildAndSolve(P, opt, shift, hminUse);
    O              = opticalTransparencyAtX(fC, P.a, opt);
    O.freqsComplex = fC(:).';
    O.ndofs        = ndofs;
    % The solver returns the neigs eigenvalues NEAREST to the shift, so every
    % mode within reach = max|f - shift| was returned. Band 1 cannot have been
    % missed when that disc reaches the lowest frequency a mode can have.
    reach       = max(abs(fC(isfinite(fC)) - shift));
    O.certified = ~isempty(reach) && (shift - reach) <= O.f_D;
    if strcmp(O.status, 'ok') && ~O.certified
        warning('solveOpticalX_rib2:notCertified', ...
            ['The %d modes around %.1f THz reach down to %.1f THz only, above ', ...
             'c/(2*a*nDiamond) = %.1f THz: a band below f1 = %.1f THz cannot be ', ...
             'excluded. Raise opt.neigs or lower opt.shiftFrac.'], ...
            numel(fC), shift*1e-12, (shift - reach)*1e-12, O.f_D*1e-12, O.f1*1e-12);
    end
catch ME
    if opt.rethrow
        rethrow(ME);
    end
    O.reason  = 'solve_error';
    O.message = ME.message;
    warning('solveOpticalX_rib2:failed', 'Optical X-point solve failed: %s', ME.message);
end
O.shift    = shift;
O.rTip     = rTip;
O.hminUsed = hminUse;
O.tSolve   = toc(tStart);
end

%% ========================================================================
function opt = optDefaults()
opt.nDiamond     = 2.386;       % configs/materials.yaml refractive_index_1550nm
opt.neigs        = 8;           % modes requested at X
opt.shiftFrac    = 0.7;         % shift = shiftFrac*c/(2a); guided modes lie in
                                % [1/nDiamond, 1]*c/(2a) = [0.42, 1]*c/(2a)
opt.lambdaWindow = [1500e-9 1600e-9];   % m; f_t = c/min(lambdaWindow)
opt.minFreq      = 10e12;       % Hz; below: scattering-boundary pseudo-modes
opt.llTol        = 0;           % band 1 found: f1 < c/(2a)*(1 - llTol)
opt.airYFactor   = 1.5;         % air: y in [0, airYFactor*beamW]
opt.airZFactor   = 3.5;         % air: z in [0, airZFactor*th]
opt.hmaxBeam     = 129.2e-9;    % m, mesh of comsol/omc_unitcell.mph
opt.hminBeam     = 3.875e-9;
opt.hminFloor    = 1.5e-9;      % lowest hmin used for a sharp notch tip
opt.hmaxAir      = 310e-9;
opt.hgrad        = 1.5;
opt.hcurve       = 0.6;
opt.hnarrow      = 0.5;
opt.copyMesh     = true;
opt.saveMPH      = '';
opt.rethrow      = false;
end

%% ========================================================================
function O = failedResult(a, opt, msg)
O = opticalTransparencyAtX([], a, opt);     % status 'failed', numbers NaN
O.reason       = 'not_run';
O.message      = msg;
O.freqsComplex = [];
O.certified    = false;
O.ndofs        = NaN;
end

%% ========================================================================
function [fC, ndofs] = buildAndSolve(P, opt, shift, hminUse)
%BUILDANDSOLVE  Geometry, materials, physics, mesh, one eigenvalue solve.
import com.comsol.model.*
import com.comsol.model.util.*

tag   = char(ModelUtil.uniquetag('optx'));
model = ModelUtil.create(tag);
tidy  = onCleanup(@() removeModel(tag));

%% parameters
model.param.set('a',       sprintf('%.12g[m]', P.a));
model.param.set('notchHx', sprintf('%.12g[m]', P.notchHx));        % SEMI-axis
model.param.set('notchHy', sprintf('%.12g[m]', P.notchHy));        % SEMI-axis
model.param.set('th',      sprintf('%.12g[m]', P.th));
model.param.set('beamW',   sprintf('%.12g[m]', P.beamW));
model.param.set('yAir',    sprintf('%.12g[m]', opt.airYFactor*P.beamW));
model.param.set('zAir',    sprintf('%.12g[m]', opt.airZFactor*P.th));
model.param.set('sel_w',   sprintf('%.12g[m]', 10e-9));
model.param.set('kx',      'pi/a');                                 % X point

%% geometry: quarter cell, y >= 0 and z >= 0
model.modelNode.create('comp1');
g = model.geom.create('geom1', 3);

beam = g.feature.create('beam', 'Block');
beam.set('size', {'a' 'beamW/2' 'th/2'});
beam.set('pos',  {'-a/2' '0' '0'});
notch = g.feature.create('notch', 'ECone');         % rat = 1: elliptic cylinder
notch.set('pos', {'0' 'beamW/2' '0'});              % centred ON the wall
notch.set('axis', [0 0]);                           % along z (as solveOpticalX_hole)
notch.set('semiaxes', {'notchHx' 'notchHy'});       % semi-axes: NOT halved
notch.set('h', 'th/2');
notch.set('rat', '1');
dif = g.feature.create('dif1', 'Difference');
dif.selection('input').set({'beam'});
dif.selection('input2').set({'notch'});
air = g.feature.create('air', 'Block');
air.set('size', {'a' 'yAir' 'zAir'});
air.set('pos',  {'-a/2' '0' '0'});

% boundary selections (faces lying in a plane: both limits of one coordinate)
boxSel(g, 'xL',    2, 'x', '-a/2', 'xboundaries');
boxSel(g, 'xR',    2, 'x', 'a/2',  'xboundaries');
boxSel(g, 'y0Sel', 2, 'y', '0',    '');
boxSel(g, 'z0Sel', 2, 'z', '0',    '');
boxSel(g, 'yOut',  2, 'y', 'yAir', 'airOuter');
boxSel(g, 'zOut',  2, 'z', 'zAir', 'airOuter');
% The diamond domain: the only domain that lies entirely inside the bounding
% box of the beam. The notch air does not: it is one domain with the outer
% air, which leaves the box.
bd = g.feature.create('beamDom', 'BoxSelection');
bd.set('entitydim', 3);
bd.set('xmin', '-a/2-sel_w').set('xmax', 'a/2+sel_w');
bd.set('ymin', '-sel_w').set('ymax', 'beamW/2+sel_w');
bd.set('zmin', '-sel_w').set('zmax', 'th/2+sel_w');
bd.set('condition', 'inside');
g.run;

need = {'geom1_xL', 2; 'geom1_xR', 2; 'geom1_y0Sel', 2; 'geom1_z0Sel', 2; ...
        'geom1_yOut', 2; 'geom1_zOut', 2; 'geom1_beamDom', 3};
for k = 1:size(need, 1)
    if selCount(model, need{k, 1}, need{k, 2}) == 0
        error('solveOpticalX_rib2:emptySelection', ...
            'Selection ''%s'' is empty; the geometry is not what the builder expects.', ...
            need{k, 1});
    end
end
% Exactly one diamond and one air domain. More than two domains means the
% notch air was split off (it would then be given n = 1 correctly, but the
% domain count says the geometry is not the expected one); a beamDom of two
% domains means notch air would be meshed and filled as diamond.
nDom  = g.getNDomains();
nBeam = selCount(model, 'geom1_beamDom', 3);
if nDom ~= 2 || nBeam ~= 1
    error('solveOpticalX_rib2:unexpectedDomains', ...
        ['Expected 2 domains (diamond, air) with 1 in the beam selection; found ', ...
         '%d domain(s), %d in the beam selection.'], nDom, nBeam);
end

%% materials: air everywhere, then diamond on the beam domain (later wins)
comp   = model.component('comp1');
eye3   = @(s) {s '0' '0' '0' s '0' '0' '0' s};
matAir = comp.material.create('matAir', 'Common');
matAir.label('Air');
matAir.selection.all;
setOptical(matAir, 1, eye3);
matDia = comp.material.create('matDia', 'Common');
matDia.label('Diamond');
matDia.selection.named('geom1_beamDom');
setOptical(matDia, opt.nDiamond, eye3);

%% physics
emw = comp.physics.create('emw', 'ElectromagneticWaves', 'geom1');
pc = emw.create('pc1', 'PeriodicCondition', 2);
pc.selection.named('geom1_xboundaries_bnd');
pc.set('PeriodicType', 'Floquet');
pc.set('kFloquet', {'kx'; '0'; '0'});
symY = emw.create('sympy', 'SymmetryPlane', 2);     % (as runOpticalBand_1D.m:189-191)
symY.selection.named('geom1_y0Sel');
symY.set('Symmetry_type', 'pec');
symZ = emw.create('sympz', 'SymmetryPlane', 2);
symZ.selection.named('geom1_z0Sel');
symZ.set('Symmetry_type', 'pmc');
sc = emw.create('sctr1', 'Scattering', 2);
sc.selection.named('geom1_airOuter_bnd');

%% mesh
model.param.set('hmaxBeam', sprintf('%.12g[m]', opt.hmaxBeam));
model.param.set('hminBeam', sprintf('%.12g[m]', hminUse));
model.param.set('hmaxAir',  sprintf('%.12g[m]', opt.hmaxAir));
mesh = model.mesh.create('mesh', 'geom1');
buildMesh(mesh, opt, opt.copyMesh);
try
    mesh.run;
catch ME
    if ~opt.copyMesh
        rethrow(ME);
    end
    warning('solveOpticalX_rib2:copyMeshFailed', ...
        ['Meshing with identical periodic faces failed (%s). Falling back to a ', ...
         'free tetrahedral mesh.'], ME.message);
    model.mesh.remove('mesh');
    mesh = model.mesh.create('mesh', 'geom1');
    buildMesh(mesh, opt, false);
    mesh.run;
end

%% study and solver (one eigenvalue solve, no sweep)
shiftStr = sprintf('%.12g[Hz]', shift);
study = model.study.create('std1');
eigStep = study.create('eig', 'Eigenfrequency');
eigStep.set('neigsactive', true).set('neigs', opt.neigs);
eigStep.set('shiftactive', true).set('shift', shiftStr);

solv = model.sol.create('solv');
solv.study('std1');
solv.attach('std1');
st = solv.create('st1', 'StudyStep');
st.set('study', 'std1').set('studystep', 'eig');
vr = solv.create('v1', 'Variables');
vr.set('control', 'eig');
e1 = solv.create('e1', 'Eigenvalue');
e1.set('transform', 'eigenfrequency');
e1.set('neigs', opt.neigs);
% The solver node does not inherit the study's eigunit: give the unit. eigref
% is the linearization point; at its default 0 the Scattering condition
% divides by zero (see runOpticalBand_3D.m:258-269).
e1.set('shift', shiftStr);
try
    e1.set('transeigref', true);
catch
end
e1.set('eigref', shiftStr);

ndofs = NaN;
try
    xm    = mphxmeshinfo(model, 'soltag', 'solv', 'studysteptag', 'st1');
    ndofs = xm.ndofs;
catch
end

runSolverChecked(model, 'solv', ndofs);

%% eigenfrequencies
ods = model.result.dataset.create('odset', 'Solution');
ods.set('solution', 'solv');
try
    fC = mphglobal(model, 'emw.freq', 'dataset', 'odset', 'complexout', 'on');
catch
    % lambda = -i*2*pi*f for the eigenfrequency transform
    info = mphsolinfo(model, 'soltag', 'solv');
    fC   = 1i*info.solvals/(2*pi);
end
fC = double(fC(:)).';

if ~isempty(opt.saveMPH)
    try
        mphsave(model, opt.saveMPH);
    catch ME
        warning('solveOpticalX_rib2:saveFailed', 'Could not save %s: %s', ...
            opt.saveMPH, ME.message);
    end
end
end

%% ========================================================================
function boxSel(g, tag, dim, axisName, at, cumulative)
%BOXSEL  Entities lying in the plane <axisName> = at (within sel_w/2).
s = g.feature.create(tag, 'BoxSelection');
s.set('entitydim', dim);
s.set([axisName, 'min'], [at, '-sel_w/2']);
s.set([axisName, 'max'], [at, '+sel_w/2']);
s.set('condition', 'inside');
if ~isempty(cumulative)
    try
        g.selection.create(cumulative, 'CumulativeSelection');
    catch
        % already created by an earlier call
    end
    s.set('contributeto', cumulative);
end
end

%% ========================================================================
function n = selCount(model, selTag, dim)
try
    n = numel(model.selection(selTag).entities(dim));
catch
    try
        n = numel(model.selection(selTag).inputEntities());
    catch
        n = 0;
    end
end
end

%% ========================================================================
function setOptical(mat, n, eye3)
%SETOPTICAL  Lossless isotropic medium of index n. Both the permittivity and
%   the refractive-index groups are filled, so either displacement-field model
%   of the interface finds its property. Conductivity is exactly 0: a small
%   value leaves sigma/(i*omega) in the Scattering condition.
mat.propertyGroup('def').set('relpermittivity',      eye3(sprintf('%.12g', n^2)));
mat.propertyGroup('def').set('relpermeability',      eye3('1'));
mat.propertyGroup('def').set('electricconductivity', eye3('0'));
rg = mat.propertyGroup.create('RefractiveIndex', 'Refractive index');
rg.set('n',  eye3(sprintf('%.12g', n)));
rg.set('ki', eye3('0'));
end

%% ========================================================================
function buildMesh(mesh, opt, copyFaces)
%BUILDMESH  Sizes of the Python template: finer in the diamond than in the air.
sz = mesh.feature('size');
sz.set('custom', 'on');
sz.set('hmax', 'hmaxAir');
sz.set('hmin', 'hminBeam');
sz.set('hgrad', opt.hgrad);
sz.set('hcurve', opt.hcurve);
sz.set('hnarrow', opt.hnarrow);
sb = mesh.create('sizeBeam', 'Size');
sb.selection.geom('geom1', 3);
sb.selection.named('geom1_beamDom');
sb.set('custom', 'on');
sb.set('hmaxactive', true);
sb.set('hmax', 'hmaxBeam');
sb.set('hminactive', true);
sb.set('hmin', 'hminBeam');
if copyFaces
    ft = mesh.create('ftri1', 'FreeTri');
    ft.selection.named('geom1_xL');
    cp = mesh.create('cpf1', 'CopyFace');
    cp.selection('source').named('geom1_xL');
    cp.selection('destination').named('geom1_xR');
end
mesh.create('ftet1', 'FreeTet');
end

%% ========================================================================
function runSolverChecked(model, solTag, dofs)
%RUNSOLVERCHECKED  runAll with a diagnosis on failure (after the helper of the
%   same name in nanobeam/SolveNanobeamFEM.m:968): tell a failed solve from a
%   COMSOL server that stopped answering.
try
    model.sol(solTag).runAll;
catch err
    try
        modelTags = cell(com.comsol.model.util.ModelUtil.tags());
        fprintf(2, 'optical X solve failed (~%g DOFs); server answers, models: {%s}\n', ...
            dofs, strjoin(modelTags, ', '));
    catch connErr
        error('solveOpticalX_rib2:serverLost', ...
            ['COMSOL server stopped answering during the optical X-point solve ', ...
             '(~%g DOFs).\nOriginal error: %s\nProbe error: %s'], ...
            dofs, err.message, connErr.message);
    end
    rethrow(err);
end
end

%% ========================================================================
function removeModel(tag)
try
    com.comsol.model.util.ModelUtil.remove(tag);
catch
end
end
