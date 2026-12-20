function O = solveOpticalX_hole(P, opt)
%SOLVEOPTICALX_HOLE  TE-like optical eigenfrequencies of the hole cell at X only.
%
%   O   = solveOpticalX_hole(P)
%   O   = solveOpticalX_hole(P, opt)
%   opt = solveOpticalX_hole('defaults')
%
%   One COMSOL eigenfrequency solve at kx = pi/a, then the gap between the two
%   lowest guided modes (opticalGapAtX). The scheme of
%   python-scripts/scripts/run_opt_comsol.py with the rect template
%   comsol/omc_unitcell.mph and the Tidy3D "x_only" gap rule.
%
%   MODEL (MATLAB frame: beam along x, width y, thickness z). A QUARTER cell,
%   RECT cross-section only:
%     diamond  x in [-a/2, a/2], y in [0, bw/2], z in [0, th/2], minus the
%              elliptic hole with SEMI-axes hx/2, hy/2 (P.hx, P.hy are FULL
%              diameters, as buildHoleUnitCell; the Python hx, hy are
%              semi-axes: hx_MATLAB = 2*hx_Python)
%     air      y in [0, airYFactor*bw], z in [0, airZFactor*th]
%     x = -a/2, a/2    Floquet periodic, kF = (pi/a, 0, 0)
%     y = 0            PEC  (E_y even in y: the Python "opt TE" study)
%     z = 0            PMC  (in-plane E even in z: TE-like family)
%     outer air faces  Scattering (no PML)
%     diamond n = opt.nDiamond on the beam domain ONLY; air n = 1, sigma = 0
%   Eigenvalue search around shift = min(c/lambdaTarget, shiftFrac*c/(2a)),
%   opt.neigs modes; the REAL part of each eigenfrequency is used.
%
%   WHY A SEPARATE BUILDER and not buildHoleUnitCell with a flag: that builder
%   feeds the mechanical scripts (solid on every domain, runBands.m:217-220), its
%   air region is a half-cylinder of the FULL thickness around the y-cut beam,
%   and its default cross-section is isoFit. A z = 0 PMC plane needs the air cut
%   at z = 0 too, and per-domain materials need named domain selections;
%   retrofitting both would renumber the domains and boundaries that the
%   existing callers rely on.
%
%   INPUTS
%     P     struct with a, hx, hy, beam_width, th in metres (holeBuildP of
%           unitCellAdapter_hole). P.d_in, P.d_out and P.xsect are NOT used:
%           the walls are vertical and the section is rect.
%     opt   struct, all fields optional ('defaults' lists them):
%       nDiamond 2.386   neigs 6        lambdaTarget 1550e-9   shiftFrac 0.92
%       minFreq 10e12    llTol 0        airYFactor 1.5         airZFactor 2.5
%       hmaxBeam 129.2e-9  hminBeam 3.875e-9  hmaxAir 310e-9
%       hgrad 1.5  hcurve 0.6  hnarrow 0.5   (mesh of the Python template)
%       copyMesh true    identical mesh on the two periodic faces
%       saveMPH  ''      full path of an .mph to write after the solve
%       rethrow  false   true: errors propagate instead of status 'failed'
%
%   OUTPUT  struct O = opticalGapAtX output (freqs, guided, nGuided, f_LL, G_o,
%     f_lo, f_hi, f_o_c, status 'ok' | 'no_gap') plus
%       freqsComplex  eigenfrequencies as returned (Hz)
%       shift         search frequency used (Hz)
%       ndofs, tSolve number of DOFs (NaN if unknown), wall time of the call (s)
%       status        'failed' when COMSOL threw; O.message holds the reason
%                     and G_o, f_lo, f_hi, f_o_c are NaN
%
%   Requires COMSOL with LiveLink (RF Module: 'emw'). The model is created
%   under a unique tag and removed on exit; other models on the server are
%   left alone.
%
%   See also OPTICALGAPATX, OMCSCOREGP, BAYESOPTUNITCELL, BUILDHOLEUNITCELL.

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

req = {'a', 'hx', 'hy', 'beam_width', 'th'};
for k = 1:numel(req)
    if ~isfield(P, req{k})
        error('solveOpticalX_hole:missingField', 'P.%s is missing.', req{k});
    end
    validateattributes(P.(req{k}), {'numeric'}, ...
        {'scalar', 'real', 'finite', 'positive'}, mfilename, ['P.', req{k}]);
end
if P.hx >= P.a || P.hy >= P.beam_width
    error('solveOpticalX_hole:holeTooLarge', ...
        ['The hole (hx = %.1f nm, hy = %.1f nm, FULL diameters) must fit ', ...
         'inside the cell (a = %.1f nm, beam_width = %.1f nm).'], ...
        P.hx*1e9, P.hy*1e9, P.a*1e9, P.beam_width*1e9);
end
if (isfield(P, 'd_in') && P.d_in ~= 0) || (isfield(P, 'd_out') && P.d_out ~= 0)
    warning('solveOpticalX_hole:sidewallIgnored', ...
        'P.d_in / P.d_out are ignored: the optical X-point model has vertical walls.');
end

c0      = 299792458;
tStart  = tic;
O       = failedResult(P.a, opt, '');
O.shift = min(c0/opt.lambdaTarget, opt.shiftFrac*c0/(2*P.a));
try
    [fC, ndofs]    = buildAndSolve(P, opt, O.shift);
    shift          = O.shift;
    O              = opticalGapAtX(fC, P.a, opt);
    O.freqsComplex = fC(:).';
    O.shift        = shift;
    O.ndofs        = ndofs;
    O.message      = '';
catch ME
    if opt.rethrow
        rethrow(ME);
    end
    O.message = ME.message;
    warning('solveOpticalX_hole:failed', 'Optical X-point solve failed: %s', ME.message);
end
O.tSolve = toc(tStart);
end

%% ========================================================================
function opt = optDefaults()
opt.nDiamond     = 2.386;       % configs/materials.yaml refractive_index_1550nm
opt.neigs        = 6;           % n_bands_opt (half model in thickness)
opt.lambdaTarget = 1550e-9;     % m
opt.shiftFrac    = 0.92;        % shift = min(c/lambdaTarget, shiftFrac*c/(2a))
opt.minFreq      = 10e12;       % Hz; below: scattering-boundary pseudo-modes
opt.llTol        = 0;           % strict f < c/(2a), as Python
opt.airYFactor   = 1.5;         % air: y in [0, airYFactor*beam_width]
opt.airZFactor   = 2.5;         % air: z in [0, airZFactor*th]
opt.hmaxBeam     = 129.2e-9;    % m, mesh of comsol/omc_unitcell.mph
opt.hminBeam     = 3.875e-9;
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
O = opticalGapAtX([], a, opt);
O.G_o = NaN;  O.f_o_c = NaN;
O.status       = 'failed';
O.freqsComplex = [];
O.shift        = NaN;
O.ndofs        = NaN;
O.tSolve       = NaN;
O.message      = msg;
end

%% ========================================================================
function [fC, ndofs] = buildAndSolve(P, opt, shift)
%BUILDANDSOLVE  Geometry, materials, physics, mesh, one eigenvalue solve.
import com.comsol.model.*
import com.comsol.model.util.*

tag   = char(ModelUtil.uniquetag('optx'));
model = ModelUtil.create(tag);
tidy  = onCleanup(@() removeModel(tag));

%% parameters
model.param.set('a',          sprintf('%.12g[m]', P.a));
model.param.set('hx',         sprintf('%.12g[m]', P.hx));           % FULL diameter
model.param.set('hy',         sprintf('%.12g[m]', P.hy));           % FULL diameter
model.param.set('th',         sprintf('%.12g[m]', P.th));
model.param.set('beam_width', sprintf('%.12g[m]', P.beam_width));
model.param.set('yAir',       sprintf('%.12g[m]', opt.airYFactor*P.beam_width));
model.param.set('zAir',       sprintf('%.12g[m]', opt.airZFactor*P.th));
model.param.set('sel_w',      sprintf('%.12g[m]', 10e-9));
model.param.set('kx',         'pi/a');                              % X point

%% geometry: quarter cell, y >= 0 and z >= 0
model.modelNode.create('comp1');
g = model.geom.create('geom1', 3);

beam = g.feature.create('beam', 'Block');
beam.set('size', {'a' 'beam_width/2' 'th/2'});
beam.set('pos',  {'-a/2' '0' '0'});
hole = g.feature.create('hole', 'ECone');           % rat = 1: elliptic cylinder
hole.set('pos', {'0' '0' '0'});                     % (as buildHoleUnitCell.m:64-69)
hole.set('axis', [0 0]);
hole.set('semiaxes', {'hx/2' 'hy/2'});
hole.set('h', 'th/2');
hole.set('rat', '1');
dif = g.feature.create('dif1', 'Difference');
dif.selection('input').set({'beam'});
dif.selection('input2').set({'hole'});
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
% the diamond domain: everything inside the bounding box of the beam
bd = g.feature.create('beamDom', 'BoxSelection');
bd.set('entitydim', 3);
bd.set('xmin', '-a/2-sel_w').set('xmax', 'a/2+sel_w');
bd.set('ymin', '-sel_w').set('ymax', 'beam_width/2+sel_w');
bd.set('zmin', '-sel_w').set('zmax', 'th/2+sel_w');
bd.set('condition', 'inside');
g.run;

need = {'geom1_xL', 2; 'geom1_xR', 2; 'geom1_y0Sel', 2; 'geom1_z0Sel', 2; ...
        'geom1_yOut', 2; 'geom1_zOut', 2; 'geom1_beamDom', 3};
for k = 1:size(need, 1)
    if selCount(model, need{k, 1}, need{k, 2}) == 0
        error('solveOpticalX_hole:emptySelection', ...
            'Selection ''%s'' is empty; the geometry is not what the builder expects.', ...
            need{k, 1});
    end
end
nDom = g.getNDomains();
if nDom < 2
    error('solveOpticalX_hole:noAirDomain', ...
        'Expected a diamond and an air domain, found %d domain(s).', nDom);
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
model.param.set('hminBeam', sprintf('%.12g[m]', opt.hminBeam));
model.param.set('hmaxAir',  sprintf('%.12g[m]', opt.hmaxAir));
mesh = model.mesh.create('mesh', 'geom1');
buildMesh(mesh, opt, opt.copyMesh);
try
    mesh.run;
catch ME
    if ~opt.copyMesh
        rethrow(ME);
    end
    warning('solveOpticalX_hole:copyMeshFailed', ...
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
        warning('solveOpticalX_hole:saveFailed', 'Could not save %s: %s', ...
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
        error('solveOpticalX_hole:serverLost', ...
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
