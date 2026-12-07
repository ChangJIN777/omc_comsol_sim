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
%   NO CAVITY  (P.dev.hasCavity = false, P.cav = []): same build without holes
%   and without a cavity block; mechanics only, P.solveOpt = 1 is an error.
%   With P.lay.centerLen = 0 the two shields are ONE block / one domain.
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
    if symX, need = '+-1'; else, need = '0'; end
    error('holeRib2:xSym', 'P.symX = %d needs mevenx/oevenx = %s.', symX, need);
end
if useMech && useOpt && (abs(P.mevenz) > 0) ~= (abs(P.oevenz) > 0)
    error('holeRib2:evenzMismatch', ...
        'One z cut serves both physics: P.mevenz and P.oevenz must both be 0 or both +-1.');
end
symZOn = (useMech && abs(P.mevenz) > 0) || (~useMech && useOpt && abs(P.oevenz) > 0);
if usePML && ~(isfield(P,'PMLLen') && P.PMLLen > 0)
    error('holeRib2:noPMLLen', 'P.solveMechPML = 1 needs P.PMLLen > 0.');
end
if useOpt && ~any([D.blocks.isCavity])
    error('holeRib2:noCavityOptics', ...
        'The device has no cavity (P.cav = []): set P.solveOpt = 0 (and P.calcG = 0).');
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
