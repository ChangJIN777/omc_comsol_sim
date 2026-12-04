function [model,P] = buildRib2UnitCell(model,P)
%BUILDRIB2UNITCELL  'rib2' unit cell: beam with an elliptical notch in each wall.
%
%   [model,P] = buildRib2UnitCell(model,P)
%
%   The unit-cell builder for celltype 'rib2', the MATLAB LiveLink port of
%   python-scripts/comsol/omc_mechanical_livelink_rib2.m (Python celltype
%   'rib2'). Callers: runBands and runBands_noSym. Mechanics only.
%
%   GEOMETRY (frame of buildRibUnitCell_LN: x beam axis, y width, z thickness)
%     beam    x in [-a/2, a/2], |y| <= beamW/2, z in [-th/2, th/2]
%     notches elliptic cylinders along z, semi-axes notchHx (x) and
%             notchHy (y), centred at (x, y) = (0, +beamW/2) and (0, -beamW/2),
%             subtracted from the beam. Only the half inside the beam matters.
%   The notch is centred in the cell, so the Floquet faces x = +-a/2 cut only
%   solid beam (validateRib2Params guarantees 2*notchHx < a).
%   The cross-section is drawn in a work plane and extruded along z, which
%   gives the same solid as the Python template's blk1 - mov1(sca1(cyl1))
%   (mirrored to y < 0) without the 3D Scale / Move chain.
%
%   Frame mapping from the Python template (x_py, y_py, z_py) to here:
%   x = z_py (beam), y = y_py (width), z = x_py (thickness). The Python y = 0
%   Symmetry / Antisymmetry face is the y = 0 face here as well.
%
%   P FIELDS  see rib2DefaultParams (defaults filled here)
%     P.a, P.beamW, P.th, P.notchHx, P.notchHy, P.minFeature, P.rxtal, ...
%     P.mbeveny ~= 0   only y >= 0 is built; the y = 0 face goes to 'yboundaries'
%     P.mbevenz ~= 0   only z >= 0 is built; the z = 0 face is 'ZsymSel'
%     Missing P.mbeveny / P.mbevenz are treated as 0.
%
%   PROVIDED TO THE CALLER
%     geom1_xboundaries_bnd   x = +-a/2 faces (Floquet pair)
%     geom1_yboundaries_bnd   y = 0 face                     (P.mbeveny ~= 0)
%     geom1_ZsymSel           z = 0 face                     (P.mbevenz ~= 0)
%     geom1_beamDomSel        the beam domain
%     P.domSel.beam, P.bndSel.Zsym (P.mbevenz ~= 0)
%     P.xEnd1, P.xEnd2, P.yEnd1 (P.mbeveny ~= 0), P.zEnd   bndindex lookups
%     P.rib2Derived.coreWidth / toothWidth / notchOpening  [m], for records
%   No P.yEnd2 is returned on purpose: the tooth tips at y = +beamW/2 are a
%   free surface, and runBands' fixed_bc fallback must not clamp them
%   (validateRib2Params rejects P.fixed_bc ~= 0 anyway).

P = rib2DefaultParams(P);
validateRib2Params(P);

a  = P.a;   th = P.th;   W = P.beamW;   hx = P.notchHx;   hy = P.notchHy;

mbeveny = 0;  mbevenz = 0;
if isfield(P,'mbeveny'), mbeveny = P.mbeveny; end
if isfield(P,'mbevenz'), mbevenz = P.mbevenz; end
symY = mbeveny ~= 0;
symZ = mbevenz ~= 0;
selDelta = 10e-9;

% Extent actually built.
if symY, yMin = 0; else, yMin = -W/2; end
if symZ, zMin = 0; else, zMin = -th/2; end
zLen = th/2 - zMin;

P.rib2Derived.coreWidth    = W - 2*hy;
P.rib2Derived.toothWidth   = a - 2*hx;
P.rib2Derived.notchOpening = 2*hx;

%% Component and geometry. The runners hard-code 'comp1' / 'geom1'.
ucellcomp = model.modelNode.create('comp1');
ucellcomp.label('Unit cell FEM simulation');
ucellname = 'geom1';
ucellgeom = model.geom.create(ucellname, 3);
ucellgeom.label('Rib2 (elliptical edge-notch) unit cell');

%% Beam solid: cross-section in the plane z = zMin, extruded by zLen
ucellWP = ucellgeom.feature.create('wp1', 'WorkPlane');
ucellWP.set('planetype', 'quick').set('quickplane', 'xy').set('quickz', zMin);
wpGeom = ucellWP.geom;

beamRect = wpGeom.feature.create('r1', 'Rectangle');
beamRect.set('base', 'corner');
beamRect.set('pos', [-a/2 yMin]).set('size', [a W/2-yMin]);

notchTop = wpGeom.feature.create('e1', 'Ellipse');
notchTop.set('base', 'center');
notchTop.set('pos', [0 W/2]).set('semiaxes', [hx hy]);
notchTags = {'e1'};
if ~symY
    notchBot = wpGeom.feature.create('e2', 'Ellipse');
    notchBot.set('base', 'center');
    notchBot.set('pos', [0 -W/2]).set('semiaxes', [hx hy]);
    notchTags{end+1} = 'e2';
end

notchDif = wpGeom.feature.create('dif1', 'Difference');
notchDif.selection('input').set({'r1'});
notchDif.selection('input2').set(notchTags);

ext = ucellgeom.feature.create('ext1', 'Extrude');
ext.set('distance', zLen);
ext.selection('input').set({'wp1'});

%% z = 0 face (half-z build). allvertices excludes the notch walls, which
% also have vertices at z = th/2.
if symZ
    ZsymSel = ucellgeom.create('ZsymSel', 'BoxSelection');
    ZsymSel.set('xmin', -a/2-selDelta).set('xmax', a/2+selDelta);
    ZsymSel.set('ymin', yMin-selDelta).set('ymax', W/2+selDelta);
    ZsymSel.set('zmin', -selDelta).set('zmax', selDelta);
    ZsymSel.set('entitydim', 2).set('condition', 'allvertices');
end

%% Domain selection
beamDomSel = ucellgeom.create('beamDomSel', 'BoxSelection');
beamDomSel.set('xmin', -a/2-selDelta).set('xmax', a/2+selDelta);
beamDomSel.set('ymin', -W/2-selDelta).set('ymax', W/2+selDelta);
beamDomSel.set('zmin', -th/2-selDelta).set('zmax', th/2+selDelta);
beamDomSel.set('entitydim', 3).set('condition', 'inside');

%% Named boundary selections consumed by the runners
% Cumulative selections are created before the boxes that contribute to them.
ucellgeom.selection.create('xboundaries', 'CumulativeSelection');
ucellgeom.selection('xboundaries').label('Cumulative Selection x boundaries');
addFaceBox(ucellgeom, 'x_boundary_boxsel_l', 'x', -a/2, selDelta, 'xboundaries');
addFaceBox(ucellgeom, 'x_boundary_boxsel_r', 'x',  a/2, selDelta, 'xboundaries');
if symY
    ucellgeom.selection.create('yboundaries', 'CumulativeSelection');
    ucellgeom.selection('yboundaries').label('Cumulative Selection y boundaries');
    addFaceBox(ucellgeom, 'y_boundary_symmetry', 'y', 0, selDelta, 'yboundaries');
end

%% Finalize. run, NOT runAll: runAll leaves the geometry unfinalized and every
% selection / bndindex lookup below would come back empty.
ucellgeom.run;

if symZ
    P.bndSel.Zsym = resolveSel(model, [ucellname,'_ZsymSel'], 2);
end
P.domSel.beam = resolveSel(model, [ucellname,'_beamDomSel'], 3);
P.xEnd1 = bndindex(ucellgeom, [-a/2 0 0], [1 0 0]);
P.xEnd2 = bndindex(ucellgeom, [ a/2 0 0], [1 0 0]);
if symY
    P.yEnd1 = bndindex(ucellgeom, [0 0 0], [0 1 0]);
end
% bndindex uses p0 only to fix the plane: the bottom face is z = zMin.
P.zEnd = bndindex(ucellgeom, [0 0 zMin], [0 0 1]);

warnIfEmpty(model, [ucellname,'_xboundaries_bnd'], 2);
if symY, warnIfEmpty(model, [ucellname,'_yboundaries_bnd'], 2); end
if symZ, warnIfEmpty(model, [ucellname,'_ZsymSel'], 2); end
if isempty(P.domSel.beam)
    warning('rib2:emptyDomSel', 'geom1_beamDomSel resolved to no domains.');
end
% The runners draw the geometry themselves when P.plotgeom is set.
end

% -------------------------------------------------------------------------

function addFaceBox(geom, tag, axisName, pos, selDelta, contributeTo)
%ADDFACEBOX  'inside' BoxSelection of the faces lying in one axis-normal plane.
box = geom.feature.create(tag, 'BoxSelection');
box.set('entitydim', 2);
box.set([axisName,'min'], pos-selDelta/2).set([axisName,'max'], pos+selDelta/2);
box.set('inputent', 'all');
box.set('condition', 'inside');
box.set('contributeto', contributeTo);
end

% -------------------------------------------------------------------------

function inds = resolveSel(model, tag, dim)
%RESOLVESEL  Entity indices of a geometry selection, as a row vector.
% Same two-accessor fallback as buildRibUnitCell_LN. Returns [] rather than
% throwing. Only meaningful after geom.run.
try
    inds = double(model.selection(tag).entities(dim));
catch
    try
        inds = double(model.selection(tag).inputEntities());
    catch
        inds = [];
    end
end
inds = inds(:)';
end

% -------------------------------------------------------------------------

function warnIfEmpty(model, tag, dim)
%WARNIFEMPTY  Warn when a selection a solver will hang a BC on is empty.
if isempty(resolveSel(model, tag, dim))
    warning('rib2:selectionEmpty', ...
        ['%s resolved to no entities. A periodic or symmetry condition ' ...
         'using it would be applied to nothing.'], tag);
end
end
