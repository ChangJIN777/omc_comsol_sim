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
%   CAVITY-SHIELD SPACING  P.lay.cavBufL / P.lay.cavBufR [m]: the cavity block
%   ends this far beyond the CENTRE of the outermost hole on that side (left =
%   the first waveguide-coupler hole, right = the last mirror hole). Absent or
%   [] = P.cav.a, the notebook's cavity_buffer. The rib2 cells (or the width
%   transition, when P.cav.w ~= beamW) start right there, so the solid gap
%   from the hole EDGE is cavBuf - hx/2 of that hole; it must be at least
%   P.minFeature. Generator with a cavity only (ignored for P.cav = [] and
%   for P.geomJSON).
%
%   NO CAVITY  P.cav = [] (generator), or a JSON without cavity_beam segment and
%   without holes: shield-only device [stripL] [rib2L] [centre] [rib2R] [stripR].
%   The centre is a plain beam of length P.lay.centerLen (0 = the shields butt
%   and form ONE shield block) and width P.lay.centerW; x = 0 is its midpoint.
%   One of P.rib2L / P.rib2R may be [] as well; all three empty is an error.
%   Mechanics only: P.solveOpt = 1 or P.calcG = 1 is an error. Then
%   P.dev.hasCavity = false, no block has .isCavity, P.dev.holes is 0-by-3,
%   P.holeatctr = 0, the legacy hole tables are empty, P.w = P.dev.wCav = the
%   outline width at x = 0 and P.a (if absent) = the largest rib2 cell length.
%
%   OUTPUT  P.dev (SI, model frame):
%     .blocks(b)  .x .hw  breakpoints / HALF widths of the outline, .isShield,
%                 .isCavity.  Blocks: [stripL] [rib2L] [cavity] [rib2R] [stripR]
%     .holes [x hx hy] (FULL axes), .holeLat, .cells [x a hx hy wL wR side],
%     .notch [x yEdge hx hy] (SEMI), .seg, .xL .xR .wL .wR .wMax .wCav .symX,
%     .hasCavity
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
P.w = D.wCav;
P.beamLenHalf = D.xR;
P.beamLen     = D.xR - D.xL;
P.dev    = D;
P.devRaw = R;

if ~D.hasCavity
    % shield-only device: no centre hole, no hole tables, mechanics only
    if (isfield(P,'solveOpt') && P.solveOpt) || (isfield(P,'calcG') && P.calcG)
        error('holeRib2:noCavityOptics', ...
            ['The device has no optomechanical cavity (P.cav = []): there is no ' ...
             'optical mode and no g_OM. Set P.solveOpt = 0 and P.calcG = 0 ' ...
             '(and P.plotOpt = 0).']);
    end
    P.holeatctr = 0;
    if ~isfield(P,'a'), P.a = max(D.cells(:,2)); end   % full (mirror) rib2 cell length
    P.hx_hole = zeros(0,1);  P.hy_hole = zeros(0,1);  P.a_hole = zeros(0,1);
    P.w_hole  = P.w;
    P.geomHalf = zeros(0,6);  P.geom = zeros(0,6);
    return
end

h = [D.holes(:,1) D.holeLat D.holes(:,2:3)];        % [x a hx hy]
[xMin, ic] = min(abs(h(:,1)));
if xMin > 1e-9
    error('holeRib2:noCentreHole', 'No hole at x = 0 (nearest is %g nm away).', xMin*1e9);
end
hR = h(ic:end,:);
P.holeatctr = 1;
if ~isfield(P,'a'), P.a = median(h(:,2)); end
P.hx_hole = hR(:,3);  P.hy_hole = hR(:,4);
P.a_hole  = [NaN; diff(hR(:,1))];
P.w_hole  = P.w*ones(size(hR,1),1);
P.geomHalf = [hR(:,3) hR(:,4) hR(:,1) zeros(size(hR,1),1) P.w_hole P.a_hole];
P.geom     = [h(:,3) h(:,4) h(:,1) zeros(size(h,1),1) P.w*ones(size(h,1),1) [NaN; diff(h(:,1))]];  % col 6 = centre spacing, as geomHalf/a_hole
end

% -------------------------------------------------------------------------
function R = genRaw(P)
%GENRAW  Port of holey_cavity.generate_cavity_and_check + the device layout.
% Frame: true centre hole at x = 0. Defect: q_i = q*(1-(1-p_q)*f(i/TN)),
% f = 2u^3-3u^2+1 (LINEAR in the end prefactor, not CreateNanobeamGeom's power law).
if isempty(P.cav), R = genRawNoCav(P); return, end   % shield-only device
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
bufL  = cavBuffer(P, 'cavBufL', c.a, hx(1));          % default cavity_buffer = a
bufR  = cavBuffer(P, 'cavBufR', c.a, hx(end));
seg   = [x(1)-bufL, x(end)+bufR, c.w, c.w, 4];
cells = zeros(0,7);
[seg, cells] = attach(seg, cells, P.rib2R, +1, c.w, P.lay.stripR, P.lay.outerWR, P.lay.transLen);
[seg, cells] = attach(seg, cells, P.rib2L, -1, c.w, P.lay.stripL, P.lay.outerWL, P.lay.transLen);
R.seg = seg;  R.cells = cells;  R.raw = [];
end

function b = cavBuffer(P, name, def, hxEnd)
%CAVBUFFER  P.lay.(name) if set, else def; >= half the end hole + P.minFeature.
b = def;
if ~isfield(P.lay, name) || isempty(P.lay.(name)), return, end
b = P.lay.(name);
validateattributes(b, {'numeric'}, {'scalar','real','finite','positive'}, ...
    mfilename, ['P.lay.', name]);
gap = b - hxEnd/2;
if gap < P.minFeature - 1e-12
    error('holeRib2:cavBufTooShort', ...
        ['P.lay.%s = %g nm leaves %g nm of solid beam beyond the outermost hole ' ...
         '(half-axis %g nm); P.minFeature = %g nm.'], ...
        name, b*1e9, gap*1e9, hxEnd/2*1e9, P.minFeature*1e9);
end
end

function R = genRawNoCav(P)
%GENRAWNOCAV  Shield-only device (P.cav = []): [stripL] [rib2L] [centre] [rib2R] [stripR].
% The cavity block is replaced by a plain beam (kind 1) of length
% P.lay.centerLen (0 = no segment, the two shields butt) and width
% P.lay.centerW ([] = beamW of the first present section, left first).
% Frame: x = 0 at the midpoint of that segment. No holes.
L = P.lay;
if isempty(P.rib2L) && isempty(P.rib2R)
    error('holeRib2:noSections', ...
        'P.cav, P.rib2L and P.rib2R are all empty: there is no device to build.');
end
validateattributes(L.centerLen, {'numeric'}, ...
    {'scalar','real','finite','nonnegative'}, mfilename, 'P.lay.centerLen');
wc = L.centerW;
if isempty(wc)
    if ~isempty(P.rib2L), wc = P.rib2L.beamW; else, wc = P.rib2R.beamW; end
end
validateattributes(wc, {'numeric'}, ...
    {'scalar','real','finite','positive'}, mfilename, 'P.lay.centerW');
oWL = L.outerWL;                 % attach's left default is the CAVITY width
if isempty(oWL) && ~isempty(P.rib2L), oWL = P.rib2L.beamW; end
R.holes = zeros(0,4);
R.xCtr  = 0;
R.th    = NaN;
seg = zeros(0,5);
if L.centerLen > 0
    seg = [-L.centerLen/2, L.centerLen/2, wc, wc, 1];
end
cells = zeros(0,7);
[seg, cells] = attach(seg, cells, P.rib2R, +1, wc, L.stripR, L.outerWR, L.transLen);
[seg, cells] = attach(seg, cells, P.rib2L, -1, wc, L.stripL, oWL, L.transLen);
R.seg = seg;  R.cells = cells;  R.raw = [];
end

function [seg, cells] = attach(seg, cells, S, s, wc, stripLen, outerW, tl)
%ATTACH  transition - rib2 cells - (transition) - strip on side s (+1 right, -1 left).
% add rows are [xi0 xi1 w0 w1 kind] in the OUTWARD coordinate xi from the cavity end.
if isempty(seg), xe = 0;         % no cavity and no centre segment: start at x = 0
elseif s > 0, xe = max(seg(:,2)); else, xe = min(seg(:,1)); end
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
if isempty(seg)
    error('holeRib2:noSections', 'The device has no beam segment.');
end
hasCav = any(seg(:,5) == 4);
if ~hasCav && ~isempty(holes)
    error('holeRib2:noCavity', 'Holes but no cavity_beam segment.');
end
if hasCav && isempty(holes)
    error('holeRib2:noCentreHole', 'A cavity_beam segment but no holes.');
end
if any(abs(cells(:,5) - cells(:,6)) > tol)
    error('holeRib2:slopedWall', ...
        ['A rib2 cell has wL ~= wR (notebook width_transition = ''cells''). The notch ' ...
         'is then a sheared ellipse; only flat-walled cells are supported.']);
end
D.hasCavity = hasCav;
if hasCav
    D.wCav = max(seg(seg(:,5) == 4, 3));
else                                         % outline width at x = 0 (clamped to the device)
    xb = [seg(1,1); seg(:,2)];  wb = [seg(1,3); seg(:,4)];
    D.wCav = interp1(xb, wb, min(max(0, xb(1)), xb(end)));
end

if symX
    seg = seg(seg(:,2) > tol, :);
    k = seg(:,1) < 0;
    seg(k,3) = seg(k,3) + (seg(k,4) - seg(k,3)).*(0 - seg(k,1))./(seg(k,2) - seg(k,1));
    seg(k,1) = 0;
    holes = holes(holes(:,1) > -1e-9, :);
    cells = cells(cells(:,1) > 0, :);
end
if isempty(seg) || (~hasCav && isempty(cells))
    error('holeRib2:noSections', ...
        'No cavity and no rib2 cell in the model (P.symX = 1 keeps x >= 0 only).');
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
if ~D.hasCavity, return, end                 % shield-only: no holes to check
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
