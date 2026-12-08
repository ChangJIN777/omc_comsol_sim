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
%            [] = NO cavity: shield-only device [stripL] [rib2L] [centre] [rib2R]
%            [stripR], mechanics only (see P.lay.centerLen below).
%
%   DESIGN VALUES, NOT MASK VALUES. The notebook's parameter cell carries mask
%   biases for fabrication: cavity beam_width = 0.750 + 0.12 um and hole
%   hx, hy = 0.196, 0.578 um x 0.74. These biases are intentionally NOT
%   applied here: P.cav.w = 750 nm, hx = 196 nm, hy = 578 nm. With the cavity
%   beam as wide as the rib2 cells (750 nm) the generator adds no width
%   transitions, so the cavity beam joins the rib2 cells directly after the
%   cavity buffer. The rib2 cell is unbiased in the notebook and is used as is.
%   P.rib2R / P.rib2L   a beamW notchHx notchHy (SEMI) nMirror nTaper bidirectional
%            taperToward ('cavity'|'outside', one-directional only) notchTaperPrefac
%            hxTaperPrefac latTaperPrefac.   [] = no section on that side.
%   P.lay    transLen stripL stripR outerWL outerWR ([] = cavity width on the
%            left, rib2 width on the right, as the notebook)
%            cavBufL, cavBufR (NOT added by default; set them to use them):
%                          cavity block end beyond the CENTRE of the outermost
%                          hole on that side = spacing to the shield [m].
%                          Absent or [] = P.cav.a (the notebook's buffer).
%                          See createHoleRib2Geom.
%            Only with P.cav = [] (the fields are not added otherwise):
%            centerLen 0   length of the plain beam that replaces the cavity
%                          block; 0 = the two shields butt. x = 0 is its midpoint.
%            centerW   []  its width; [] = beamW of the first present rib2
%                          section (left first). outerWL = [] is then the rib2L
%                          width (centre width without a left section).

if nargin < 1 || isempty(P), P = struct(); end
top = {'celltype','holeRib2'; 'xsect','rect'; 'geomJSON',''; 'symX',0; ...
       'optRegion','full'; 'minFeature',40e-9};
for k = 1:size(top,1)
    if ~isfield(P, top{k,1}), P.(top{k,1}) = top{k,2}; end
end
if ~isempty(P.geomJSON), return, end

cav = struct('a',529e-9, 'hx',196e-9, 'hy',578e-9, 'w',750e-9, ...   % design values (see above)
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
if isempty(P.cav)
    % shield-only device. Added ONLY here, so that P.lay (and with it the
    % CreateFileBase hash) of a device with a cavity is unchanged.
    P = fillSub(P, 'lay', struct('centerLen',0, 'centerW',[]));
end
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
