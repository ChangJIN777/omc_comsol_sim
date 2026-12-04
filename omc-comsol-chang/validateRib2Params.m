function validateRib2Params(P)
%VALIDATERIB2PARAMS  Reject impossible or unfabricable 'rib2' geometry.
%
%   validateRib2Params(P)
%
%   P must already carry the defaults (rib2DefaultParams). Called by
%   buildRib2UnitCell before any COMSOL feature is created. Every rule is a
%   hard error: each one either gives a disconnected / self-touching solid,
%   silently builds the wrong thing, or (minFeature) breaks the project
%   rule that sub-limit cells are rejected before a solver is launched.
%
%   CONDITION                                         ERROR ID
%   a, th, beamW, notchHx, notchHy not a positive     MATLAB:validateRib2Params:*
%     finite real scalar; minFeature negative
%   notchHy >= beamW/2 (the two notches meet at y=0)  rib2:notchSeversBeam
%   2*notchHx >= a (notch reaches x = +-a/2, merges   rib2:notchesMerge
%     with the next cell's notch)
%   core beamW-2*notchHy, tooth a-2*notchHx, notch    rib2:belowMinFeature
%     opening 2*notchHx or th below P.minFeature
%   mbeveny ~= 0 with anisoMat = 1 and rxtal not a    rib2:rxtalBreaksMirror
%     multiple of 45 deg (y = 0 is then not a mirror
%     plane of the crystal, the symmetry BC is wrong)
%   run_optical = 1 (rib2 has no air / optical model) rib2:noOptical
%   fixed_bc ~= 0 (a free-standing beam; clamping     rib2:noFixedBC
%     a side face is not a unit-cell condition)
%
%   The minFeature rules mirror python-scripts/src/geometry.py
%   _rib2_fab_rules (FAB_MIN_CORE, FAB_MIN_TOOTH, FAB_MIN_NOTCH_GAP,
%   FAB_MIN_THICKNESS); a value equal to the limit passes, as in Python.
%   Unlike Python, a 1 pm tolerance is allowed, so a cell sitting exactly on
%   the limit (e.g. beamW = 700 nm, notchHy = 330 nm) is not rejected by
%   floating-point round-off.

posScalars = {'a','th','beamW','notchHx','notchHy'};
for k = 1:numel(posScalars)
    validateattributes(P.(posScalars{k}), {'numeric'}, ...
        {'scalar','real','finite','positive'}, mfilename, ['P.',posScalars{k}]);
end
validateattributes(P.minFeature, {'numeric'}, ...
    {'scalar','real','finite','nonnegative'}, mfilename, 'P.minFeature');

% Topology: the build (and the selections) assume the notches neither meet
% at y = 0 nor reach the periodic faces x = +-a/2.
if P.notchHy >= P.beamW/2
    error('rib2:notchSeversBeam', ...
        ['Notch depth P.notchHy = %g nm must be smaller than half the beam ' ...
         'width P.beamW/2 = %g nm, or the two notches cut the beam in two.'], ...
        P.notchHy*1e9, P.beamW/2*1e9);
end
if 2*P.notchHx >= P.a
    error('rib2:notchesMerge', ...
        ['Notch opening 2*P.notchHx = %g nm must be smaller than the period ' ...
         'P.a = %g nm, or the notch reaches x = +-a/2 and merges with the ' ...
         'next cell''s notch.'], 2*P.notchHx*1e9, P.a*1e9);
end

% Fabrication floor (bounds.yaml rib2.fabrication: min_feature, min_gap,
% min_thickness, all 40 nm).
if P.minFeature > 0
    feat = {
        'solid core P.beamW - 2*P.notchHy', P.beamW - 2*P.notchHy
        'tooth P.a - 2*P.notchHx',          P.a - 2*P.notchHx
        'notch opening 2*P.notchHx',        2*P.notchHx
        'thickness P.th',                   P.th
        };
    fabTol = 1e-12;     % 1 pm: absorbs round-off in e.g. 700e-9 - 2*330e-9
    for k = 1:size(feat,1)
        if feat{k,2} < P.minFeature - fabTol
            error('rib2:belowMinFeature', ...
                ['%s = %g nm is below P.minFeature = %g nm. Set ' ...
                 'P.minFeature = 0 to disable this check.'], ...
                feat{k,1}, feat{k,2}*1e9, P.minFeature*1e9);
        end
    end
end

% A y = 0 symmetry plane needs the crystal to be mirror-symmetric about it.
% For a cubic crystal rotated about z that holds only for multiples of 45.
eveny = 0;
if isfield(P,'mbeveny'), eveny = P.mbeveny; end
if eveny ~= 0 && isfield(P,'anisoMat') && P.anisoMat
    validateattributes(P.rxtal, {'numeric'}, {'scalar','real','finite'}, ...
        mfilename, 'P.rxtal');
    if abs(mod(P.rxtal, 45)) > 1e-9 && abs(mod(P.rxtal, 45) - 45) > 1e-9
        error('rib2:rxtalBreaksMirror', ...
            ['P.rxtal = %g deg is not a multiple of 45, so y = 0 is not a ' ...
             'mirror plane of the crystal and the half-y model (P.mbeveny = ' ...
             '%g) would impose a wrong symmetry. Use P.mbeveny = 0 ' ...
             '(solveBands_noSym) or a multiple of 45.'], P.rxtal, eveny);
    end
end

if isfield(P,'run_optical') && P.run_optical
    error('rib2:noOptical', ...
        ['celltype ''rib2'' is mechanics only (no air domain, no optical ' ...
         'runner branch). Set P.run_optical = 0.']);
end
if isfield(P,'fixed_bc') && P.fixed_bc
    error('rib2:noFixedBC', ...
        ['P.fixed_bc = %g: the rib2 unit cell is a free-standing beam and ' ...
         'has no face to clamp. Set P.fixed_bc = 0.'], P.fixed_bc);
end
end
