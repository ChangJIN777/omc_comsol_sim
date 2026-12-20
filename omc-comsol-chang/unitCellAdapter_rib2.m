function A = unitCellAdapter_rib2()
%UNITCELLADAPTER_RIB2  'rib2' celltype adapter for bayesoptUnitCell.
%
%   A = unitCellAdapter_rib2();  cfg = A.defaultCfg();
%   [ok, margin] = A.fabOKmetres(a, beamW, notchHx, notchHy, th, cfg)   % metres in
%
%   The rib2 cell (buildRib2UnitCell.m) is the phononic SHIELD of the device
%   [strip][rib2][cavity][rib2][strip]: a beam of full width beamW and
%   thickness th, period a, with one half-elliptical notch per period in each
%   side wall. notchHx (along the beam) and notchHy (notch depth) are
%   SEMI-axes, as in buildRib2UnitCell and in the Python rib2 hx, hy.
%
%   The study of python-scripts/docs/proposal_rib2_optimization.md, with ONE
%   difference: the shield must not have an optical gap at the resonance. It
%   has to pass the light, so the optical term rewards transparency:
%     optical     one eigenvalue solve at X (solveOpticalX_rib2); the telecom
%                 window must lie in band 1, with a low reflection estimate R
%                 and a clearance m below the band edge (opticalTransparencyAtX)
%     mechanical  the COMPLETE gap of the y-even and y-odd sectors (solveBands
%                 with TwoSymPlanes = 0, zSymCondition = 0, solveasym = 1: half
%                 model in y, full thickness), found by band continuity
%                 (completeGap)
%     fitness     rib2ScoreGP(R, m, G_m, f_m_c, cfg.score)
%
%   bayesoptUnitCell reaches the last three through the optional adapter hooks
%   A.opticalAnalysis, A.score, A.scoreDefaults and A.opticalLog.
%
%   See also BAYESOPT_RIB2, BAYESOPTUNITCELL, SOLVEOPTICALX_RIB2,
%   OPTICALTRANSPARENCYATX, COMPLETEGAP, RIB2SCOREGP, VALIDATERIB2PARAMS.
A.name     = 'rib2';
A.varNames = {'a', 'beamW', 'notchHx', 'notchHy', 'th'};
A.show = struct( ...
    'a',       struct('scale', 1e9, 'label', 'a_nm',       'unit', 'nm'), ...
    'beamW',   struct('scale', 1e9, 'label', 'beamW_nm',   'unit', 'nm'), ...
    'notchHx', struct('scale', 1e9, 'label', 'notchHx_nm', 'unit', 'nm'), ...
    'notchHy', struct('scale', 1e9, 'label', 'notchHy_nm', 'unit', 'nm'), ...
    'th',      struct('scale', 1e9, 'label', 'th_nm',      'unit', 'nm'));
A.defaultCfg  = @rib2DefaultCfg;
A.prepareCfg  = @rib2PrepareCfg;
A.derive      = @(D, cfg) D;                    % no dependent quantities
A.fabOK       = @rib2FabOKD;
A.fabOKmetres = @rib2FabOK;
A.buildP      = @rib2BuildP;
A.surrogate   = @rib2Surrogate;
A.solveOptical     = @(P, cfg) solveOpticalX_rib2(P, cfg.optX);
A.surrogateOptical = @rib2SurrogateOptical;
% Optional hooks of bayesoptUnitCell (transparency instead of an optical gap).
A.opticalAnalysis  = @(freqs, P, cfg) opticalTransparencyAtX(freqs, P.a, cfg.optX);
A.score            = @rib2Score;
A.scoreDefaults    = @() rib2ScoreGP('defaults');
A.opticalLog = struct( ...
    'header',  sprintf(['\tf1_Hz\tf2_Hz\tf_t_Hz\tx\tR\tm\to_term\tf_LL_Hz\tlambda1_nm', ...
                        '\toptStatus\toptCertified\tmechCeil_Hz\tmechClipped']), ...
    'row',     @rib2LogRow, ...
    'console', @rib2Console);
end

%% ========================================================================
function cfg = rib2DefaultCfg()
cfg = bayesoptUnitCell('defaults');
nm  = 1e-9;

% Search box: python-scripts/configs/bounds.yaml rib2.variables (:110-121),
% integer nm. th is FIXED at 330 nm (user decision 2026-12-19; the thickness of
% the holeRib2 device, nanobeam/test_nanobeamHoleRib2FEM.m). The th bounds are
% only used if th is searched and have no source. TODO(confirm) before that.
cfg.vars.a       = struct('search', true,  'bounds', [300  750], 'fixed', 500e-9, 'step', nm);
cfg.vars.beamW   = struct('search', true,  'bounds', [500 1500], 'fixed', 750e-9, 'step', nm);
cfg.vars.notchHx = struct('search', true,  'bounds', [ 40  300], 'fixed', 106e-9, 'step', nm);
cfg.vars.notchHy = struct('search', true,  'bounds', [ 50  500], 'fixed', 247.5e-9, 'step', nm);
cfg.vars.th      = struct('search', false, 'bounds', [200  400], 'fixed', 330e-9, 'step', nm);

% Fabrication. minFeature: bounds.yaml rib2.fabrication (40 nm on the core
% beamW - 2*notchHy, the tooth a - 2*notchHx, the opening 2*notchHx and th),
% exactly the rule of validateRib2Params. minTipRadius: NOT a Python default
% (min_tip_radius: null there); a floor on the notch-bottom radius
% notchHx^2/notchHy so the mesh can resolve it. 0 = off.
cfg.minFeature   = 40e-9;
cfg.minTipRadius = 10e-9;

cfg.rxtal = 0;                % beam along <100> (Python rxt = 0); multiples of 45 only

% Mechanical solve. The eigenvalue SHIFT must be at (or near) 0 so each sector
% returns its LOWEST nbands modes: completeGap needs absolute band indices.
cfg.mechShift  = 0;           % Hz -> P.freq (test_rib2_unitCell.m:61 uses 0 too)
cfg.kpts       = 8;           % Gamma-X: kpts + 1 = 9 k-points (Python n_k = 9)
cfg.nbands     = 16;          % per sector. Python: 12 AROUND 8 GHz; from 0 Hz more
                              % are needed to reach the top of the gap window
cfg.meshSize   = 4;           % test_rib2_unitCell.m:62
cfg.max_dof    = 3e6;
cfg.targetFreq = 8e9;         % Hz: only a label (console, a gapless row's midGap)
                              % and the centre of the surrogate. Not in the score.
cfg.sigma      = 0.5e9;       % required by the driver; unused in 'xpoint' mode

cfg.gapField  = 'full';       % must exist in ds; the gap itself comes from mechGap.sectors
cfg.gapSelect = 'complete';
cfg.mechGap   = completeGap('defaults');            % fWindow [4 12] GHz, sectors sym + asym

cfg.opticalMode = 'xpoint';
cfg.optX  = solveOpticalX_rib2('defaults');         % model + lambdaWindow
cfg.score = rib2ScoreGP('defaults');

cfg.failMode       = 'nan';
cfg.numSeedPoints  = 12;      % Python n_init
cfg.maxEvaluations = 80;      % Python n_iter
cfg.runTag = 'bayesopt_rib2_run1';
end

%% ========================================================================
function cfg = rib2PrepareCfg(cfg)
% y = 0 is a symmetry plane of the half model: same test as validateRib2Params.
if abs(mod(cfg.rxtal, 45)) > 1e-9 && abs(mod(cfg.rxtal, 45) - 45) > 1e-9
    error('unitCellAdapter_rib2:rxtalBreaksMirror', ...
        ['cfg.rxtal = %g deg is not a multiple of 45: y = 0 would not be a mirror ', ...
         'plane of the crystal (validateRib2Params, rib2:rxtalBreaksMirror).'], cfg.rxtal);
end
if strcmp(cfg.gapSelect, 'breathing')
    error('unitCellAdapter_rib2:noBreathing', ...
        'cfg.gapSelect = ''breathing'' is not available for rib2; use ''complete''.');
end
if strcmp(cfg.gapSelect, 'complete')
    % Lowest-N guarantee: the nbands modes nearest to the shift are the lowest
    % nbands as long as the highest of them is above 2*shift. A shift up to a
    % quarter of the lower window edge is far inside that.
    lim = cfg.mechGap.fWindow(1)/4;
    if ~(isscalar(cfg.mechShift) && cfg.mechShift >= 0 && cfg.mechShift <= lim)
        error('unitCellAdapter_rib2:shiftTooHigh', ...
            ['cfg.gapSelect = ''complete'' needs the LOWEST bands of each sector: ', ...
             'cfg.mechShift must be in [0, %.3g] Hz (got %g). A search centred in ', ...
             'the gap window returns a different set of bands at different k.'], ...
            lim, cfg.mechShift);
    end
end
if ~(isscalar(cfg.minFeature) && cfg.minFeature >= 0) ...
        || ~(isscalar(cfg.minTipRadius) && cfg.minTipRadius >= 0)
    error('unitCellAdapter_rib2:badFabLimit', ...
        'cfg.minFeature and cfg.minTipRadius must be non-negative scalars (0 = off).');
end
end

%% ========================================================================
function ok = rib2FabOKD(D, cfg)
ok = rib2FabOK(D.a, D.beamW, D.notchHx, D.notchHy, D.th, cfg);
end

%% ========================================================================
function [ok, margin] = rib2FabOK(a, beamW, notchHx, notchHy, th, cfg)
%RIB2FABOK  The ONE place that decides fabricability for the rib2 study.
%
%   Metres in, logical out, same size as the broadcast inputs. margin is the
%   worst signed slack in metres (of the minFeature / minTipRadius rules).
%   Rules 1-3 are validateRib2Params, comparison for comparison, so that no
%   evaluation can throw in buildRib2UnitCell:
%     1. notchHy < beamW/2          (strict; rib2:notchSeversBeam)
%     2. 2*notchHx < a              (strict; rib2:notchesMerge)
%     3. cfg.minFeature > 0:  core beamW - 2*notchHy, tooth a - 2*notchHx,
%        opening 2*notchHx and th are each >= minFeature - 1 pm
%                                   (rib2:belowMinFeature)
%   and one rule that validateRib2Params does not have:
%     4. cfg.minTipRadius > 0:  notchHx^2/notchHy >= minTipRadius - 1 pm
fabTol = 1e-12;                 % validateRib2Params fabTol

probe = a + beamW + notchHx + notchHy + th;
shape = size(probe);
ok     = true(shape);
margin = inf(shape);

ok = ok & ~(notchHy + zeros(shape) >= beamW/2);
ok = ok & ~(2*notchHx + zeros(shape) >= a);
if cfg.minFeature > 0
    feat = {beamW - 2*notchHy, a - 2*notchHx, 2*notchHx, th};
    for k = 1:numel(feat)
        f = feat{k} + zeros(shape);
        ok     = ok & ~(f < cfg.minFeature - fabTol);
        margin = min(margin, f - cfg.minFeature);
    end
end
if cfg.minTipRadius > 0
    rTip   = notchHx.^2 ./ notchHy + zeros(shape);
    ok     = ok & ~(rTip < cfg.minTipRadius - fabTol);
    margin = min(margin, rTip - cfg.minTipRadius);
end

bad = ~isfinite(probe) | a <= 0 | beamW <= 0 | notchHx <= 0 | notchHy <= 0 | th <= 0;
ok(bad)     = false;
margin(bad) = -inf;
end

%% ========================================================================
function P = rib2BuildP(D, cfg)
%RIB2BUILDP  One design (SI scalars) -> the P struct solveBands expects.
%   The Python-template configuration of test_rib2_unitCell.m:51-55: half
%   model in y, FULL thickness, y-even (ds.sym) and y-odd (ds.asym) sectors.
P.celltype = 'rib2';
P.xsect    = 'rect';
P.beamMat  = 'diamond';
P.a        = D.a;
P.beamW    = D.beamW;
P.th       = D.th;
P.notchHx  = D.notchHx;             % SEMI-axis along the beam
P.notchHy  = D.notchHy;             % SEMI-axis across it = notch depth
P.minFeature = cfg.minFeature;      % validateRib2Params applies the same floor
P.holeatedge  = 0;                  % read by runBands before the builder runs
P.run_optical = 0;                  % validateRib2Params rejects 1
P.kpts   = cfg.kpts;
P.nbands = cfg.nbands;

P.TwoSymPlanes  = 0;
P.zSymCondition = 0;                % the symmetry plane is y = 0 ...
P.solveasym     = 1;                % ... and both parities are solved
P.mbeveny = 0;                      % overwritten per sector by solveBands
P.mbevenz = 0;                      % 0 = full thickness, no z = 0 plane

P.completeBandGaps = 1;
P.plotgeom    = 0;
P.savedat     = 1;
P.savebndplot = 0;
P.saveplots   = 0;
P.saveMPH     = 0;
P.bandStruct_2D = 0;
P.freq     = cfg.mechShift;         % eigenvalue shift, Hz
P.meshSize = cfg.meshSize;
P.fixed_bc = 0;                     % validateRib2Params rejects anything else
P.anisoMat = 1;
P.rxtal    = cfg.rxtal;
P.max_dof  = cfg.max_dof;
end

%% ========================================================================
function [score, T] = rib2Score(O, mech, ~, cfg)
%RIB2SCORE  adapter.score hook: rib2ScoreGP plus the numbers the log wants.
[score, T] = rib2ScoreGP(O.R, O.m, mech.gapRat, mech.midGap, cfg.score);
T.fCeil   = getOr(mech.info, 'fCeil', NaN);
T.clipped = getOr(mech.info, 'clipped', false);
end

%% ========================================================================
function txt = rib2LogRow(~, O, T)
%RIB2LOGROW  The optical / score columns of one log row (A.opticalLog.header).
%   O = [] (unfabricable, or the optical solve never ran) and T = [] (no
%   score: a failed evaluation) give NaN columns.
c0 = 299792458;
if isempty(O)
    O = struct('status', 'not_run');
end
if isempty(T)
    T = struct();
end
txt = sprintf('\t%.6e\t%.6e\t%.6e\t%.6g\t%.6g\t%.6g\t%.6g\t%.6e\t%.3f\t%s\t%g\t%.6e\t%g', ...
    getOr(O, 'f1', NaN), getOr(O, 'f2', NaN), getOr(O, 'f_t', NaN), ...
    getOr(O, 'x', NaN), getOr(O, 'R', NaN), getOr(O, 'm', NaN), ...
    getOr(T, 'o_term', NaN), getOr(O, 'f_LL', NaN), c0/getOr(O, 'f1', NaN)*1e9, ...
    optStatusText(O), double(getOr(O, 'certified', NaN)), ...
    getOr(T, 'fCeil', NaN), double(getOr(T, 'clipped', NaN)));
end

%% ========================================================================
function txt = rib2Console(O, T)
%RIB2CONSOLE  The optical part of the console line of one evaluation.
txt = sprintf('band edge %.1f nm (m=%+.3f)  x=%.2f  R=%.3g  o_term=%.3f  mech ceil=%.1f GHz', ...
    299792458/O.f1*1e9, O.m, O.x, O.R, getOr(T, 'o_term', NaN), ...
    getOr(T, 'fCeil', NaN)*1e-9);
end

%% ========================================================================
function s = optStatusText(O)
%OPTSTATUSTEXT  'ok', or 'failed:<reason>' when the analysis gave one.
s = getOr(O, 'status', 'not_run');
r = getOr(O, 'reason', '');
if ~isempty(r) && ~strcmp(s, 'ok')
    s = [s, ':', r];
end
end

%% ========================================================================
function v = getOr(s, name, default)
if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
    v = s.(name);
else
    v = default;
end
end

%% ========================================================================
function [fCentre, gapFrac] = rib2Surrogate(P, cfg)
%RIB2SURROGATE  NOT PHYSICS. A 1/a frequency that drifts with the notch size
%   and a gap bump with an interior optimum near 2*notchHx/a = 0.55,
%   2*notchHy/beamW = 0.65, minus a floor so most of the box is gapless.
u = 2*P.notchHx / P.a;
v = 2*P.notchHy / P.beamW;
fCentre = cfg.targetFreq*(500e-9/P.a)*(1 + 0.3*(u - 0.55))*(1 - 0.3*(v - 0.65));
gapFrac = 0.30*exp(-((u - 0.55)/0.2)^2)*exp(-((v - 0.65)/0.2)^2) - 0.03;
end

%% ========================================================================
function f = rib2SurrogateOptical(P, cfg)
%RIB2SURROGATEOPTICAL  NOT PHYSICS. Stand-in for the eigenfrequencies at X (Hz)
%   that solveOpticalX_rib2 would return, so the dry run exercises
%   opticalTransparencyAtX and rib2ScoreGP: band 1 at c/(2*a*nEff) with an
%   effective index that grows with the diamond fill and the width, a gap that
%   grows with the notch area, one near-zero pseudo-mode and two higher modes.
%   Scaled so a = 575, beamW = 750, notchHx = 106, notchHy = 247.5, th = 330 nm
%   gives nEff = 1.67 (the effective-index estimate of that cell).
c0   = 299792458;
fill = 1 - pi*P.notchHx*P.notchHy/(P.a*P.beamW);       % diamond area fraction
nEff = 1 + (cfg.optX.nDiamond - 1)*0.6*fill ...
         *sqrt(P.th/330e-9)*(P.beamW/750e-9)^0.3;
nEff = min(nEff, cfg.optX.nDiamond);
f1   = c0/(2*P.a*nEff);
f2   = f1*(1 + 0.6*(1 - fill));
f    = [3e12, f1, f2, 1.25*f2, 1.45*f2];
end
