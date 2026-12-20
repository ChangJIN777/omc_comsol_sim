%% BAYESOPT_RIB2
% Bayesian optimization of the 'rib2' unit cell, the phononic SHIELD of the
% device [strip][rib2][cavity][rib2][strip]: a COMPLETE mechanical gap, and
% optical TRANSPARENCY for the light that passes through it to the cavity.
%
% It is the study of python-scripts/docs/proposal_rib2_optimization.md, run in
% the style of bayesopt_hole.m, with ONE difference in the optical term:
% bayesopt_hole.m wants an optical GAP at the resonance (a mirror). Here no
% gap is wanted there at all: the window 1500-1600 nm must lie inside band 1
% of the shield, far enough below the band edge that little is reflected.
% The loop is bayesoptUnitCell.m, the rib2-specific parts are in
% unitCellAdapter_rib2.m.
%
% PER EVALUATION
%   1. optical: ONE eigenvalue solve at kx = pi/a (solveOpticalX_rib2: quarter
%      cell, y = 0 PEC, z = 0 PMC = the TE-like family the strip mode couples
%      to, scattering boundary). f1 and f2 are the two lowest modes; f1 is the
%      top of band 1 and must lie below the light line c/(2a).
%      opticalTransparencyAtX gives, with f_t = c/min(lambdaWindow),
%        x = ((f1+f2)/2 - f_t)/((f2-f1)/2)
%        R = (x - sqrt(x^2-1))^2 for x >= 1, else 1     reflection estimate
%        m = (f1 - f_t)/f_t                             clearance of the band edge
%   2. mechanical: the y-even and y-odd band structures Gamma-X (solveBands,
%      half model in y, full thickness, LOWEST cfg.nbands modes of each), then
%      the largest-ratio COMPLETE gap with its centre in cfg.mechGap.fWindow,
%      found by band continuity (completeGap).
%   3. fitness = rib2ScoreGP(R, m, G_m, f_m_c, cfg.score); bayesopt minimizes
%      -fitness. A failed solve, an unfabricable design, or a cell whose band 1
%      is not found below the light line is a NaN (bayesopt error point).
%
% notchHx, notchHy are SEMI-axes (as buildRib2UnitCell and the Python hx, hy);
% the hole cell's hx, hy are full diameters.
%
% USAGE
%   1. cfg.solverBackend = 'surrogate';  run. The whole loop executes in
%      seconds with no COMSOL; every number is FABRICATED.
%   2. cfg.solverBackend = 'comsol';     run the real study (COMSOL with
%      LiveLink running). Time ONE evaluation first: per evaluation it is one
%      optical solve and two mechanical sector sweeps of 9 k-points.
%   3. Extend:  S = load(<state file>);
%               results = resume(S.results, 'MaxObjectiveEvaluations', 20);
%      NOT across a change of bounds, searched variables or fabrication
%      limits: start a fresh study (optionally cfg.seedFromState).
%
% LOG (<run folder>/bayesopt_rib2_log.txt), after the design columns:
%   midGap_Hz gapSize_Hz gapFrac objective status      complete mechanical gap
%   f1_Hz f2_Hz f_t_Hz x R m o_term f_LL_Hz lambda1_nm optical transparency
%   optStatus optCertified                              'ok' | 'failed:<reason>';
%                                                       1 = band 1 cannot have been missed
%   mechCeil_Hz mechClipped                             highest frequency the nbands
%                                                       bands certify; 1 = the gap was
%                                                       cut there (raise cfg.nbands)
%
% Run from omc-comsol-chang/. Needs the Statistics and Machine Learning Toolbox.
% See also BAYESOPTUNITCELL, UNITCELLADAPTER_RIB2, SOLVEOPTICALX_RIB2,
% OPTICALTRANSPARENCYATX, COMPLETEGAP, RIB2SCOREGP, BAYESOPT_HOLE.

clear all; clc; close all; %#ok<CLALL>

A   = unitCellAdapter_rib2();
cfg = A.defaultCfg();           % every default and its source is in the adapter

%% ===================== CONFIGURATION =====================
cfg.solverBackend = 'surrogate';
% cfg.solverBackend = 'comsol';

% --- design variables: bounds in INTEGER nm ---------------------------------
% The box of python-scripts/configs/bounds.yaml (rib2.variables).
cfg.vars.a.search       = true;   cfg.vars.a.bounds       = [300  750];  % period
cfg.vars.beamW.search   = true;   cfg.vars.beamW.bounds   = [500 1500];  % full width
cfg.vars.notchHx.search = true;   cfg.vars.notchHx.bounds = [ 40  300];  % SEMI-axis along the beam
cfg.vars.notchHy.search = true;   cfg.vars.notchHy.bounds = [ 50  500];  % SEMI-axis = notch depth
cfg.vars.th.search      = false;  cfg.vars.th.fixed       = 330e-9;      % thickness, FIXED (user decision)
% Single-mode input: above beamW ~ 900 nm the plain beam also guides the next
% TE-like mode of the same symmetry near 1500 nm, and f2 may then be that mode
% instead of band 2. NOT enforced. To enforce it:
%   cfg.vars.beamW.bounds = [500 900];

% --- fabrication (unitCellAdapter_rib2/rib2FabOK = validateRib2Params) --------
cfg.minFeature   = 40e-9;    % m: core beamW-2*notchHy, tooth a-2*notchHx, opening
                             % 2*notchHx and th (bounds.yaml rib2.fabrication)
cfg.minTipRadius = 10e-9;    % m: notch-bottom radius notchHx^2/notchHy. NOT a Python
                             % rule; keeps the mesh able to resolve the tip. 0 = off

% --- model --------------------------------------------------------------------
cfg.rxtal     = 0;           % beam along <100> (Python rxt = 0); 45 = <110>
cfg.kpts      = 8;           % mechanical k-points Gamma-X: kpts+1 = 9 (Python n_k)
cfg.nbands    = 16;          % mechanical modes per sector, the LOWEST ones
cfg.mechShift = 0;           % Hz, mechanical eigenvalue shift. Must stay at (or very
                             % near) 0: completeGap needs the lowest bands
cfg.meshSize  = 4;           % mechanical mesh level (test_rib2_unitCell.m)

% --- optical transparency at X ------------------------------------------------
cfg.opticalMode       = 'xpoint';
cfg.optX.lambdaWindow = [1500e-9 1600e-9];  % m. Scored at the WORST edge, the
                             % one nearest to the band edge: f_t = c/1500 nm
cfg.optX.nDiamond     = 2.386;      % diamond only; air n = 1, sigma = 0
cfg.optX.neigs        = 8;          % modes requested at X
cfg.optX.shiftFrac    = 0.7;        % search around shiftFrac*c/(2a)
cfg.optX.minFreq      = 10e12;      % Hz; modes below are boundary pseudo-modes
cfg.optX.llTol        = 0;          % band 1 found: f1 < c/(2a)*(1 - llTol)
% Air box and mesh: cfg.optX.airYFactor (1.5 beam widths), .airZFactor (3.5
% thicknesses), .hmaxBeam (129.2 nm), .hminBeam (3.875 nm), .hmaxAir (310 nm),
% .copyMesh (true). cfg.optX.saveMPH = '<full path>.mph' keeps the model.

% --- mechanical gap -------------------------------------------------------------
cfg.gapField  = 'full';              % (must exist in the solveBands result)
cfg.gapSelect = 'complete';          % complete gap of the sectors below
cfg.mechGap.sectors = {'sym', 'asym'};   % y-even and y-odd
cfg.mechGap.fWindow = [4e9 12e9];    % Hz; the gap CENTRE must lie in here
                                     % (Python: within +-50 % of 8 GHz)

% --- score (HIGHER is better) -----------------------------------------------------
% score = df_m[GHz] + o_term - pen_gm - soft(pen_mf) - soft(pen_clr)
cfg.score.wO           = 1;      % o_term = wO*min(-log10(R), Dcap): one point per
cfg.score.Dcap         = 2;      % decade of reflection, none beyond R = 1 %
cfg.score.mMin         = 0.03;   % pen_clr = lambdaClr*max(0, mMin - m)^2: the band
cfg.score.lambdaClr    = 2000;   % edge must stay 3 % (~45 nm) above the window
cfg.score.gMinMechGHz  = 1.6;    % pen_gm = max(0, gMinMechGHz - df_m)^2/gMinMechGHz
cfg.score.mechFmin     = 5e9;    % Hz, mechanical gap-centre window ...
cfg.score.mechFmax     = 10e9;   % ... outside: pen_mf = lambdaMechF*(frac. distance)^2
cfg.score.lambdaMechF  = 2000;
cfg.score.penaltyScale = 1;      % C of soft(p) = C*log1p(p/C). Inf = raw penalties
cfg.score.floor        = -20;    % lowest real score

% Failed solve / unfabricable design / band 1 not found: 'nan' = bayesopt error
% point (kept out of the objective model), 'sentinel' = fitness cfg.failScore
% ([] -> floor - 1).
cfg.failMode  = 'nan';
cfg.failScore = [];

% --- budget -----------------------------------------------------------------
cfg.numSeedPoints  = 12;     % Python n_init
cfg.maxEvaluations = 80;     % Python n_iter (TOTAL, seeds included)
cfg.runTag = 'bayesopt_rib2_run1';

%% ===================== RUN =====================
results = bayesoptUnitCell(cfg, A);
