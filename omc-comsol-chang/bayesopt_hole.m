%% BAYESOPT_HOLE
% Bayesian optimization of the 'hole' unit cell: optical gap at X + mechanical
% breathing gap, the scheme of python-scripts/scripts/run_opt_comsol.py.
% The loop is bayesoptUnitCell.m, the hole-specific parts are in
% unitCellAdapter_hole.m.
%
% PER EVALUATION
%   1. optical: ONE eigenvalue solve at kx = pi/a (solveOpticalX_hole: rect
%      section, z = 0 PMC, y = 0 PEC, scattering boundary). The gap is between
%      the two lowest modes below the light line c/(2a) (opticalGapAtX).
%   2. mechanical: the y-even band structure Gamma-X (solveBands), then the
%      largest-ratio gap with a y-polarized edge band (breathingGap).
%   3. fitness = omcScoreGP(G_o, f_o_c, G_m, f_m_c, a, cfg.score); bayesopt
%      minimizes -fitness.
% cfg.opticalMode = 'off' with cfg.gapSelect = 'bestScore' gives back the
% mechanical-only study (fitness = gapSize[GHz]*exp(-((targetFreq-midGap)/sigma)^2)).
%
% hx, hy are FULL hole diameters here; the Python hx, hy are SEMI-axes
% (hx_MATLAB = 2*hx_Python).
%
% USAGE: as bayesopt_rib.m -- 'surrogate' first, then 'comsol'.
%
% Run from omc-comsol-chang/. Needs the Statistics and Machine Learning Toolbox.
% See also BAYESOPTUNITCELL, UNITCELLADAPTER_HOLE, SOLVEOPTICALX_HOLE,
% OPTICALGAPATX, BREATHINGGAP, OMCSCOREGP.

clear all; clc; close all; %#ok<CLALL>

A   = unitCellAdapter_hole();
cfg = A.defaultCfg();           % every default and its source is in the adapter

%% ===================== CONFIGURATION =====================
cfg.solverBackend = 'surrogate';
% cfg.solverBackend = 'comsol';

% --- design variables: bounds in INTEGER nm ---------------------------------
% TODO(confirm): the box of python-scripts/configs/bounds.yaml (a 400-900,
% w 500-900, t 100-400 nm; hole semi-axes hx 80-500, hy 100-600 nm, i.e.
% diameters 160-1000 and 200-1200), with the hole diameters cut where
% holeFabOK can never pass (a - hx >= 50 nm, bw - hy >= 148 nm).
cfg.vars.a.search  = true;   cfg.vars.a.bounds  = [400 900];
cfg.vars.bw.search = true;   cfg.vars.bw.bounds = [500 900];
cfg.vars.th.search = true;   cfg.vars.th.bounds = [100 400];
cfg.vars.hx.search = true;   cfg.vars.hx.bounds = [160 850];   % FULL diameter
cfg.vars.hy.search = true;   cfg.vars.hy.bounds = [200 750];   % FULL diameter
% To hold one fixed:  cfg.vars.th.search = false;  cfg.vars.th.fixed = 250e-9;

cfg.fixArea = false;         % true: hy = A0/hx (then cfg.vars.hy.search = false)

% --- model --------------------------------------------------------------------
cfg.xsect  = 'rect';         % required by the optical X-point model
cfg.rxtal  = 0;              % beam along <100> (Python rxtal_deg: 0)
cfg.kpts   = 6;              % mechanical k-points Gamma-X: kpts+1 = 7 (Python n_k)
cfg.nbands = 8;              % mechanical modes per k (Python n_bands_mech)
cfg.targetFreq = 8e9;        % Hz: the mechanical eigenvalue SHIFT (modes nearest
                             % to it are returned). Not a target of the score.

% --- optical gap at X -----------------------------------------------------------
cfg.opticalMode       = 'xpoint';   % 'off' = mechanical-only study
cfg.optX.lambdaTarget = 1550e-9;    % m; shift = min(c/lambda, shiftFrac*c/(2a))
cfg.optX.shiftFrac    = 0.92;
cfg.optX.neigs        = 6;          % modes requested at X
cfg.optX.nDiamond     = 2.386;      % diamond only; air n = 1, sigma = 0
cfg.optX.minFreq      = 10e12;      % Hz; modes below are boundary pseudo-modes
cfg.optX.llTol        = 0;          % guided: f < c/(2a)*(1 - llTol); 0 = strict
% Air box and mesh: cfg.optX.airYFactor (1.5 beam widths), .airZFactor (2.5
% thicknesses), .hmaxBeam (129.2 nm), .hmaxAir (310 nm), .copyMesh (true).

% --- mechanical gap -------------------------------------------------------------
cfg.gapField  = 'sym';              % y-even sector
cfg.gapSelect = 'breathing';        % largest-ratio gap with a y-polarized edge
cfg.mechGap.fyThresh = 0.5;         % edge band counts as breathing: mean fy >= this
cfg.mechGap.fWindow  = [2.5e9 20e9];% Hz; the gap centre must lie in here

% --- score (HIGHER is better; the Python constants) -----------------------------
% score = G_o + df_m[GHz] - pen_g - soft(pen_of) - soft(pen_lc) - soft(pen_mf)
cfg.score.optTarget       = 299792458/1550e-9;  % Hz, optical gap-centre target
cfg.score.optTol          = 2e12;   % Hz, flat-top half-width of the detuning penalty
cfg.score.optPower        = 8;      % its steepness: r = (|detuning|/optTol)^optPower
cfg.score.lambdaOptF      = 2000;   % its height: pen_of = lambdaOptF*r/(1+r)
cfg.score.gMinOpt         = 0.1;    % pen_g += lambdaOpt*max(0, gMinOpt - G_o)^2
cfg.score.lambdaOpt       = 20;
cfg.score.gMinMechGHz     = 1.6;    % pen_g += max(0, gMinMechGHz - df_m)^2/gMinMechGHz
cfg.score.mechFmin        = 5e9;    % Hz, mechanical gap-centre window ...
cfg.score.mechFmax        = 10e9;   % ... outside: pen_mf = lambdaMechF*(frac. distance)^2
cfg.score.lambdaMechF     = 2000;
cfg.score.lambdaLightcone = 2000;   % pen_lc: gap centre above c/(2a)
% GP-friendly part (not in Python): soft(p) = C*log1p(p/C) compresses the three
% 2000-high penalties (2000 -> 7.6 for C = 1) and leaves small ones unchanged.
cfg.score.penaltyScale    = 1;      % C. Inf = the raw Python penalties
cfg.score.floor           = -20;    % lowest real score (Python: -9000)
cfg.score.noGapMode       = 'worstDetuned'; % no optical gap: charge the full detuning
                             % penalty so it ranks below every real gap ('python' =
                             % Python's rule: no gap costs only 0.2)

% Failed solve / unfabricable design: 'nan' = bayesopt error point (kept out of
% the objective model), 'sentinel' = fitness cfg.failScore ([] -> floor - 1).
cfg.failMode  = 'nan';
cfg.failScore = [];

% --- budget -----------------------------------------------------------------
cfg.maxEvaluations = 100;    % Python n_iter. Time ONE evaluation first.
cfg.numSeedPoints  = 20;     % Python n_init
cfg.runTag = 'bayesopt_hole_xpoint_run1';

%% ===================== RUN =====================
results = bayesoptUnitCell(cfg, A);
