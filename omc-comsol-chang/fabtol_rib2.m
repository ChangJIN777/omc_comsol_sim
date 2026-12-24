%% FABTOL_RIB2
% Fabrication-tolerance Monte Carlo of ONE 'rib2' phononic-shield unit cell.
%
% Every perturbed dimension (default notchHx, notchHy, th, beamW) is allowed to
% deviate by +-ft.bound (default 10 %) from the nominal design, or by an
% absolute +-ft.boundAbs.<name> (default beamW +-50 nm). That range is cut into
% a GRID of ft.nLevels levels per parameter, ft.nSamples random distorted cells
% are drawn from the grid (independently, except for the pairs in ft.corr:
% by default a wider beam comes with a thicker device), and each one is solved
% exactly as bayesopt_rib2.m / bayesoptUnitCell.m solve a design:
%     P  = unitCellAdapter_rib2.buildP(D, cfg)
%     ds = solveBands(P)              y-even + y-odd sectors, Gamma-X, lowest
%                                     cfg.nbands modes of each
%     G  = completeGap({ds.sym.F, ds.asym.F}, cfg.mechGap)
% The figures of merit are G.midGap (mid-gap frequency) and G.gapSize (width of
% the complete mechanical gap). With ft.doOptics = true the optical X-point
% solve of the optimizer (solveOpticalX_rib2 -> R, m) is run as well.
%
% USAGE
%   1. cfg.solverBackend = 'surrogate';  run. Seconds, no COMSOL, every number
%      FABRICATED (it only proves that the loop, the checkpoint, the summary
%      and the figures work).
%   2. cfg.solverBackend = 'comsol';     run with COMSOL + LiveLink connected.
%      Sample 0 is always the NOMINAL design: it is compared with nom.expect
%      (the optimizer's log) and its wall time gives the estimate for the rest.
%   3. Interrupted? set ft.resumeFrom = '<run folder>' and run again: finished
%      samples are skipped. ft.nSamples may be raised on a resume (the first
%      samples of the plan do not change).
%
% OUTPUT  ./test/<ft.runTag>/<MMddyyyy_HHmmss>/   ('DRYRUN_surrogate_<stamp>'
%         and a DRYRUN_ file prefix for the surrogate backend)
%   fabtol_rib2_log.txt       one tab-separated row per sample, appended
%   fabtol_rib2_state.mat     checkpoint after every sample: T (table), plan,
%                             cfg, ft, nom
%   fabtol_rib2_summary.txt   the summary printed at the end
%   fabtol_rib2_summary.mat   the same numbers as a struct S (+ T)
%   fabtol_rib2_hist.png, fabtol_rib2_scatter.png
%   fabtol_rib2_gapmap.png    gap size against mid-gap frequency; the samples
%                             whose gap holds cfg.targetFreq are highlighted
%   sample_0000/ ...          solveBands output of each sample ('comsol' only)
%
% STATUS of a sample
%   ok            complete gap found with its centre in cfg.mechGap.fWindow
%   no_gap        solved, no such gap (midGap = NaN, gapSize = 0)
%   unfab         violates the fabrication rules (rib2FabOK) and was not solved
%                 (ft.skipUnfab = true)
%   failed:<msg>  the mechanical solve threw
%
% Run from omc-comsol-chang/. No toolbox needed (COMSOL LiveLink for 'comsol').
% See also BAYESOPT_RIB2, UNITCELLADAPTER_RIB2, BAYESOPTUNITCELL, COMPLETEGAP,
% SOLVEOPTICALX_RIB2, OPTICALTRANSPARENCYATX.

clear; clc; close all;

A   = unitCellAdapter_rib2();
cfg = A.defaultCfg();

%% ===================== CONFIGURATION =====================
% cfg.solverBackend = 'surrogate';      % dry run: FABRICATED numbers, seconds
cfg.solverBackend = 'comsol';       % the real study

% --- nominal design (SI, metres). notchHx / notchHy are SEMI-axes ------------
% bayesopt_rib2_run1/12202026_160211, eval 89 (best for an 8.5 GHz target).
nom.label   = 'bayesopt_rib2_run1 eval 89';
nom.a       = 453e-9;                 % period
nom.beamW   = 750e-9;                 % full beam width
nom.notchHx = 65e-9;                  % notch semi-axis along the beam
nom.notchHy = 246e-9;                 % notch semi-axis across it (depth)
nom.th      = 333e-9;                 % thickness
% What the optimizer logged for this design. Only used to check sample 0 of a
% 'comsol' run; [] = no check.
nom.expect.midGap  = 8.607328e9;      % Hz
nom.expect.gapSize = 1.173753e9;      % Hz
% eval 85 of the same run:
%   nom.label = 'bayesopt_rib2_run1 eval 85';
%   nom.a = 426e-9; nom.beamW = 750e-9; nom.notchHx = 78e-9; nom.notchHy = 250e-9; nom.th = 333e-9;
%   nom.expect.midGap = 8.971278e9;  nom.expect.gapSize = 1.682141e9;

% --- tolerance box and grid ----------------------------------------------------
ft.perturb  = {'notchHx', 'notchHy', 'th', 'beamW'};  % add 'a' to vary the period too
ft.bound    = 0.10;       % +-fraction of nominal; scalar or one value per name
ft.boundAbs.beamW = 50e-9;   % m. ABSOLUTE +-bound; overrides ft.bound for that
                             % name (750 nm +-50 nm = +-6.67 %). Add a field per
                             % parameter, e.g. ft.boundAbs.th = 20e-9
ft.nLevels  = 21;         % grid levels per parameter across [-bound, +bound]
                          % (odd -> nominal is a level; 21 = 10 equal steps per side)
ft.snapStep = 0;          % m. > 0 rounds every grid value to this step
                          % (1e-9 = integer nm); 0 = exact fractions

% --- Monte Carlo ----------------------------------------------------------------
ft.nSamples  = 20;        % distorted cells (the nominal is solved in addition)
ft.weights   = 'uniform'; % 'uniform' over the grid levels | 'gauss' (truncated)
ft.sigmaFrac = 0.5;       % 'gauss' only: sigma = sigmaFrac*bound (0.5 -> bound = 2 sigma)
ft.seed      = 1;         % RNG seed of the sample plan
% Correlated errors: one row {nameA, nameB, rho} per correlated pair. rho is the
% correlation of the two NORMALIZED deviations (Gaussian copula: each parameter
% keeps its own grid, bound and weights; only how they move together changes).
% rho > 0: a sample with a wider beam tends to be thicker as well. rho = 1 locks
% them (same fraction of their bound); {} = all independent.
% ft.corr      = {'beamW', 'th', 0.8};
ft.corr      =  {};

% --- what is solved ---------------------------------------------------------------
ft.doOptics    = true;    % also run the optical X-point solve (R, m). It is one
                          % eigenvalue solve against 18 mechanical ones, and a
                          % failure of it does NOT stop the mechanical solve
ft.skipUnfab   = true;    % true: an unfabricable sample is recorded, not solved
ft.retryFailed = true;    % resume: solve 'failed:...' samples again
ft.maxConsecutiveFail = 3;   % stop after this many failures in a row (COMSOL
                             % server gone?); the checkpoint stays resumable
ft.dryRunFailEvery = 0;   % surrogate only: N > 0 makes every N-th sample fail

% --- yield criteria ---------------------------------------------------------------
ft.minGapSize = 1.0e9;                % Hz: gap size >= this
ft.midGapBand = [8.0e9 9.0e9];        % Hz: mid-gap inside this band (8.5 +- 0.5 GHz)

% --- output -------------------------------------------------------------------------
ft.runTag     = 'fabtol_rib2';
ft.resumeFrom = '';       % '' = new run; else the run folder to continue
ft.savePlots  = true;

% --- model: MUST match the optimization run (bayesopt_rib2.m) ----------------------
cfg.minFeature   = 40e-9;     % m, fabrication floor (validateRib2Params)
cfg.minTipRadius = 10e-9;     % m, notch-bottom radius notchHx^2/notchHy; 0 = off
cfg.rxtal     = 45;           % deg, beam along <110>
cfg.kpts      = 7;            % Gamma-X: kpts + 1 = 9 k-points
cfg.nbands    = 5;           % LOWEST modes per sector
cfg.mechShift = 0;            % Hz; must stay at 0 (completeGap needs the lowest bands)
cfg.meshSize  = 4;
cfg.mechGap.sectors = {'sym', 'asym'};
cfg.mechGap.fWindow = [5e9 10e9];     % Hz, the gap CENTRE must lie in here
cfg.targetFreq = 8.5e9;       % Hz. A label for 'comsol'; the surrogate's centre
cfg.optX.lambdaWindow = [1500e-9 1600e-9];
cfg.optX.nDiamond     = 2.386;
cfg.optX.neigs        = 8;
cfg.optX.shiftFrac    = 0.7;
cfg.optX.minFreq      = 10e12;
cfg.optX.llTol        = 0;

%% ===================== RUN =====================
[T, io] = fabtolRun(cfg, ft, nom, A);
S       = fabtolSummary(T, cfg, ft, nom, io);

%% ========================================================================
function [T, io] = fabtolRun(cfg, ft, nom, A)
%FABTOLRUN  Plan, solve (with checkpoint / resume) and log every sample.
%   T has one row per sample; row 1 (sample 0) is the nominal design.
backend = char(cfg.solverBackend);
if ~any(strcmp(backend, {'comsol', 'surrogate'}))
    error('fabtol_rib2:unknownBackend', ...
        'cfg.solverBackend must be ''comsol'' or ''surrogate'' (got ''%s'').', backend);
end
isDry = ~strcmp(backend, 'comsol');
cfg   = A.prepareCfg(cfg);              % rxtal / mechShift consistency; may error

names = A.varNames;                     % {'a','beamW','notchHx','notchHy','th'}
pert  = cellstr(ft.perturb);
nP    = numel(pert);
[isKnown, pertCol] = ismember(pert, names);
if ~all(isKnown) || numel(unique(pert)) ~= nP
    error('fabtol_rib2:badPerturb', ...
        'ft.perturb must be distinct names out of: %s.', strjoin(names, ', '));
end
nomVec = cellfun(@(n) nom.(n), names);                  % 1 x nVars, metres
bound  = resolveBounds(ft, pert, nomVec(pertCol));      % 1 x nP fractions
Rchol  = corrFactor(ft, pert);                          % nP x nP, C = Rchol'*Rchol
validateattributes(ft.nLevels, {'numeric'}, {'scalar', 'integer', '>=', 2}, ...
    'fabtol_rib2', 'ft.nLevels');
validateattributes(ft.nSamples, {'numeric'}, {'scalar', 'integer', '>=', 1}, ...
    'fabtol_rib2', 'ft.nSamples');
if ~any(strcmp(ft.weights, {'uniform', 'gauss'}))
    error('fabtol_rib2:badWeights', 'ft.weights must be ''uniform'' or ''gauss''.');
end
N = ft.nSamples;

% --- the grid: nP rows of nLevels values (metres) ----------------------------
fracLev = linspace(-1, 1, ft.nLevels).' * bound;        % nLevels x nP fractions
gridVal = nomVec(pertCol) .* (1 + fracLev);             % nLevels x nP metres
if ft.snapStep > 0
    gridVal = round(gridVal / ft.snapStep) * ft.snapStep;
end
switch ft.weights
    case 'uniform'
        w = ones(ft.nLevels, 1);
    case 'gauss'                        % truncated at +-bound by construction
        w = exp(-0.5*(linspace(-1, 1, ft.nLevels).' / ft.sigmaFrac).^2);
end
cdf = cumsum(w) / sum(w);

% --- the sample plan. randn(nP, N).' : sample i uses the i-th COLUMN of the
% stream, so raising N later leaves the first samples unchanged. The standard
% normals are correlated by Rchol (Gaussian copula) and mapped to uniforms, then
% to grid levels through each parameter's own inverse CDF. ---------------------
rngBefore = rng;
rng(ft.seed, 'twister');
Z = randn(nP, N).' * Rchol;                             % N x nP, corr(Z) = C
rng(rngBefore);
U = 0.5 * erfc(-Z / sqrt(2));                           % standard normal CDF
levelIdx = 1 + sum(U > reshape(cdf(1:end-1), 1, 1, []), 3);    % N x nP, inverse CDF
X = repmat(nomVec, N + 1, 1);                           % row 1 = nominal
for j = 1:nP
    X(2:end, pertCol(j)) = gridVal(levelIdx(:, j), j);
end
plan = struct('names', {names}, 'perturb', {pert}, 'bound', bound, ...
    'gridVal', gridVal, 'levelIdx', levelIdx, 'X', X, 'weights', w / sum(w), ...
    'seed', ft.seed, 'corrMatrix', Rchol.' * Rchol);

% --- output locations ------------------------------------------------------------
if isDry
    prefix = 'DRYRUN_';
else
    prefix = '';
end
stamp = char(datetime('now', 'Format', 'MMddyyyy_HHmmss'));
if isempty(ft.resumeFrom)
    if isDry
        runFolder = ['DRYRUN_', backend, '_', stamp];
    else
        runFolder = stamp;
    end
    io.rootLoc = [fullfile('.', 'test', ft.runTag, runFolder), filesep];
else
    io.rootLoc = char(ft.resumeFrom);
    if ~strcmp(io.rootLoc(end), filesep), io.rootLoc = [io.rootLoc, filesep]; end
end
base           = [prefix, 'fabtol_rib2'];
io.prefix      = prefix;
io.isDry       = isDry;
io.statePath   = [io.rootLoc, base, '_state.mat'];
io.logPath     = [io.rootLoc, base, '_log.txt'];
io.summaryTxt  = [io.rootLoc, base, '_summary.txt'];
io.summaryMat  = [io.rootLoc, base, '_summary.mat'];
io.histPng     = [io.rootLoc, base, '_hist.png'];
io.scatterPng  = [io.rootLoc, base, '_scatter.png'];
io.gapMapPng   = [io.rootLoc, base, '_gapmap.png'];

T = blankTable(X, names, pert, pertCol);
if ~isempty(ft.resumeFrom)
    if exist(io.statePath, 'file') ~= 2
        error('fabtol_rib2:noCheckpoint', ...
            ['ft.resumeFrom = ''%s'' holds no %s_state.mat. (A ''comsol'' run cannot ', ...
             'resume a surrogate folder, or the other way round.)'], ft.resumeFrom, base);
    end
    old  = load(io.statePath, 'T', 'plan');
    nOld = min(height(old.T), height(T));
    same = isequal(old.plan.names, names) ...
        && all(abs(old.plan.X(1:nOld, :) - X(1:nOld, :)) <= 1e-9*abs(X(1:nOld, :)), 'all');
    if ~same
        error('fabtol_rib2:planChanged', ...
            ['The checkpoint in %s belongs to a different sample plan (nominal, ', ...
             'ft.perturb, ft.bound, ft.boundAbs, ft.corr, ft.nLevels, ft.snapStep, ', ...
             'ft.weights or ft.seed ', ...
             'changed). Start a new run.'], io.rootLoc);
    end
    resCols = setdiff(T.Properties.VariableNames, ...
        [{'sample'}, names, strcat('d_', pert)], 'stable');
    T(1:nOld, resCols) = old.T(1:nOld, resCols);
    fprintf('Resuming %s: %d of %d samples already done.\n', io.rootLoc, ...
        sum(T.done), height(T));
elseif ~exist(io.rootLoc, 'dir')
    mkdir(io.rootLoc);
end
if exist(io.logPath, 'file') ~= 2
    writeLogHeader(io.logPath, names, pert);
end

% --- banner ----------------------------------------------------------------------
if isDry
    fprintf(['*** DRY RUN: backend = ''%s''. Every number below is FABRICATED and ', ...
             'must\n*** not be used to judge the design.\n'], backend);
end
fprintf('Fabrication tolerance of the rib2 cell "%s"\n', nom.label);
for k = 1:numel(names)
    j = find(pertCol == k, 1);
    if isempty(j)
        fprintf('  %-8s %8.2f nm   fixed\n', names{k}, nomVec(k)*1e9);
    else
        fprintf('  %-8s %8.2f nm   +-%.3g %% (+-%.3g nm) -> %.2f ... %.2f nm, %d levels of %.3g nm\n', ...
            names{k}, nomVec(k)*1e9, 100*bound(j), bound(j)*nomVec(k)*1e9, ...
            gridVal(1, j)*1e9, gridVal(end, j)*1e9, ...
            ft.nLevels, (gridVal(end, j) - gridVal(1, j))/(ft.nLevels - 1)*1e9);
    end
end
for c = 1:size(ft.corr, 1)
    ca = pertCol(strcmp(pert, ft.corr{c, 1}));  cb = pertCol(strcmp(pert, ft.corr{c, 2}));
    rr = corrcoef(X(2:end, ca), X(2:end, cb));
    fprintf('  correlated: %s ~ %s, rho = %+.2f (copula); realized in the plan %+.2f\n', ...
        ft.corr{c, 1}, ft.corr{c, 2}, ft.corr{c, 3}, rr(1, 2));
end
[okAll, ~] = A.fabOKmetres(X(:, 1), X(:, 2), X(:, 3), X(:, 4), X(:, 5), cfg);
fprintf(['  %d samples from a %d^%d grid (%s weights, seed %d); %d of them violate the ', ...
         'fabrication rules.\n  optics %s, backend %s, output -> %s\n\n'], ...
    N, ft.nLevels, nP, ft.weights, ft.seed, sum(~okAll(2:end)), ...
    onOff(ft.doOptics), backend, io.rootLoc);

% --- the loop ---------------------------------------------------------------------
nConsecFail = 0;
tRun = tic;
for row = 1:(N + 1)
    i = row - 1;                                        % sample number, 0 = nominal
    isFailedRow = startsWith(T.status(row), "failed");
    if T.done(row) && ~(ft.retryFailed && isFailedRow)
        continue;
    end
    D = cell2struct(num2cell(X(row, :)).', names(:), 1);
    tSample = tic;

    % A design that was already solved (the grid is sampled WITH replacement).
    prev = find(T.done(1:row-1) & ~startsWith(T.status(1:row-1), "failed") ...
        & all(abs(X(1:row-1, :) - X(row, :)) <= 1e-9*abs(X(row, :)), 2), 1);
    if ~isempty(prev)
        r       = table2struct(T(prev, resultNames()));
        r.dupOf = T.sample(prev);
    else
        datLoc = freshFolder([io.rootLoc, prefix, sprintf('sample_%04d', i)]);
        r = evalDesign(D, cfg, ft, A, datLoc, i);
        if ~isDry                       % runBands / solveOpticalX_rib2 clear their own
            try                         % models; this removes the last one as well
                com.comsol.model.util.ModelUtil.clear();
            catch
            end
        end
    end
    r.tEval = toc(tSample);
    fn = fieldnames(r);
    for k = 1:numel(fn)
        T.(fn{k})(row) = r.(fn{k});
    end
    T.done(row) = true;

    saveCheckpoint(io.statePath, T, plan, cfg, ft, nom);
    appendLogRow(io.logPath, T(row, :), names, pert);
    printSample(T(row, :), N, pert, ft, isDry);

    if startsWith(T.status(row), "failed")
        nConsecFail = nConsecFail + 1;
    else
        nConsecFail = 0;
    end
    if i == 0
        checkNominal(T(row, :), nom, isDry, io);
        nLeft = sum(~T.done);
        fprintf('  nominal took %.1f min -> about %.1f h for the %d samples left.\n\n', ...
            r.tEval/60, r.tEval*nLeft/3600, nLeft);
    elseif nConsecFail >= ft.maxConsecutiveFail
        error('fabtol_rib2:tooManyFailures', ...
            ['%d samples failed in a row (last: %s). Stopped. Fix the cause, then set ', ...
             'ft.resumeFrom = ''%s'' and run again.'], nConsecFail, T.status(row), io.rootLoc);
    end
end
fprintf('\nAll %d samples done (%.1f min this session).\n', N, toc(tRun)/60);
end

%% ========================================================================
function r = evalDesign(D, cfg, ft, A, datLoc, iSample)
%EVALDESIGN  One design -> figures of merit. The evaluation of
%   bayesoptUnitCell/unitCellObjective (adapter.buildP -> solveBands ->
%   completeGap over cfg.mechGap.sectors; adapter.solveOptical), without the
%   score, and with one difference: a failed OPTICAL solve is only recorded,
%   the mechanical solve still runs.
r = blankResult();
[ok, margin] = A.fabOKmetres(D.a, D.beamW, D.notchHx, D.notchHy, D.th, cfg);
r.fabOK     = ok;
r.fabMargin = margin;
if ~ok && ft.skipUnfab
    r.status = "unfab";
    return;
end
isDry = ~strcmp(cfg.solverBackend, 'comsol');
try
    P = A.buildP(D, cfg);
    P.datLoc = datLoc;

    if ft.doOptics
        try
            if isDry
                O = A.opticalAnalysis(A.surrogateOptical(P, cfg), P, cfg);
            else
                O = A.solveOptical(P, cfg);
                if isfield(O, 'isSynthetic') && O.isSynthetic
                    error('fabtol_rib2:syntheticInRealRun', 'synthetic optical data.');
                end
                if ~exist(datLoc, 'dir'), mkdir(datLoc); end
                save([datLoc, 'opticalX.mat'], 'O');
            end
            r.R  = O.R;   r.m  = O.m;
            r.f1 = O.f1;  r.f2 = O.f2;
            r.optStatus = string(O.status);
            if ~strcmp(O.status, 'ok')
                why = '';
                if isfield(O, 'reason'), why = O.reason; end
                r.optStatus = "failed:" + string(why);
            end
        catch MEo
            r.optStatus = "failed:" + oneLine(MEo.message);
        end
    end

    if isDry
        if ft.dryRunFailEvery > 0 && iSample > 0 && mod(iSample, ft.dryRunFailEvery) == 0
            error('fabtol_rib2:injectedFailure', 'injected dry-run failure');
        end
        ds = synthBands(P, cfg, A);
    else
        tidy = onCleanup(@() removeStrayBackslashDir(datLoc));
        ds = solveBands(P);
        if isfield(ds, 'isSynthetic') && ds.isSynthetic
            error('fabtol_rib2:syntheticInRealRun', 'synthetic band data in a real run.');
        end
    end

    sectors = cellstr(cfg.mechGap.sectors);
    Fsec    = cell(1, numel(sectors));
    for k = 1:numel(sectors)
        if ~isfield(ds, sectors{k}) || ~isstruct(ds.(sectors{k})) ...
                || ~isfield(ds.(sectors{k}), 'F') || isempty(ds.(sectors{k}).F)
            % (solveBands' cache branch returns empty sectors.)
            error('fabtol_rib2:noSector', 'solveBands returned no ds.%s.F.', sectors{k});
        end
        Fsec{k} = ds.(sectors{k}).F;
    end
    G = completeGap(Fsec, cfg.mechGap);

    r.status        = string(G.status);         % 'ok' | 'no_gap'
    r.gapSize       = G.gapSize;                % 0 when there is none
    r.gapFrac       = G.gapRat;
    r.fLo           = G.fLo;
    r.fHi           = G.fHi;
    r.fCeil         = G.fCeil;
    r.mechClipped   = double(G.clipped);
    r.mechTruncated = double(G.truncated);
    if strcmp(G.status, 'ok')
        r.midGap = G.midGap;                    % stays NaN for no_gap
    end
catch ME
    r.status = "failed:" + oneLine(ME.message);
    warning('fabtol_rib2:evalFailed', 'sample %d failed: %s', iSample, ME.message);
end
end

%% ========================================================================
function S = fabtolSummary(T, cfg, ft, nom, io)
%FABTOLSUMMARY  Spread of the figures of merit, yield, figures.
pert = cellstr(ft.perturb);
nomP  = cellfun(@(n) nom.(n), pert);                    % nominal of each perturbed name
bound = resolveBounds(ft, pert, nomP);                  % fractions (ft.boundAbs applied)

ref    = T(1, :);
mc     = T.sample > 0 & T.done;
isGap  = mc & T.status == "ok";
isNo   = mc & T.status == "no_gap";
isUnf  = mc & T.status == "unfab";
isFail = mc & startsWith(T.status, "failed");
solved = isGap | isNo;
nDef   = sum(solved | isUnf);           % samples with a definite outcome

GHz = 1e-9;
L = strings(0, 1);
L(end+1) = "==================== FABRICATION TOLERANCE: rib2 ====================";
if io.isDry
    L(end+1) = "*** SYNTHETIC: surrogate backend. NOT physics. ***";
end
L(end+1) = sprintf("design   %s: a %.1f, beamW %.1f, notchHx %.1f, notchHy %.1f, th %.1f nm", ...
    nom.label, nom.a*1e9, nom.beamW*1e9, nom.notchHx*1e9, nom.notchHy*1e9, nom.th*1e9);
L(end+1) = sprintf("box      %s; %d levels each, %s weights, seed %d", ...
    strjoin(compose('%s +-%.3g%% (+-%.3g nm)', string(pert(:)), 100*bound(:), ...
    1e9*bound(:).*nomP(:)), ', '), ft.nLevels, ft.weights, ft.seed);
for c = 1:size(ft.corr, 1)
    da = T{T.sample > 0, "d_" + string(ft.corr{c, 1})};
    db = T{T.sample > 0, "d_" + string(ft.corr{c, 2})};
    rr = corrcoef(da, db);
    L(end+1) = sprintf("corr     %s ~ %s: rho %+.2f requested (copula), %+.2f realized", ...
        ft.corr{c, 1}, ft.corr{c, 2}, ft.corr{c, 3}, rr(1, 2)); %#ok<AGROW>
end
L(end+1) = sprintf("nominal  status %s: midGap %.4f GHz, gapSize %.4f GHz (gapFrac %.4f)", ...
    ref.status, ref.midGap*GHz, ref.gapSize*GHz, ref.gapFrac);
L(end+1) = sprintf("samples  %d drawn, %d done: %d with a gap, %d no_gap, %d unfab, %d failed", ...
    ft.nSamples, sum(mc), sum(isGap), sum(isNo), sum(isUnf), sum(isFail));
if any(mc & T.mechClipped == 1)
    L(end+1) = sprintf("WARNING  %d gaps are clipped at the band ceiling: raise cfg.nbands.", ...
        sum(mc & T.mechClipped == 1));
end

% --- spread -------------------------------------------------------------------
rows = { ...
    'midGap [GHz]',          T.midGap(isGap)*GHz,   ref.midGap*GHz; ...
    'gapSize [GHz]',         T.gapSize(isGap)*GHz,  ref.gapSize*GHz; ...
    'gapSize, no gap = 0',   T.gapSize(solved)*GHz, ref.gapSize*GHz; ...
    'gapFrac [%]',           T.gapFrac(isGap)*100,  ref.gapFrac*100};
if ft.doOptics
    optOK = mc & T.optStatus == "ok";
    rows = [rows; { ...
        'optical R',         T.R(optOK),            ref.R; ...
        'optical clearance m', T.m(optOK),          ref.m}];
end
L(end+1) = "";
L(end+1) = "SPREAD (midGap, gapSize, gapFrac: samples WITH a gap only)";
L(end+1) = sprintf("  %-20s %4s %9s %9s %9s %9s %9s %9s %9s %9s %8s %8s", "", "n", ...
    "nominal", "mean", "std", "min", "p5", "p50", "p95", "max", "std/nom", "shift");
S.stats = struct();
for k = 1:size(rows, 1)
    st = spreadOf(rows{k, 2}, rows{k, 3});
    S.stats.(matlab.lang.makeValidName(rows{k, 1})) = st;
    L(end+1) = sprintf("  %-20s %4d %9.4f %9.4f %9.4f %9.4f %9.4f %9.4f %9.4f %9.4f %7.2f%% %+7.2f%%", ...
        rows{k, 1}, st.n, st.nominal, st.mean, st.std, st.min, st.p5, st.p50, st.p95, ...
        st.max, 100*st.relStd, 100*st.relShift); %#ok<AGROW>
end
L(end+1) = "  std/nom = std/|nominal|;  shift = (mean - nominal)/|nominal|";

% --- yield ----------------------------------------------------------------------
fab     = T.fabOK;
passGap = isGap & fab;
passSz  = passGap & T.gapSize >= ft.minGapSize;
passMid = passGap & T.midGap >= ft.midGapBand(1) & T.midGap <= ft.midGapBand(2);
passTgt = passGap & T.fLo <= cfg.targetFreq & T.fHi >= cfg.targetFreq;   % target in [fLo, fHi]
crit = { ...
    'fabricable',                                         (solved | isUnf) & fab; ...
    'complete gap present',                               passGap; ...
    sprintf('gapSize >= %.3g GHz', ft.minGapSize*GHz),    passSz; ...
    sprintf('midGap in [%.3g, %.3g] GHz', ft.midGapBand*GHz), passMid; ...
    'gapSize AND midGap criteria',                        passSz & passMid; ...
    sprintf('target %.2f GHz inside the gap', cfg.targetFreq*GHz), passTgt};
L(end+1) = "";
L(end+1) = sprintf("YIELD (of the %d samples with a definite outcome; failed solves excluded)", nDef);
S.yield = struct('name', {}, 'count', {}, 'fraction', {}, 'stdErr', {});
for k = 1:size(crit, 1)
    c  = sum(crit{k, 2});
    p  = c / max(nDef, 1);
    se = sqrt(p*(1 - p)/max(nDef, 1));
    S.yield(k) = struct('name', crit{k, 1}, 'count', c, 'fraction', p, 'stdErr', se);
    L(end+1) = sprintf("  %-32s %4d / %-4d = %5.1f %% (+-%.1f)", crit{k, 1}, c, nDef, ...
        100*p, 100*se); %#ok<AGROW>
end

L(end+1) = "";
if io.isDry
    L(end+1) = "*** SYNTHETIC: surrogate backend. NOT physics. ***";
end
L(end+1) = sprintf("log -> %s", io.logPath);

fprintf('\n%s\n', strjoin(L, newline));
S.text = L;  S.nominal = ref;  S.isSynthetic = io.isDry;
S.counts = struct('done', sum(mc), 'gap', sum(isGap), 'noGap', sum(isNo), ...
    'unfab', sum(isUnf), 'failed', sum(isFail));
try
    fid = fopen(io.summaryTxt, 'w');
    fprintf(fid, '%s\n', L);
    fclose(fid);
    save(io.summaryMat, 'S', 'T', 'cfg', 'ft', 'nom');
catch ME
    warning('fabtol_rib2:saveFailed', 'Could not save the summary: %s', ME.message);
end
if ft.savePlots
    try
        plotFabTol(T, cfg, ft, io, isGap, isNo, pert, passTgt, nDef);
    catch ME
        warning('fabtol_rib2:plotFailed', 'Figures not made: %s', ME.message);
    end
end
end

%% ========================================================================
function plotFabTol(T, cfg, ft, io, isGap, isNo, pert, inTgt, nDef)
%PLOTFABTOL  Histograms of the two FOMs, FOM-vs-deviation scatter plots and
%   the gap map (gapSize against midGap). inTgt marks the samples whose gap
%   holds cfg.targetFreq; nDef is the yield denominator of fabtolSummary.
GHz = 1e-9;
ref = T(1, :);
tag = '';
if io.isDry, tag = '  [SYNTHETIC - not physics]'; end
nP  = numel(pert);

% ---- histograms ----
fig = figure('Name', 'fabtol_rib2 histograms', 'Color', 'w', 'Position', [100 100 1000 420]);
tl  = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl);
histogram(ax, T.midGap(isGap)*GHz, 'FaceColor', [0.20 0.45 0.70]);  hold(ax, 'on');
markX(ax, ref.midGap*GHz, 'k-', 'nominal');
markX(ax, ft.midGapBand(1)*GHz, 'r--', 'band');
markX(ax, ft.midGapBand(2)*GHz, 'r--', '');
xlabel(ax, 'mid-gap frequency (GHz)');  ylabel(ax, 'samples');
title(ax, sprintf('midGap, %d samples with a gap', sum(isGap)));
ax = nexttile(tl);
histogram(ax, T.gapSize(isGap | isNo)*GHz, 'FaceColor', [0.85 0.50 0.15]);  hold(ax, 'on');
markX(ax, ref.gapSize*GHz, 'k-', 'nominal');
markX(ax, ft.minGapSize*GHz, 'r--', 'min');
xlabel(ax, 'gap size (GHz)');  ylabel(ax, 'samples');
title(ax, sprintf('gapSize, %d solved (%d without a gap = 0)', sum(isGap | isNo), sum(isNo)));
title(tl, ['rib2 fabrication tolerance', tag]);
savePng(fig, io.histPng);

% ---- scatter: FOM against each deviation ----
fig = figure('Name', 'fabtol_rib2 scatter', 'Color', 'w', ...
    'Position', [100 100 280*nP + 80, 620]);
tl  = tiledlayout(fig, 2, nP, 'TileSpacing', 'compact', 'Padding', 'compact');
foms = {'midGap', 'gapSize'};
labs = {'midGap (GHz)', 'gapSize (GHz)'};
for f = 1:2
    for j = 1:nP
        ax = nexttile(tl);
        d  = 100*T.(['d_', pert{j}]);
        scatter(ax, d(isGap), T.(foms{f})(isGap)*GHz, 18, [0.20 0.45 0.70], 'filled');
        hold(ax, 'on');
        if f == 2 && any(isNo)
            scatter(ax, d(isNo), zeros(sum(isNo), 1), 28, [0.8 0.1 0.1], 'x');
        end
        plot(ax, 0, ref.(foms{f})*GHz, 'p', 'MarkerSize', 11, ...
            'MarkerFaceColor', [1 0.85 0], 'MarkerEdgeColor', 'k');
        grid(ax, 'on');
        xlabel(ax, sprintf('\\Delta %s (%%)', pert{j}));
        if j == 1, ylabel(ax, labs{f}); end
    end
end
title(tl, ['rib2 fabrication tolerance: dots = samples, star = nominal, ', ...
    'x = no gap', tag]);
savePng(fig, io.scatterPng);

% ---- gap map: gap size against mid-gap frequency ----
% The gap [fLo, fHi] holds the target exactly when gapSize >= 2*|midGap - target|
% (midGap = (fLo + fHi)/2, gapSize = fHi - fLo): the shaded wedge.
f0    = cfg.targetFreq*GHz;
isOut = isGap & T.fabOK & ~inTgt;       % a gap, but the target is outside it
isBad = isGap & ~T.fabOK;               % only with ft.skipUnfab = false
nNo   = sum(isNo);
nUnf  = nDef - sum(isGap) - nNo;        % unfab samples that were not solved
fig = figure('Name', 'fabtol_rib2 gap map', 'Color', 'w', 'Position', [100 100 780 640]);
ax  = axes(fig);  hold(ax, 'on');
hOut = scatter(ax, T.midGap(isOut)*GHz, T.gapSize(isOut)*GHz, 32, [0.60 0.60 0.60], 'filled');
hIn  = scatter(ax, T.midGap(inTgt)*GHz, T.gapSize(inTgt)*GHz, 46, [0.15 0.65 0.30], ...
    'filled', 'MarkerEdgeColor', 'k');
h   = [hIn, hOut];                      % explicit handles: empty groups stay listed
lab = {sprintf('target in gap: %d / %d = %.1f %%', sum(inTgt), nDef, ...
           100*sum(inTgt)/max(nDef, 1)), ...
       sprintf('target outside gap: %d', sum(isOut))};
if any(isBad)
    h(end+1)   = scatter(ax, T.midGap(isBad)*GHz, T.gapSize(isBad)*GHz, 36, ...
        [0.8 0.1 0.1], 'x', 'LineWidth', 1.2);
    lab{end+1} = sprintf('gap, but not fabricable: %d', sum(isBad));
end
if ref.status == "ok"
    inOut = 'outside';
    if ref.fabOK && ref.fLo <= cfg.targetFreq && ref.fHi >= cfg.targetFreq
        inOut = 'in';
    end
    h(end+1)   = plot(ax, ref.midGap*GHz, ref.gapSize*GHz, 'p', 'MarkerSize', 14, ...
        'MarkerFaceColor', [1 0.85 0], 'MarkerEdgeColor', 'k', 'LineStyle', 'none');
    lab{end+1} = sprintf('nominal (target %s gap)', inOut);
end
% Axis limits from the data (the target is always in view), then the wedge.
xData = [T.midGap(isGap); ref.midGap; cfg.targetFreq]*GHz;
xData = xData(isfinite(xData));
yData = [T.gapSize(isGap); ref.gapSize]*GHz;
yData = yData(isfinite(yData) & yData > 0);
padX  = max(0.08*(max(xData) - min(xData)), 0.05);
xl    = [min(xData) - padX, max(xData) + padX];
yTop  = 1;                              % no gap at all: an empty 0 ... 1 GHz frame
if ~isempty(yData), yTop = 1.1*max(yData); end
xx = unique([linspace(xl(1), xl(2), 201), f0]);
yy = min(2*abs(xx - f0), yTop);
h(end+1)   = patch(ax, [xx, fliplr(xx)], [yy, yTop*ones(size(xx))], [0.15 0.65 0.30], ...
    'FaceAlpha', 0.10, 'EdgeColor', 'none');
lab{end+1} = 'gap contains the target: gapSize \geq 2|midGap - target|';
uistack(h(end), 'bottom');
markX(ax, f0, 'k--', sprintf('target %.4g GHz', f0));
xlim(ax, xl);  ylim(ax, [0 yTop]);
grid(ax, 'on');  box(ax, 'on');
xlabel(ax, 'mid-gap frequency (GHz)');  ylabel(ax, 'gap size (GHz)');
title(ax, {['rib2 fabrication tolerance: gap size against mid-gap', tag], ...
    sprintf('%d samples with a gap; not shown: %d no gap, %d unfab', sum(isGap), nNo, nUnf)});
legend(ax, h, lab, 'Location', 'southoutside');
savePng(fig, io.gapMapPng);
end

%% ========================================================================
function markX(ax, x, spec, label)
if ~isfinite(x), return; end
if isempty(label)
    xline(ax, x, spec, 'LineWidth', 1.2);
else
    xline(ax, x, spec, label, 'LineWidth', 1.2, 'LabelVerticalAlignment', 'top');
end
end

%% ========================================================================
function savePng(fig, path)
%SAVEPNG  Light theme first: the PNG must not inherit a dark desktop theme.
try
    theme(fig, 'light');                % R2025a+
catch
end
set(findall(fig, 'Type', 'axes'), 'Toolbar', []);     % keep it out of the PNG
drawnow;
exportgraphics(fig, path, 'Resolution', 200);
fprintf('figure -> %s\n', path);
end

%% ========================================================================
function st = spreadOf(v, nominal)
%SPREADOF  Descriptive statistics of a sample (NaN-free subset).
v = v(isfinite(v));
st.n = numel(v);
st.nominal = nominal;
if isempty(v)
    [st.mean, st.std, st.min, st.p5, st.p50, st.p95, st.max] = deal(NaN);
else
    st.mean = mean(v);   st.std = std(v);
    st.min  = min(v);    st.max = max(v);
    st.p5   = pctile(v, 5);  st.p50 = pctile(v, 50);  st.p95 = pctile(v, 95);
end
if isfinite(nominal) && nominal ~= 0
    st.relStd   = st.std / abs(nominal);
    st.relShift = (st.mean - nominal) / abs(nominal);
else                                    % no nominal value to refer to
    st.relStd   = NaN;
    st.relShift = NaN;
end
end

%% ========================================================================
function q = pctile(v, p)
%PCTILE  Percentile by linear interpolation between order statistics
%   (position 1 + (n-1)*p/100). No toolbox.
v   = sort(v(:));
pos = 1 + (numel(v) - 1)*p/100;
lo  = floor(pos);
hi  = ceil(pos);
q   = v(lo) + (v(hi) - v(lo))*(pos - lo);
end

%% ========================================================================
function bound = resolveBounds(ft, pert, nomP)
%RESOLVEBOUNDS  +-fraction of nominal for each perturbed name: ft.bound, with
%   ft.boundAbs.<name> (metres) taking precedence where it is set.
nP    = numel(pert);
bound = ft.bound(:).';
if isscalar(bound), bound = repmat(bound, 1, nP); end
validateattributes(bound, {'numeric'}, {'numel', nP, 'real', 'positive', '<', 1}, ...
    'fabtol_rib2', 'ft.bound');
if isfield(ft, 'boundAbs') && ~isempty(ft.boundAbs)
    absNames = fieldnames(ft.boundAbs);
    for k = 1:numel(absNames)
        j = find(strcmp(pert, absNames{k}));
        if isempty(j)
            warning('fabtol_rib2:boundAbsUnused', ...
                'ft.boundAbs.%s is ignored: %s is not in ft.perturb.', absNames{k}, absNames{k});
            continue;
        end
        b = ft.boundAbs.(absNames{k});
        validateattributes(b, {'numeric'}, {'scalar', 'real', 'positive'}, ...
            'fabtol_rib2', ['ft.boundAbs.', absNames{k}]);
        bound(j) = b / nomP(j);
    end
end
if any(bound >= 1)
    error('fabtol_rib2:boundTooLarge', ...
        'A bound reaches 100 %% of its nominal (%s).', strjoin(pert(bound >= 1), ', '));
end
end

%% ========================================================================
function R = corrFactor(ft, pert)
%CORRFACTOR  Upper Cholesky factor of the copula correlation matrix built from
%   ft.corr rows {nameA, nameB, rho}; identity when ft.corr is empty.
nP = numel(pert);
C  = eye(nP);
if isfield(ft, 'corr') && ~isempty(ft.corr)
    if ~iscell(ft.corr) || size(ft.corr, 2) ~= 3
        error('fabtol_rib2:badCorr', 'ft.corr must be an n x 3 cell {nameA, nameB, rho; ...}.');
    end
    for c = 1:size(ft.corr, 1)
        ja = find(strcmp(pert, ft.corr{c, 1}));
        jb = find(strcmp(pert, ft.corr{c, 2}));
        rho = ft.corr{c, 3};
        if isempty(ja) || isempty(jb) || ja == jb
            error('fabtol_rib2:badCorr', ...
                'ft.corr row %d: both names must be distinct entries of ft.perturb.', c);
        end
        validateattributes(rho, {'numeric'}, {'scalar', 'real', '>=', -1, '<=', 1}, ...
            'fabtol_rib2', 'ft.corr rho');
        C(ja, jb) = rho;  C(jb, ja) = rho;
    end
end
% A rho of +-1 (or an inconsistent set) is only positive SEMI-definite: nudge
% the diagonal so chol works; the realized correlation is printed anyway.
[R, p] = chol(C);
if p > 0
    [V, E] = eig((C + C.')/2);
    C = V * diag(max(diag(E), 1e-10)) * V.';
    d = sqrt(diag(C));
    C = C ./ (d * d.');
    R = chol(C + 1e-12*eye(nP));
end
end

%% ========================================================================
function names = resultNames()
names = fieldnames(blankResult()).';
end

%% ========================================================================
function r = blankResult()
%BLANKRESULT  One sample's result columns, all "not available".
r.fabOK         = false;
r.fabMargin     = NaN;      % m, worst slack of the minFeature / tip-radius rules
r.status        = "";
r.midGap        = NaN;      % Hz, NaN unless status is 'ok'
r.gapSize       = NaN;      % Hz, 0 for no_gap
r.gapFrac       = NaN;
r.fLo           = NaN;
r.fHi           = NaN;
r.fCeil         = NaN;      % Hz, highest frequency the nbands bands certify
r.mechClipped   = NaN;      % 1 = the gap was cut at fCeil (raise cfg.nbands)
r.mechTruncated = NaN;      % 1 = fCeil below the top of cfg.mechGap.fWindow
r.R             = NaN;
r.m             = NaN;
r.f1            = NaN;
r.f2            = NaN;
r.optStatus     = "not_run";
r.tEval         = NaN;      % s
r.dupOf         = NaN;      % sample whose result was reused (same grid point)
end

%% ========================================================================
function T = blankTable(X, names, pert, pertCol)
n = size(X, 1);
T = table((0:n-1).', 'VariableNames', {'sample'});
for k = 1:numel(names)
    T.(names{k}) = X(:, k);                             % metres
end
for j = 1:numel(pert)
    T.(['d_', pert{j}]) = X(:, pertCol(j)) / X(1, pertCol(j)) - 1;   % fraction
end
r  = blankResult();
fn = fieldnames(r);
for k = 1:numel(fn)
    T.(fn{k}) = repmat(r.(fn{k}), n, 1);
end
T.done = false(n, 1);
end

%% ========================================================================
function saveCheckpoint(statePath, T, plan, cfg, ft, nom)
%SAVECHECKPOINT  Write to a temporary file first: an interrupted save must not
%   destroy the previous checkpoint.
try
    tmp = [statePath, '.tmp.mat'];
    save(tmp, 'T', 'plan', 'cfg', 'ft', 'nom');
    movefile(tmp, statePath, 'f');
catch ME
    warning('fabtol_rib2:checkpointFailed', 'Checkpoint not written: %s', ME.message);
end
end

%% ========================================================================
function writeLogHeader(logPath, names, pert)
fid = fopen(logPath, 'w');
if fid < 0
    error('fabtol_rib2:noLog', 'Cannot write %s', logPath);
end
fprintf(fid, 'sample\t%s\t%s', strjoin(strcat(names, '_nm'), sprintf('\t')), ...
    strjoin(strcat('d_', pert, '_pct'), sprintf('\t')));
fprintf(fid, ['\tfabOK\tfabMargin_nm\tstatus\tmidGap_Hz\tgapSize_Hz\tgapFrac\tfLo_Hz\tfHi_Hz', ...
    '\tmechCeil_Hz\tmechClipped\tmechTruncated\tR\tm\tf1_Hz\tf2_Hz\toptStatus\ttEval_s\tdupOf\n']);
fclose(fid);
end

%% ========================================================================
function appendLogRow(logPath, t, names, pert)
%APPENDLOGROW  Opened and closed per row, so the log survives a crash. A
%   retried sample is appended again: the LAST row of a sample is the valid one.
try
    fid = fopen(logPath, 'a');
    if fid < 0, return; end
    fprintf(fid, '%d', t.sample);
    fprintf(fid, '\t%.4f', t{1, names}*1e9);
    fprintf(fid, '\t%+.4f', 100*t{1, strcat('d_', pert)});
    fprintf(fid, '\t%d\t%.4f\t%s\t%.6e\t%.6e\t%.6e\t%.6e\t%.6e\t%.6e\t%g\t%g', ...
        t.fabOK, t.fabMargin*1e9, t.status, t.midGap, t.gapSize, t.gapFrac, ...
        t.fLo, t.fHi, t.fCeil, t.mechClipped, t.mechTruncated);
    fprintf(fid, '\t%.6g\t%.6g\t%.6e\t%.6e\t%s\t%.1f\t%g\n', ...
        t.R, t.m, t.f1, t.f2, t.optStatus, t.tEval, t.dupOf);
    fclose(fid);
catch
    % Logging must never abort a run that is COMSOL-hours deep.
end
end

%% ========================================================================
function printSample(t, N, pert, ft, isDry)
dev = cell(1, numel(pert));
for j = 1:numel(pert)
    dev{j} = sprintf('%s %+.1f%%', pert{j}, 100*t.(['d_', pert{j}]));
end
if t.sample == 0
    head = '  nominal      ';
else
    head = sprintf('  sample %3d/%-3d', t.sample, N);
end
txt = sprintf('%s: %s -> midGap %.3f GHz  gap %.3f GHz  [%s]', head, ...
    strjoin(dev, '  '), t.midGap*1e-9, t.gapSize*1e-9, t.status);
if ft.doOptics && t.status ~= "unfab"
    txt = sprintf('%s  R=%.3g m=%+.3f [opt %s]', txt, t.R, t.m, t.optStatus);
end
if ~isnan(t.dupOf)
    txt = sprintf('%s  (= sample %d)', txt, t.dupOf);
elseif ~isDry
    txt = sprintf('%s  %.1f min', txt, t.tEval/60);
end
if isDry, txt = [txt, '  [SYNTHETIC]']; end
fprintf('%s\n', txt);
end

%% ========================================================================
function checkNominal(t, nom, isDry, io)
%CHECKNOMINAL  The reference must solve; in a real run it must also reproduce
%   the optimizer's log (same model settings as bayesopt_rib2.m).
if startsWith(t.status, "failed")
    error('fabtol_rib2:nominalFailed', ...
        ['The NOMINAL design failed (%s). Nothing else was solved. Fix it, then ', ...
         'rerun (ft.resumeFrom = ''%s'' retries it).'], t.status, io.rootLoc);
end
if t.status ~= "ok"
    warning('fabtol_rib2:nominalNoGap', ...
        'The nominal design has status "%s": std/nominal and the shifts are NaN.', t.status);
end
if isDry || ~isfield(nom, 'expect') || isempty(nom.expect) || t.status ~= "ok"
    return;
end
got  = [t.midGap, t.gapSize];
want = [nom.expect.midGap, nom.expect.gapSize];
if any(abs(got - want) > 0.01*want)
    warning('fabtol_rib2:nominalMismatch', ...
        ['Nominal: midGap %.4f GHz, gapSize %.4f GHz, but nom.expect says %.4f and ', ...
         '%.4f GHz. The model settings (rxtal, nbands, kpts, meshSize, fWindow) ', ...
         'differ from the run the design came from.'], got*1e-9, want*1e-9);
else
    fprintf('  nominal reproduces nom.expect within 1 %%.\n');
end
end

%% ========================================================================
function d = freshFolder(base)
%FRESHFOLDER  A folder name that does not exist yet (solveBands skips the solve
%   when <datLoc><fileBase>_bds.mat is already there). Not created here.
d = base;
k = 1;
while exist(d, 'dir')
    k = k + 1;
    d = sprintf('%s_try%d', base, k);
end
d = [d, filesep];
end

%% ========================================================================
function removeStrayBackslashDir(datLoc)
%REMOVESTRAYBACKSLASHDIR  As in bayesoptUnitCell: solveBands appends a literal
%   '\' to datLoc, which off Windows makes an empty sub-folder named '\'.
if ispc, return; end
stray = [datLoc, '\'];
if exist(stray, 'dir')
    try
        rmdir(stray);
    catch
    end
end
end

%% ========================================================================
function s = oneLine(msg)
%ONELINE  An error message fit for one tab-separated log cell.
s = strtrim(regexprep(char(msg), '\s+', ' '));
if numel(s) > 200, s = [s(1:197), '...']; end
s = string(s);
end

%% ========================================================================
function s = onOff(tf)
if tf, s = 'on'; else, s = 'off'; end
end

%% ========================================================================
function ds = synthBands(P, cfg, A)
%SYNTHBANDS  NOT PHYSICS. The synthetic two-sector band structure of
%   bayesoptUnitCell/synthBands (a local function there, so repeated here):
%   adapter.surrogate gives a centre and a relative gap, completeGap then has
%   real work to do.
[fCentre, gapFrac] = A.surrogate(P, cfg);
k_norm  = linspace(0, 1, cfg.kpts + 1).';
ds.sym  = makeSector(k_norm, cfg.nbands, fCentre, gapFrac, 0);
ds.asym = makeSector(k_norm, cfg.nbands, fCentre, gapFrac - 0.02, 0.02);
ds.isSynthetic = true;
end

%% ========================================================================
function sec = makeSector(k_norm, nb, fCentre, gapFrac, offset)
fC = fCentre * (1 + offset);
if gapFrac > 0
    fLow  = fC * (1 - gapFrac/2);
    fHigh = fC * (1 + gapFrac/2);
else
    fLow  = fC;
    fHigh = 0.97 * fC;
end
nLow   = max(1, floor(nb/2));
nUp    = nb - nLow;
ramp   = (1 - cos(pi*k_norm))/2;
span   = 1.6;
spread = 0.8;
F = zeros(numel(k_norm), nb);
for m = 1:nLow
    F(:, m) = fLow * ((m-1) + span*ramp) / (nLow - 1 + span);
end
for j = 1:nUp
    F(:, nLow + j) = fHigh * (1 + spread * ((j-1) + span*ramp) / (nUp - 1 + span));
end
sec.F      = F;
sec.k_norm = k_norm;
end
