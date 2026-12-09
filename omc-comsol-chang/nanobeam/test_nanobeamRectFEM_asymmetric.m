% front panel script for nanobeam FEM simulations: ASYMMETRIC-x hole OMC cavity
% (rect cross-section, celltype 'hole'). The number of mirror holes and the
% optional end waveguide-mirror taper differ on the left and right sides of
% the cavity. Based on test_nanobeamRectFEM.m, PML settings from
% test_nanobeamRectFEM_withPML.m.
%
% How the two sides are passed on (P.asymCav = 1):
%   P     = RIGHT half (+x side of the cavity centre)
%   P.PL  = LEFT half  (a copy of P with its own nholes / wvgmir / wgmTaper)
%   RunNanobeamFEM -> CreateNanobeamGeom_asym(P,P.PL): left beam end at x = 0,
%   cavity centre at x = P.beamLenHalfL, the shared centre hole (holeatctr = 1)
%   is drawn once. The full beam length is solved: no x symmetry plane.
%
% Hole counts per half (CreateNanobeamGeom.m):
%   nholes = ndef + (mirror holes); with holeatctr = 1 the centre hole is
%            hole #1 of BOTH halves and is one of the ndef defect holes
%   wvgmir = taper holes ADDED outside the nholes (not included in nholes)
%   holes on one side of the centre hole = ndef + MN + WN - holeatctr
%
% Run from the nanobeam folder (datLoc is relative to the current folder).

clear; close all; clc

%% ===== front panel: per-side hole counts =====
MN_R = 14;                              % # mirror holes, RIGHT of the defect
MN_L = 6;                               % # mirror holes, LEFT of the defect
WN_R = 0;                               % # waveguide-mirror taper holes at the RIGHT end (0 = none)
WN_L = 5;                               % # waveguide-mirror taper holes at the LEFT end (0 = none)

%% geometry parameters
% unit cell params (shared by both sides)
P.xsect = 'rect';                       % beam cross sectional shape - 'tri' or 'rect' or 'isoFit'
P.celltype = 'hole';                    % specify what type of unit cells we are simulating
P.beamMat = 'diamond';                  % beam material name
P.anisoMat = 1;

P.a = 515e-9;                           % nominal lattice constant
P.w = 750e-9;                           % beam width
P.theta = 45;                           % etch angle in degrees (no effect for rect cross section)
P.th = 330e-9;                          % beam thickness
P.hx = 210e-9;                          % nominal hole height (along x-axis)
P.hy = 490e-9;                          % nominal hole width (along y-axis)

% defect (cavity taper) params - shared by both sides so the halves meet at the centre
P.ndef = 4;                             % # of holes in 1/2 defect region (includes the centre hole)
P.maxdef = 0.18;                        % defect percentage
P.oblong = 1.34;                        % oblong parameter (zero if holes are not changed)

% cavity taper params
P.holeatctr = 1;                        % 1/0 for hole/dielectric in middle
P.taperFunc = 'cubic';                  % linear/cubic/quadratic taper function to center hole in cavity
% P.taperTo = 'custom';                 % taper to custom hole in center of cavity; disable for taper to maxdef
% P.a_ctr = 392e-9;                     % for taperTo = 'custom': lattice constant of center hole
% P.hx_ctr = 189e-9;                    % for taperTo = 'custom': hole height of center hole
% P.hy_ctr = 177e-9;                    % for taperTo = 'custom': hole width of center hole
% P.cavlen = 0e-9;                      % custom cavity length between two center holes; disable if not used

% manual defect unit cell (overrides maxdef/oblong for the cavity taper)
P.useManualDefect = 0;     % 1 to specify defect-center dims directly
% P.hxDef = 190e-9;        % hole height at cavity center
% P.hyDef = 300e-9;        % hole width at cavity center
% P.aDef  = 560e-9;        % lattice constant at center (defaults to P.a if absent)

% end waveguide mirror taper: RIGHT side (and the default for the left side)
% The WN holes go from the mirror hole to the end hole below; they are only
% built on a side whose WN is > 0.
P.wgmTaper.func = 'cubic';              % taper function - linear, quadratic, cubic
P.wgmTaper.endtype = 'custom';          % taper to custom, maxdef, zero (or '') end hole
P.wgmTaper.a_end = 650e-9;              % for endtype = 'custom': lattice constant of end hole
P.wgmTaper.hx_end = 343e-9;             % for endtype = 'custom': hole height of end hole
P.wgmTaper.hy_end = 300e-9;             % for endtype = 'custom': hole width of end hole
% P.wgmTaper.maxdef_end = 0.094932;     % defect percentage - for endtype = 'maxdef'
% P.wgmTaper.oblong_end = 2.9172;       % oblong parameter (zero if holes are not changed) - for endtype = 'maxdef'

% end waveguide mirror taper: LEFT side. Fields set here REPLACE the same
% field of P.wgmTaper for the left half; leave the struct empty to use the
% right-side settings on both sides.
wgmTaperL = struct();
% wgmTaperL.func = 'linear';
% wgmTaperL.a_end = 600e-9;
% wgmTaperL.hx_end = 300e-9;
% wgmTaperL.hy_end = 300e-9;

P.lambda = 1550e-9;                     % target optical wavelength
P.nbeam = 2.386;                        % the refractive index of diamond at telecom

% Disorder
P.stdDev = [0,0];                       % standard deviation of hole dimensions (hh,hw)
P.stdDevPos = 0;                        % standard deviation of hole positions
P.asym = 0;                             % cross-section asymmetry (target y-offset in bottom apex position)
                                        % (NOT the x asymmetry of this script; keep 0)

%% specify simulation/calculation/plot/save options
P.solveMech = 1;                        % 1 to solve for mechanics
P.solveOpt = 1;                         % 1 to solve for optics
P.calcG = 1*(P.solveMech && P.solveOpt);% 1 to calculate optomechanical coupling
P.calcS = 0*P.solveMech;                % 1 to calculate strain coupling
P.solveMechPML = 1;                     % 1: mechanical PML on BOTH beam ends -> radiation Q; 0: fixed ends
P.extractLocMechModes = 1;              % if we are filtering mode based on how confined they are
P.rethrowErrors = 1;                    % 1: stop on an error inside RunNanobeamFEM; 0: print it and go on

% plotting & saving
P.plotgeom = 0;                         % 1 to plot the geometry
P.storeMPH = 0;                         % 1 to save COMSOL model file
P.plotMech = 1*P.solveMech;             % 1 to plot displacement and strain profiles
P.plotOpt = 1*P.solveOpt;               % 1 to plot E-field profiles
P.plotStrCpl = 1*P.calcS;               % 1 to plot strain coupling profile
P.plotMechQ = 1*(P.solveMech && P.solveMechPML);  % 1 to plot mechanical Q vs frequency (PlotMechQvsFreq)

%% mechanical simulation parameters
% solid mechanics solver parameters
P.mevenx = 0;                           % MUST be 0: no x symmetry plane in the asymmetric cavity
P.meveny = 1;                           % +/-1 to find even/odd mode about y
P.mevenz = 1;                           % +/-1 to find even/odd mode about z (keep consistent with P.oevenz)
P.freq = 6e9;                           % target mechanical frequency
P.mneigs = 20;                          % # of eignevalues to find (full beam: both x parities come back)
P.mMesh = 1;                            % mesh quality for mechanical simulations
P.mAdjMesh = 1;                         % adjust mesh if DOFs exceed max_dof

% rotate crystal orientation of elasticity matrix
% ccw rotation in deg from <100> inplane direction about <100> surface normal
P.rxtal = 45;
P.rxtalInFilename = 1;

%% optical simulation parameters
% rf module solver parameters
P.oevenx = 0;                           % MUST be 0: no x symmetry plane in the asymmetric cavity
P.oeveny = -1;                          % +/-1 to find even/odd optical mode about y (-1 == TE-like)
P.oevenz = 1;                           % +/-1 to find even/odd optical mode about z (keep consistent with P.mevenz)
P.oneigs = 1;                           % # of eigenvalues to find (full beam: both x parities can come back)
P.oMesh = 3;                            % mesh quality for optical simulations
P.oAdjMesh = 1;                         % adjust mesh if DOFs exceed max_dof
P.airrad = 2*P.lambda+P.w/2;            % radius of air cylinder surrounding nanobeam
% P.oQmin = 1e3;                        % min optical Q for the "high-Q" list (default 1e4); the short-mirror
                                        % side loads the cavity, so the Q can be low
% P.gomOptMode = 'maxQ';                % optical solution used for g_OM when P.oneigs > 1 (default: solution 1)

%% OM coupling parameters
P.g0min = 80e3;                         % min g0 above which to save plots for
P.mQmin = 1e7;                          % min mechanical Q for the star in the Q-vs-frequency plot

%% SiV strain coupling: susceptibilities and positions
% specify SiV axis - [1 1 1],[-1 1 1],[-1 -1 1],[1 -1 1]
% for multiple axes, specify as arrays in cell
P.zSiV = {[1 1 1]};%,[-1 1 1],[-1 -1 1],[1 -1 1]};

% specify custom coordinates to plot at
P.xSlc = 0; % relative to center
P.ySlc = 0;
P.zSlc = 0;

% define aperture to run stats (min, max, mean, stddev) on strain coupling
P.LStats.xmin = []; % leave empty to define based on generated geometry
P.LStats.xmax = [];
P.LStats.ymin = 0;
P.LStats.ymax = 60e-9;
P.LStats.zmin = P.th/2-80e-9;   % z-coords relative to center of beam
P.LStats.zmax = P.th/2;

%% Mechanical PML simulation settings (used when P.solveMechPML = 1)
% P.PMLmesh = 5;                        % mesh quality of the PML domains; absent = same as the beam
P.PMLmeshDiv = 20;                      % (read only by the crossShield / holeRib2 builders)
P.PMLLen = 10e-6;                       % PML length at each beam end
P.PMLstr = 0.008;

%% Simulation settings/in
P.max_dof = 5e6;                        % max # of degrees of freedom

%% ===== assemble the two halves (no user input below this line) =====
% validate the per-side counts
cnt = struct('MN_R',MN_R,'MN_L',MN_L,'WN_R',WN_R,'WN_L',WN_L);
cntNames = fieldnames(cnt);
for ci = 1:numel(cntNames)
    validateattributes(cnt.(cntNames{ci}),{'numeric'}, ...
        {'scalar','integer','nonnegative'},mfilename,cntNames{ci});
end
validateattributes(P.ndef,{'numeric'},{'scalar','integer','positive'},mfilename,'P.ndef');
if P.ndef + min(MN_R,MN_L) < 2
    error('Each half needs at least 2 holes: P.ndef + MN must be >= 2 on both sides.');
end

% right half = P
P.asymCav = 1;                          % asymmetric cavity: P = right half, P.PL = left half
P.nholes = P.ndef + MN_R;               % # holes in the right half, without the taper holes
P.wvgmir = WN_R;                        % # taper holes at the right end

% the full beam is solved: there is no x symmetry plane
if P.mevenx ~= 0 || P.oevenx ~= 0
    warning('Asymmetric cavity: P.mevenx and P.oevenx are set to 0 (no x symmetry plane).');
    P.mevenx = 0;
    P.oevenx = 0;
end
% one z symmetry plane serves both physics when both are solved
if P.solveMech && P.solveOpt && abs(P.mevenz) ~= abs(P.oevenz)
    error('P.mevenz and P.oevenz must both be zero or both be nonzero.');
end

% left half = copy of P. Keep this AFTER every geometry field of P is set:
% P.PL = P copies P as it is at this line.
PL = P;
PL.nholes = P.ndef + MN_L;              % # holes in the left half, without the taper holes
PL.wvgmir = WN_L;                       % # taper holes at the left end
ovNames = fieldnames(wgmTaperL);
for oi = 1:numel(ovNames)
    PL.wgmTaper.(ovNames{oi}) = wgmTaperL.(ovNames{oi});
end
P.PL = PL;

% the two halves must have the same cross-section and defect
sameNames = {'xsect','a','w','th','hx','hy','ndef','maxdef','oblong','taperFunc','holeatctr'};
for si = 1:numel(sameNames)
    if ~isequal(P.(sameNames{si}),P.PL.(sameNames{si}))
        error('P.%s and P.PL.%s differ: the two halves would not meet at the cavity centre.', ...
            sameNames{si},sameNames{si});
    end
end

% dry run of the hole arrays (no COMSOL): fabrication checks fail here, before
% the model is built, and the per-side counts are read back from the geometry
Pchk = CreateNanobeamGeom_asym(P,P.PL);
xHole = Pchk.geom(:,3);
xCtr = Pchk.beamLenHalfL;               % cavity centre
tolX = 1e-3*P.a;
isNominal = abs(Pchk.geom(:,1)-P.hx) < 1e-15 & abs(Pchk.geom(:,2)-P.hy) < 1e-15;
nLeft = sum(xHole < xCtr - tolX);
nRight = sum(xHole > xCtr + tolX);
nMirL = sum(isNominal & xHole < xCtr - tolX);
nMirR = sum(isNominal & xHole > xCtr + tolX);
if nLeft ~= P.ndef + MN_L + WN_L - P.holeatctr || ...
   nRight ~= P.ndef + MN_R + WN_R - P.holeatctr
    error('Hole count in the generated geometry does not match MN/WN (left %d, right %d).', ...
        nLeft,nRight);
end

fprintf('\nAsymmetric hole cavity (holeatctr = %d, ndef = %d per half)\n',P.holeatctr,P.ndef);
fprintf('  side    mirror (MN)   taper (WN)   holes beside centre   nominal-size holes\n');
fprintf('  left    %6d        %6d        %8d             %8d\n',MN_L,WN_L,nLeft,nMirL);
fprintf('  right   %6d        %6d        %8d             %8d\n',MN_R,WN_R,nRight,nMirR);
fprintf('  total holes = %d, beam length = %.3f um, cavity centre at x = %.3f um\n', ...
    size(Pchk.geom,1),Pchk.beamLen*1e6,xCtr*1e6);
fprintf('  mech PML = %d, optics = %d\n\n',P.solveMechPML,P.solveOpt);
clear Pchk PL cnt cntNames ci ovNames oi sameNames si xHole isNominal

%% single run
% data location to save files in
currentDate = datestr(now,'mmddyyyy');
datLoc = [fullfile('.','test','1D_OMC_hole_asym',currentDate),filesep];
[ds,model] = RunNanobeamFEM(P,datLoc);

% mechanical Q vs frequency for all solved modes. Star: Q >= P.mQmin and
% |g0| >= P.g0min (Q alone when g_OM was not computed). Needs the PML.
if P.plotMechQ && P.solveMechPML && isstruct(ds) && isfield(ds,'mfem') && isfield(ds.mfem,'QAll')
    [figQ,passQ] = PlotMechQvsFreq(ds,'mQmin',P.mQmin,'g0min',P.g0min, ...
                                   'datLoc',datLoc,'savePlots',1);
end
% Re-plot from a saved result, no re-solve (the .mat holds ds):
%   S = load(fullfile(datLoc,'<fileBase>....mat'));
%   PlotMechQvsFreq(S.ds,'mQmin',P.mQmin,'g0min',P.g0min);

% %% debugging the cavity geometry (no solve)
% import com.comsol.model.*
% import com.comsol.model.util.*
% ModelUtil.clear(); clear model
% model = ModelUtil.create('model');
% P = CreateNanobeamGeom_asym(P,P.PL);
% PlotDefectCells(P);
% P = LoadMaterialParams(P);
% [model,P] = BuildNanobeamFEM(model,P);
% mphlaunch(model);
