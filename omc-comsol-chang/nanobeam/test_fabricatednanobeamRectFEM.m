% front panel script for nanobeam FEM simulations (example for rect cross-section, beam-hole geometry)



clear all; close all; clc

%% geometry parameters
% unit cell params
P.xsect = 'isoFit';                       % beam cross sectional shape - 'tri' or 'rect' or 'isoFit'
P.celltype = 'hole';                    % specify what type of unit cells we are simulating
P.beamMat = 'diamond';                  % beam material name
P.anisoMat = 1;

P.a = 616e-9;                           % nominal lattice constant
P.w = 562e-9;                           % beam width
P.theta = 45;                           % etch angle in degrees (no effect for rect cross section)
P.th = 218e-9+(P.w/2)/sqrt(3);                          % beam thickness
P.hx = 220e-9;                          % nominal hole height (along x-axis)
P.hy = 300e-9;                          % nominal hole width (along y-axis)
% fit the sem of the fabricated omc
% hole params for symmetric cavity / right half of asymmetric cavity
P.nholes = 18;                          % # holes in 1/2 beam length
P.ndef = 6;                             % # of holes in 1/2 defect region
P.maxdef = 0.15;                     % defect percentage
P.oblong = 0.7265;                      % oblong parameter (zero if holes are not changed)

%% manual geometry from SEM measurements (omc_01, Fiji/ImageJ analysis)
% Holes 1-10 measured left-to-right in the defect region.
% Angle ~90 deg means Major axis is vertical (across beam = hy); Minor is along beam = hx.
% Set pxScale from your SEM scale bar calibration [m/px].
pxScale = 1.0e-9;           % [m/px] — CALIBRATE from SEM scale bar

% Right-half defect holes, inner->outer (SEM holes 6->10)
hx_sem = [209.655, 212.680, 215.132, 218.526, 220.841, 223.267] * pxScale;  % Minor (along beam)
hy_sem = [240.436, 245.413, 254.202, 269.321, 285.028, 296.428] * pxScale;  % Major (across width)
a_sem  = [527, 537, 558, 579, 599, 613] * pxScale;  % center-to-center spacings
P.ndef = length(hx_sem);       

% Nominal mirror cells appended after measured defect region
n_mir   = 18;
hx_mir  = P.hx * ones(1, n_mir);
hy_mir  = P.hy * ones(1, n_mir);
a_mir   = P.a  * ones(1, n_mir);

% Assemble full half-beam arrays (inner->outer, column vectors)
P.useManualGeom = 0;        % bypass taper formula; use arrays below directly
P.hx_hole = [hx_sem, hx_mir]';
P.hy_hole = [hy_sem, hy_mir]';
P.a_hole  = [a_sem,  a_mir ]';
P.nholes  = numel(P.hx_hole);  % total holes per half

% cavity taper params
P.useManualDefect = 0;                  % 1 to specify defect-center dims directly
P.holeatctr = 1;                        % 1/0 for hole/dielectric in middle
P.taperFunc = 'cubic';                  % linear/cubic/quadratic taper function to center hole in cavity
% P.taperTo = 'custom';                 % taper to custom hole in center of cavity; disable for taper to maxdef
% P.a_ctr = 392e-9;                     % for taperTo = 'custom': lattice constant of center hole
% P.hx_ctr = 189e-9;                    % for taperTo = 'custom': hole height of center hole
% P.hy_ctr = 177e-9;                    % for taperTo = 'custom': hole width of center hole
% P.cavlen = 0e-9;                      % custom cavity length between two center holes; disable if not used

% end waveguide mirror taper params
P.wvgmir = 0;                           % no. of mirrors in end waveguide mirror taper
P.wgmTaper.func = 'cubic';              % taper function - linear, quadratic, cubic
P.wgmTaper.endtype = 'custom';          % taper to custom, maxdef, zero (or '') end hole
P.wgmTaper.a_end = 650e-9;              % for endtype = 'custom': lattice constant of end hole
P.wgmTaper.hx_end = 343e-9;             % for endtype = 'custom': hole height of end hole
P.wgmTaper.hy_end = 300e-9;             % for endtype = 'custom': hole width of end hole
% P.wgmTaper.maxdef_end = 0.094932;     % defect percentage - for endtype = 'maxdef'
% P.wgmTaper.oblong_end = 2.9172;       % oblong parameter (zero if holes are not changed) - for endtype = 'maxdef'

% asymmetric cavity - specify param data struct P.PL with similar fields to
% P, for left half of asymmetric cavity
P.asymCav = 1;                          % 1 to enable asymmetric cavity
if P.asymCav
    P.PL = P;                           % inherits useManualGeom=1, wgmTaper, holeatctr, etc.
    P.PL.wvgmir = 5;                    % 5 end-taper holes on left (weak) mirror
    nmirL = 7;                          % left mirror periods (weak side)
    P.PL.hx_hole = [hx_sem, P.hx * ones(1, nmirL)]';
    P.PL.hy_hole = [hy_sem, P.hy * ones(1, nmirL)]';
    P.PL.a_hole  = [a_sem,  P.a  * ones(1, nmirL)]';
    P.PL.nholes  = numel(P.PL.hx_hole); % = 13 core holes (6 SEM + 7 mirror); +5 wvgmir appended

    % manual end-taper holes — inner->outer (mirror-side first, beam-end last)
    % a_wvgmir = center-to-center spacing from previous hole [m]
    P.PL.useManualWvgMir = 1;
    P.PL.hx_wvgmir = [189.2, 155.5, 111.7, 42.6]* pxScale;   % <-- FILL IN: hole heights [m]
    P.PL.hy_wvgmir = [243.7, 191.0, 134.5, 46.7]* pxScale;   % <-- FILL IN: hole widths  [m]
    P.PL.a_wvgmir  = P.a  * ones(1, length(P.PL.hx_wvgmir));   % <-- FILL IN: lattice constants [m]
    P.PL.wvgmir = length(P.PL.hx_wvgmir);                    % end-taper holes on left (weak) mirror
end

P.lambda = 1550e-9;                     % target optical wavelength
P.nbeam = 2.386;                        % the refractive index of diamond at telecom

% Disorder
P.stdDev = [0,0];                       % standard deviation of hole dimensions (hh,hw)
P.stdDevPos = 0;                        % standard deviation of hole positions
P.asym = 0;                             % cross-section asymmetry (target y-offset in bottom apex position)

%% specify simulation/calculation/plot/save options
P.solveMech = 1;                        % 1 to solve for mechanics
P.solveOpt = 1;                         % 1 to solve for optics
P.calcG = 1*(P.solveMech && P.solveOpt);% 1 to calculate optomechanical coupling
P.calcS = 0*P.solveMech;                % 1 to calculate strain coupling
P.solveMechPML = 1;                     % 1 to solve for mechanical Q (future implementation)

% plotting & saving
P.plotgeom = 0;                         % 1 to plot the geometry

P.storeMPH = 0;                         % 1 to save COMSOL model file
P.plotMech = 1*P.solveMech;             % 1 to plot displacement and strain profiles
P.plotOpt = 1*P.solveOpt;               % 1 to plot E-field profiles
P.plotStrCpl = 1*P.calcS;               % 1 to plot strain coupling profile

%% mechanical simulation parameters 
% solid mechanics solver parameters
P.mevenx = 1*(1-P.asym);                           % +/-1 to find even/odd mode about x; 0 for fixed BC
P.meveny = 1;                           % +/-1 to find even/odd mode about y
P.mevenz = 1*(1-P.asym);                           % +/-1 to find even/odd mode about z
P.freq = 10e9;                           % target mechanical frequency
P.mneigs = 20;                          % # of eignevalues to find
P.mMesh = 1;                            % mesh quality for mechanical simulations
P.mAdjMesh = 1;                         % adjust mesh if DOFs exceed max_dof ( 1 = user/DOF-controlled path; 0 = pure physics-determined)
P.extractLocMechModes = 0;              % if we are filtering mode based on how confined they are

% rotate crystal orientation of elasticity matrix
% ccw rotation in deg from <100> inplane direction about <100> surface normal
P.rxtal = 45;
P.rxtalInFilename = 1;

%% optical simulation parameters
% rf module solver parameters
P.oevenx = (-1)^(P.holeatctr)*(1-P.asym);            % +/-1 to find even/odd optical mode about x (-1 == fundamental for hole in center)
P.oeveny = -1;                          % +/-1 to find even/odd optical mode about y (-1 == TE-like)
P.oevenz = 1*(1-P.asym);                           % +/-1 to find even/odd optical mode about z 
P.oneigs = 1;                           % # of eigenvalues to find
P.oMesh = 1;                            % mesh quality for optical simulations
P.oAdjMesh = 1;                         % adjust mesh if DOFs exceed max_dof
P.airrad = 2*P.lambda+P.w/2;            % radius of air cylinder surrounding nanobeam

%% OM coupling parameters
P.g0min = 1e3;                         % min g0 above which to save plots for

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

%% Mechanical PML simulation settings (future implementation)
P.PMLmesh = 3;
P.PMLmeshDiv = 20;
P.PMLLen = 10e-6;
P.PMLstr = 0.008;

%% Simulation settings/in
P.max_dof = 5e6;                        % max # of degrees of freedom

%% single run
% data location to save files in
currentDate = datestr(now,'mmddyyyy');
datLoc = [fullfile('.','test','1D_OMC_hole',currentDate),filesep];
[ds,model] = RunNanobeamFEM(P,datLoc);


% %% test the model building function 
% % import COMSOL class
% import com.comsol.model.*
% import com.comsol.model.util.*
% 
% ModelUtil.showProgress(true);
% 
% ModelUtil.clear();
% clear ds model
% 
% ds = [];
% model = [];
% 
% % create COMSOL model named 'model' from which COMSOL methods can be called, 
% % e.g. model.save
% model = ModelUtil.create('model');
% CreateNanobeamGeom(model, P);
% 
% mphlaunch