clear all; clc; close all;
clear P;

%% rib2 unit cell: mechanical band structure
% One period of a straight beam with a half-elliptical notch cut into each
% side wall, centred in the cell (the Python pipeline's celltype 'rib2',
% template python-scripts/comsol/omc_mechanical_livelink_rib2.m). Built by
% buildRib2UnitCell.m and dispatched from runBands.m for P.celltype = 'rib2'.
% The Floquet faces at x = +-a/2 cut only solid beam.
%
% Frame: x beam axis, y width, z thickness (the Python template has x
% thickness, z beam). Python name -> P field:
%   a -> P.a,  w -> P.beamW,  t -> P.th,  hx -> P.notchHx,  hy -> P.notchHy,
%   rxt -> P.rxtal (0 = beam along <100>).
% hx and hy are SEMI-axes, unlike P.hx / P.hy of celltype 'hole' (diameters).
%
% Any field left unset takes the default from rib2DefaultParams.m. The
% values below repeat those defaults (= the saved Python template cell).
P.xsect    = 'rect';
P.beamMat  = 'diamond';     % read by runBands before the builder runs
P.celltype = 'rib2';
P.a        = 575e-9;        % period along the beam (x)
P.beamW    = 750e-9;        % full outer width, tooth tip to tooth tip (y)
P.th       = 330e-9;        % slab thickness (z). Template value; the Python
                            % pipeline's default fixed_t is 250e-9.
P.notchHx  = 212e-9/2*1.1;        % notch semi-axis along x (opening 2*notchHx = 300 nm)
P.notchHy  = 495e-9/2*1.1;        % notch semi-axis along y = notch depth per wall
                            % -> core beamW - 2*notchHy = 200 nm,
                            %    tooth a - 2*notchHx    = 200 nm
P.minFeature = 40e-9;       % fabrication floor (bounds.yaml rib2); 0 = off


P.holeatedge  = 0;          % read by runBands before the builder runs; unused here
P.run_optical = 0;          % rib2 is mechanics only

P.kpts   = 10;              % no. of k-points, EXCLUDING gamma point
P.nbands = 12;              % no. of bands per symmetry sector

P.TwoSymPlanes  = 1;        % solve all four y/z symmetry sectors; ds.symy_symz
                            % is the even-even (breathing-like) family
P.zSymCondition = 1;        % used only when TwoSymPlanes = 0
P.solveasym     = 1;        % 1 to solve for antisymmetric bands
P.completeBandGaps = 1;     % 1 to plot complete bandgaps (across all symmetries)
P.plotgeom    = 1;          % 1 to plot the geometry
P.savedat     = 1;          % 1 to save data structures
P.savebndplot = 1;          % 1 to save bandstructure plot
P.saveplots   = 0;          % 1 to save displacement and strain profiles
P.saveMPH     = 0;
P.bandStruct_2D = 0;        % 0 to simulate 1D band structures

% To reproduce the Python template's two studies exactly ("mech sym" /
% "mech antisym": y = 0 Symmetry / Antisymmetry, full thickness, 12 eigs
% around 8 GHz), use instead:
%   P.TwoSymPlanes = 0; P.zSymCondition = 0; P.solveasym = 1;
%   P.mbevenz = 0; P.freq = 8e9; P.nbands = 12;
% ds.sym / ds.asym then correspond to the Python sym / antisym sectors.

%% mechanical simulation parameters
P.mbeveny  = 1;             % overwritten per sector by solveBands
P.mbevenz  = 1;             % overwritten per sector by solveBands (TwoSymPlanes = 1)
P.freq     = 0;             % eigenfrequency shift [Hz] - 0 for band structures
P.meshSize = 4;             % mesh quality for mechanical simulations
P.fixed_bc = 0;             % must be 0: free-standing beam (validateRib2Params)

P.anisoMat = 1;             % cubic diamond, LoadMaterialParams
P.rxtal    = 0;             % 0 = beam along <100> (= Python rxt = 0); 45 = <110>
P.max_dof  = 3e6;           % max # of degrees of freedom

% %% debugging the unit cell geometry (no solve)
% import com.comsol.model.*
% import com.comsol.model.util.*
% ModelUtil.showProgress(true);
% ModelUtil.clear();
% clear model
% model = ModelUtil.create('model');
% [model,P] = buildRib2UnitCell(model,P);
% fprintf('xEnd1 = [%s], xEnd2 = [%s], yEnd1 = [%s], zEnd = [%s], Zsym = [%s]\n', ...
%     num2str(P.xEnd1), num2str(P.xEnd2), num2str(P.yEnd1), num2str(P.zEnd), ...
%     num2str(P.bndSel.Zsym));
% mphlaunch(model);

%% Single solve
currentDate = datestr(now,'mmddyyyy');
P.datLoc = [fullfile('.','test','rib2UnitCell',currentDate),filesep];
bds = solveBands(P);
