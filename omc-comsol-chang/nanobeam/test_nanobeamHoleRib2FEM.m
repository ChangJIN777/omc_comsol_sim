% Front panel: holey 1D PhC cavity with rib2 phononic-shield sections
% (celltype 'holeRib2'; createHoleRib2Geom + buildHoleRib2Cavity, then the shared
% RunNanobeamFEM / SetupNanobeamFEM / SolveNanobeamFEM / CalcGOM).
% Device: comsol_templates/1D_PhC_cavity_withPhononicShield_pythonTemplate.ipynb,
% truncated at the outer strips (no tether, no fibre taper).

clear all; close all; clc

thisDir = fileparts(mfilename('fullpath'));
if isempty(thisDir), thisDir = pwd; end
addpath(fileparts(thisDir), '-end');    % root helpers; this folder's copies still win

stage = 'run';     % 'geom' = v0: tables + plot + COMSOL geometry, no solve
                    % 'run'  = v1/v2 through RunNanobeamFEM

%% geometry
P.celltype = 'holeRib2';
P.xsect    = 'rect';
P.beamMat  = 'diamond';
P.anisoMat = 1;
% ---- cavity (P.cav) ----
P.cav.a   = 515e-9; 
P.cav.hx  = 212e-9; 
P.cav.hy  = 495e-9;
P.cav.w   = 750e-9;
P.cav.maxdef =  0.1345;
P.cav.oblong =  1.77;
P.cav.TN  = 5;     % defect (taper) holes on EACH side of the centre hole
P.cav.MNL = 5;     % mirror holes, left of the defect
P.cav.MNR = 18;    % mirror holes, right of the defect
P.cav.WN  = 5;     % waveguide-coupler holes at the far left (sizes ramp from wgHoleMin to full size)
% ---- cavity-to-shield spacing (optional; absent = P.cav.a, as the notebook) ----
% Solid beam from the CENTRE of the outermost hole to the cavity block end, where
% the rib2 cells (or the width transition) start. Gap from the hole edge = cavBuf - hx/2.
P.lay.cavBufL = 2e-6;   % left side [m]  (outermost hole = first waveguide-coupler hole)
P.lay.cavBufR = 2e-6;   % right side [m] (outermost hole = last mirror hole)
P.cav.wgHoleMin = 140e-9; 
P.cav.wgLatPrefac = 500/515; 
% ---- no OMC cavity: shield-only device [stripL] [rib2L] [centre] [rib2R] [stripR] ----
% Uncomment to remove the cavity. Keep the line AFTER every P.cav.* line above
% (a later P.cav.TN = ... would silently turn P.cav back into a cavity). Needs
% P.solveOpt = 0 below (no optics / g_OM without a cavity). P.rib2L = [] or
% P.rib2R = [] may be combined with it (one shield + strips).
% P.cav = [];              % no OMC cavity: shields only
P.lay.centerLen = 40e-6;     % (in µm) plain beam between the two shields [m]; 0 = they butt. x = 0 is its midpoint
P.lay.centerW   = [];    % its width [m]; [] = rib2 beamW (left section first)

% ---- right shield (P.rib2R), between the cavity and the right strip ----
P.rib2R.nMirror = 15;          % full-size rib2 cells
P.rib2R.nTaper  = 0;          % tapered cells
P.rib2R.bidirectional = false; % taper on one end only...
P.rib2R.taperToward = 'cavity';% ...the end next to the cavity, smallest cell nearest it

% ---- left shield (P.rib2L), between the left strip and the cavity ----
P.rib2L.nMirror = 5;
P.rib2L.nTaper  = 10;
P.rib2L.bidirectional = true;  % taper at both ends: 10 tapered + 5 mirror + 10 tapered

P.th    = 330e-9;   % REQUIRED, no default. One thickness for cavity and shield
                    % (notebook rib2_t = 330 nm). It must match the rib2 band-structure runs.
P.rxtal = 0;   % 45 = beam along <110>; set 0 for beam along <100>
                    % REQUIRED, no default; only multiples of 45 keep the y mirror. Check
                    % the rib2 gap (test_rib2_unitCell.m) at the same rxtal.
P.rxtalInFilename = 1;

% Geometry source: the pure-MATLAB generator (holeRib2DefaultParams) is the
% default. It uses DESIGN values (cavity beam 750 nm = rib2 width, holes
% 196 x 578 nm, no width transitions); the notebook's mask biases (+120 nm beam,
% holes x0.74) are intentionally NOT applied. Override e.g. P.cav.TN = 8;
P.geomJSON = '';
% To use a notebook export instead (export_fem_geometry, proposal section 8),
% give its path. Such an export must be made from UNBIASED notebook values
% (beam_width 0.750, hx 0.196, hy 0.578), or it simulates the mask:
% P.geomJSON = fullfile(thisDir,'fem_geometry','<label>_fem.json');
P.symX = 0;         % 0 = real device, full x. 1 = SYMMETRISED half model (x >= 0
                    % mirrored): cheaper, but a different device.
P.minFeature = 40e-9;

P.lambda = 1550e-9;
P.nbeam  = 2.386;

%% what to solve
P.solveMech = 1;
P.solveOpt  = 0;                            % v1: mechanics only. v2: 1
P.calcG = 1*(P.solveMech && P.solveOpt);
P.calcS = 0;
P.solveMechPML = 1;                         % in-line PML on each physical end -> Q
P.extractLocMechModes = 1;
P.plotgeom = 1;  P.storeMPH = 0;
P.plotMech = 1*P.solveMech;  P.plotOpt = 1*P.solveOpt;  P.plotStrCpl = 0;
P.plotMechQ = 1*P.solveMech;                % 1: plot mechanical Q vs frequency, all solved modes (PlotMechQvsFreq)
P.rethrowErrors = 1;                        % do not swallow errors in RunNanobeamFEM

%% mechanics
P.mevenx = 0 + 1*P.symX;                    % full x: 0. symX: +-1
P.meveny = 1;
P.mevenyList = [1 -1];                      % y parities solved in ONE run of this script: one RunNanobeamFEM
                                            % pass per value, then ONE Q-vs-frequency plot with the modes of
                                            % all passes. [] = a single pass with P.meveny above, as before.
P.mevenyOddOptics = 0;                      % optics + g_OM in the meveny = -1 pass of P.mevenyList.
                                            % 0 = skip them (that pass is mechanics only): g_OM of a y-odd
                                            % mechanical mode is zero by symmetry, CalcGOM returns exactly 0.
P.mevenz = 0;
P.freq   = 8.65e9;                             % TODO: centre of the rib2 gap (test_rib2_unitCell)
P.mneigs = 40;                              % no x parity filter + PML modes
P.mMesh  = 2;
P.mAdjMesh = 1;
P.mEndBC = 'fixed';                         % used only when P.solveMechPML = 0
P.PMLLen = 2e-6;                            % sweep it: Q must not depend on it
P.PMLmeshDiv = 8;
P.PMLScalingType = 'userDefined';           % as test_nanobeamCrossShieldFEM; try 'rational'
P.shieldHmax = 60e-9;                       % rib2 blocks (core 255 nm, notch radius 17-45 nm)

%% optics
P.oevenx = 0 + (-1)*P.symX;                 % full x: 0. symX: -1 (hole at centre)
P.oeveny = -1;                              % TE-like
P.oevenz = 0;
P.oneigs = 4;                               % full x: both x parities come back
P.oMesh  = 5;
P.oAdjMesh = 1;
P.airrad = 2*P.lambda + 0.87e-6/2;          % encloses the 750 nm beam with margin
P.optRegion = 'full';                       % 'cavity' = air + emw over the cavity block only
P.oQmin = 1e3;                              % loaded cavity (MN_Left = 5): Q may be < 1e4
% The optical Q is the LOADED Q: with optRegion 'full' the left mirror
% (MN_Left = 5) is the waveguide-coupled side and leaks through the rib2L section.
P.gomOptMode = 'maxQ';                      % optical mode used by CalcGOM (default: 1)

P.g0min = 80e3;
P.mQmin = 1e7;                              % min mechanical (radiation) Q for the star in the Q-vs-frequency plot
P.zSiV = {[1 1 1]};  P.xSlc = 0;  P.ySlc = 0;  P.zSlc = 0;
P.max_dof = 8e6;

%% run
currentDate = datestr(now,'mmddyyyy');
datLoc = [fullfile('.','test','1D_OMC_holeRib2',currentDate),filesep];
switch stage
    case 'geom'
        import com.comsol.model.*
        import com.comsol.model.util.*
        P = createHoleRib2Geom(P);
        PlotDefectCells(P);
        fprintf('x in [%.4f, %.4f] um, %d holes, %d rib2 cells, %d blocks\n', ...
            P.dev.xL*1e6, P.dev.xR*1e6, size(P.dev.holes,1), size(P.dev.cells,1), ...
            numel(P.dev.blocks));
        ModelUtil.clear();  clear model
        model = ModelUtil.create('model');
        P = LoadMaterialParams(P);
        [model,P] = buildHoleRib2Cavity(model,P);
        disp(P.domSel);  disp(P.bndSel);
        mphlaunch(model);
    case 'run'
        % One RunNanobeamFEM pass per y parity in P.mevenyList (each pass builds,
        % solves and saves under its own fileBase: ..._Y1_Z0 / ..._Y-1_Z0).
        % P.mevenyList = [] or absent: one pass with P.meveny, exactly as before.
        Pbase  = P;                         % the front panel as set above
        multiY = isfield(Pbase,'mevenyList') && ~isempty(Pbase.mevenyList);
        yList  = Pbase.meveny;
        if multiY, yList = unique(Pbase.mevenyList(:)','stable'); end
        dsAll   = cell(1,numel(yList));     % ds of every pass
        yLabels = cell(1,numel(yList));
        yZeroG0 = false(1,numel(yList));    % passes whose skipped g_OM counts as 0
        parName = {'odd','even'};
        for iy = 1:numel(yList)
            P = Pbase;                      % fresh copy: nothing carries over from the previous pass
            P.meveny = yList(iy);
            yLabels{iy} = sprintf('y-%s (meveny = %+d)', parName{(P.meveny > 0) + 1}, P.meveny);
            if multiY && P.meveny == -1 && ~(isfield(P,'mevenyOddOptics') && P.mevenyOddOptics)
                % y-odd mechanical modes: g_OM = 0 by symmetry -> mechanics only
                yZeroG0(iy) = logical(P.calcG);     % g0 = 0 only when g_OM is part of the star rule
                if yZeroG0(iy), yLabels{iy} = [yLabels{iy}, ', g_OM = 0 by symmetry']; end
                P.solveOpt = 0;  P.calcG = 0;  P.plotOpt = 0;
            end
            if multiY && isfield(P,'fileBase')      % a hand-set name: one per pass
                P.fileBase = sprintf('%s_Y%d', P.fileBase, P.meveny);
            end
            [dsAll{iy},model] = RunNanobeamFEM(P,datLoc);
        end
        P  = Pbase;
        ds = dsAll{end};                    % ds, model: the LAST pass (each pass clears the COMSOL models)
        if isfield(P,'plotMechQ') && P.plotMechQ
            % Q vs frequency for ALL solved mechanical modes. Star: Q >= P.mQmin
            % and |g0| >= P.g0min (Q alone when g_OM was not computed).
            if ~multiY
                [figQ,passQ] = PlotMechQvsFreq(ds,'mQmin',P.mQmin,'g0min',P.g0min, ...
                                               'datLoc',datLoc,'savePlots',1);
            else
                % all parities in ONE plot, one marker shape per parity, same star
                % rule; saved as <datLoc>..._Yboth_Z0_mechQvsFreq.png
                [figQ,passQ,infoQ] = PlotMechQvsFreq(dsAll,'groupLabels',yLabels, ...
                    'zeroG0',yZeroG0,'mQmin',P.mQmin,'g0min',P.g0min, ...
                    'datLoc',datLoc,'savePlots',1);
                disp('Starred modes (group = position in P.mevenyList, mode = solution number in that pass):')
                disp(infoQ.modes(infoQ.modes.pass,:))
            end
        end
        % Re-plot from a saved result, no re-solve (the .mat holds ds):
        %   S = load(fullfile(datLoc,'<fileBase>.mat'));
        %   PlotMechQvsFreq(S.ds,'mQmin',1e7,'g0min',80e3);
        % Both parities from their saved results, no COMSOL (set datLoc first;
        % with several devices in the folder, narrow the two patterns):
        %   fE = dir(fullfile(datLoc,'*holeRib2*_Y1_Z*.mat'));     % meveny = +1 (name ends in _gO_...kHz)
        %   fO = dir(fullfile(datLoc,'*holeRib2*_Y-1_Z*.mat'));    % meveny = -1
        %   fE = fE(~startsWith({fE.name},'error_'));  fO = fO(~startsWith({fO.name},'error_'));
        %   E = load(fullfile(datLoc,fE(end).name));  O = load(fullfile(datLoc,fO(end).name));
        %   [~,~,infoQ] = PlotMechQvsFreq({E.ds,O.ds},'mQmin',1e7,'g0min',80e3, ...
        %       'groupLabels',{'y-even (meveny = +1)','y-odd (meveny = -1), g_OM = 0 by symmetry'}, ...
        %       'zeroG0',[false ~isfield(O.ds,'cpl')],'datLoc',datLoc,'savePlots',1);
        %   disp(infoQ.modes(infoQ.modes.pass,:))
end
