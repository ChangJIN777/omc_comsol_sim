% function to run optical and/or mechanical FEM simulations for nanobeam
% input: data struct (P) with geometry and simulation parameters
% output: data struct (ds) with simulation results, COMSOL model object
% (model); saves model file (.mph) and plots (.png, .fig)

function [ds,model] = RunNanobeamFEM(P,datLoc)
tStart = tic;
%% Init
%normalize separators (test scripts hardcode '\') and append one to the end
%of datLoc if not present -- use filesep so this works on Windows and on
%macOS/Linux, where '\' is just a literal character, not a path separator
datLoc = strrep(strrep(datLoc,'\',filesep),'/',filesep);
if ~strcmp(datLoc(end),filesep)
    datLoc = [datLoc,filesep];
end
% create directory to save files
if ~exist(datLoc,'dir')
    mkdir(datLoc)
end

% ensure P.datLoc (if set) also points to an existing directory
if isfield(P,'datLoc') && ~isempty(P.datLoc)
    P.datLoc = strrep(strrep(P.datLoc,'\',filesep),'/',filesep);
    if ~strcmp(P.datLoc(end),filesep)
        P.datLoc = [P.datLoc,filesep];
    end
    if ~exist(P.datLoc,'dir')
        mkdir(P.datLoc)
    end
end

% import COMSOL class
import com.comsol.model.*
import com.comsol.model.util.*

ModelUtil.showProgress(true);

ModelUtil.clear();
clear ds model

ds = [];
model = [];

% create COMSOL model named 'model' from which COMSOL methods can be called, 
% e.g. model.save
model = ModelUtil.create('model');

if isfield(P,'scriptLoc')
    addpath(P.scriptLoc); % directory containing scripts used together with FDTD simulations
end

% create base filename for saving of files and plots
if ~isfield(P,'fileBase')
    P = CreateFileBase(P);
    disp(P.fileBase)
end

%% main script
try
    %% Check if simulations have been run
    matFile = dir([datLoc,P.fileBase,'*.mat']);
    mphFile = dir([datLoc,P.fileBase,'*.mph']);
    
    if isempty(matFile) || isempty(mphFile)
        %% Create geometry: generate array of geometry dimensions for all unit cells
        if isfield(P,'celltype') && strcmp(P.celltype,'blockTet')
            P = CreateNanobeamBlockTetGeom(P);              % block-tether geometry
        elseif isfield(P,'celltype') && strcmp(P.celltype,'boomerang_v2')
            P = CreateNanobeamGeomBoomerang1D(P); % the boomerang unit cells 
        elseif isfield(P,'celltype') && strcmp(P.celltype,'snowflake')
            P = CreateNanobeamGeomSnowflake(P); % the boomerang unit cells 
        elseif isfield(P,'celltype') && strcmp(P.celltype,'rib')
            P = createRibCavityGeom(P);                     % rib cavity (rib arrays)
            PlotDefectCells(P);                             % plots rib taper + outline
            saveas(gcf,[datLoc,P.fileBase,'_geom.png']);
        elseif isfield(P,'celltype') && strcmp(P.celltype,'holeRib2')
            P = createHoleRib2Geom(P);                      % holey cavity + rib2 shield sections
            PlotDefectCells(P);
            saveas(gcf,[datLoc,P.fileBase,'_geom.png']);
        else
            % create beam-hole geometry by default
            if isfield(P,'asymCav') && P.asymCav && isfield(P,'PL')
                P = CreateNanobeamGeom_asym(P,P.PL);        % creates asymmetric cavity
            else
                P = CreateNanobeamGeom(P);                  % creates symmetric cavity
            end

            % shave geometry - to simulate effect of O2 anneal
            % shave > 0 corresponds to removal of material --> smaller beam
            % width, larger holes
            if isfield(P,'shave')
                % shave holes and width
                P.w = P.w - P.shave;
                P.hx = P.hx + P.shave;
                P.hy = P.hy + P.shave;

                hxG = P.geom(:,1);
                hyG = P.geom(:,2);
                hxGH = P.geomHalf(:,1);
                hyGH = P.geomHalf(:,2);

                hxG = hxG + P.shave;
                hyG = hyG + P.shave;
                hxGH = hxGH + P.shave;
                hyGH = hyGH + P.shave;

                P.geom(:,1) = hxG;
                P.geom(:,2) = hyG;
                P.geomHalf(:,1) = hxGH;
                P.geomHalf(:,2) = hyGH;
            end
            PlotDefectCells(P);                             % plots beam geometry
            saveas(gcf,[datLoc,P.fileBase,'_geom.png']);
        end

        %% Load material params
        P = LoadMaterialParams(P);

        %% Run simulations
        if isfield(P,'celltype') && strcmp(P.celltype,'boomerang_v2')
            [model,P] = BuildNanobeamBoomerang1DFEM(model,P);
        elseif isfield(P,'celltype') && strcmp(P.celltype,'snowflake')
            [model,P] = BuildNanobeamSnowflakeFEM(model,P);
        elseif isfield(P,'celltype') && strcmp(P.celltype,'crossShield')
            % beam + hole cavity terminated by a 2D cross-cell phononic shield
            % and a wrap-around mechanical PML. The geometry-array step above
            % already fell through to CreateNanobeamGeom, which is what this
            % builder wants; Setup/Solve below are reused unchanged.
            [model,P] = BuildNanobeamCrossShieldFEM(model,P);
        elseif isfield(P,'celltype') && strcmp(P.celltype,'rib')
            % rib cavity; Setup/Solve below are reused unchanged
            [model,P] = buildRibCavity(model,P);
        elseif isfield(P,'celltype') && strcmp(P.celltype,'holeRib2')
            % holey cavity + rib2 shield sections; Setup/Solve below are reused
            [model,P] = buildHoleRib2Cavity(model,P);
        else
            [model,P] = BuildNanobeamFEM(model,P);              % generates nanobeam in COMSOL
        end

        % optional - plot geometry
        if P.plotgeom
            figure; 
            mphgeom(model)
    %         title(P.fileBase)
            saveas(gcf,[datLoc,P.fileBase,'_mphgeom.png']);
        end
        
        if isfield(P,'celltype') && strcmp(P.celltype,'boomerang_v2')
            [model,ds] = SetupNanobeamBoomerangFEM(model,P);         % set up nanobeam FEM simulations
            [model,ds] = SolveNanobeamBoomerangFEM(model,ds);        % solve and postprocess FEM simulations
        elseif isfield(P,'celltype') && strcmp(P.celltype,'snowflake')
            [model,ds] = SetupNanobeamSnowflakeFEM(model,P);         % set up nanobeam FEM simulations
            [model,ds] = SolveNanobeamSnowflakeFEM(model,ds);        % solve and postprocess FEM simulations
        else
            [model,ds] = SetupNanobeamFEM(model,P);         % set up nanobeam FEM simulations
            [model,ds] = SolveNanobeamFEM(model,ds);        % solve and postprocess FEM simulations
        end
    elseif ~isempty(matFile) && ~isempty(mphFile)
        disp('loading existing simulation results...')
        load([datLoc,matFile(1).name])
        model = mphload([datLoc,mphFile(1).name]);
        % post-processing settings of THIS call override the stored ones;
        % copy only the fields the caller set (not every front panel has LStats)
        for fn = {'calcS','plotStrCpl','plotMech','zSiV','xSlc','ySlc','zSlc','LStats'}
            if isfield(P,fn{1}), ds.P.(fn{1}) = P.(fn{1}); end
        end
        P = ds.P;
    end
    
    
    %% Calculate coupling(s) - optomechanical, strain
    % optomechanical coupling
    if P.calcG
        % P.gomOptMode: optical solution number, or 'maxQ'. Default 1, as before.
        oSel = 1;
        if isfield(P,'gomOptMode') && ~isempty(P.gomOptMode)
            if ischar(P.gomOptMode) && strcmp(P.gomOptMode,'maxQ')
                [~,oSel] = max(ds.ofem.QAll);
            else
                oSel = P.gomOptMode;
            end
        end
        [ds,model] = CalcGOM(ds,model,oSel,ds.mfem.locInd);
    end
    
    %% select modes
    mModes = ds.mfem.locInd;
%     disp(mModes)
    if P.calcG && isfield(P,'g0min')
        % gOM is (optical solution, mechanical solution): take the COLUMN
        % subscripts, not linear indices (wrong when the optical row > 1)
        [~, mCol]  = find(abs(real(ds.cpl.gOM)) > ds.P.g0min);
        highGmodes = reshape(unique(mCol),1,[]);   % row, as locInd
        mModes = intersect(mModes,highGmodes);
    end
    %%
    % (orbital) strain coupling
    if P.calcS
        if isfield(P,'ySlc') && isfield(P,'zSlc') 
            % plot at center between two holes for hole-based geometry
            if ~isfield(P,'celltype') 
                ctrHoleRX = P.xc + ds.P.hx_hole(1)/2;   % central hole right-x-coordinate
                adjHoleLX = P.xc + ds.P.a_hole(2) - ds.P.hx_hole(2)/2; % adjacent hole left-x-coordinate
                P.xSlc = 0.5*(ctrHoleRX+adjHoleLX)*P.holeatctr;
                ds.P.xSlc = P.xSlc;
            end
        end
        
        % pre-select modes to calc coupling over if not calc gOM
        if ~P.calcG && P.calcS && length(mModes) > 1
            [~,~,dsSiV] = CalcStrCplSiV(ds,model,mModes,P.xSlc,P.ySlc,P.zSlc,P.zSiV,[],0);
            
            % filter by coupling then by frequency
            mFilterL = find(dsSiV.LSiVMaxMode>0.7e6);
            if isempty(mFilterL)
                [~,mFilterL0] = sort(dsSiV.LSiVMaxMode,'descend');
                mFilterL = mFilterL0(1:2);
                disp('no modes with spin-phonon coupling > 0.7 MHz')
            end
            mModes = mFilterL;
            disp(['modes ',num2str(mModes),' selected for spin-phonon coupling'])
            clear dsSiV
        end
        
        % define coordinates to interpolate strain over
        interpResX = 5e-9;
        interpResY = 10e-9;
        interpResZ = 10e-9;
        
        yposHalf = [0:interpResY:(max(ds.P.w_hole))/2,(max(ds.P.w_hole))/2];
        zposHalf = [0:interpResZ:P.th/2,P.th/2];
        
        % for beam with holes, interpolate between center holes
        if ~isfield(P,'celltype')
            xpos = ds.P.xc + [0:interpResX:ds.P.a,ds.P.a];
        else
            xpos = ds.P.xc + linspace(0,P.a,ceil(P.a/interpResX));
        end

        if abs(P.meveny)
            ypos = yposHalf;
        else
            ypos = [-1*fliplr(yposHalf(2:end)) yposHalf];
        end
        
        if abs(P.mevenz)
            zpos = zposHalf;
        else
            zpos = [-1*fliplr(zposHalf(2:end)) zposHalf];
        end
        
        % if specified, run stats for strain coupling in custom-defined
        % aperture
        if isfield(P,'LStats')
            % define extents of aperture for hole-based geometry
            % if ~isfield(P,'celltype') && (isempty(P.LStats.xmin) || isempty(P.LStats.xmax))
            if strcmp(P.celltype,'hole') && (isempty(P.LStats.xmin) || isempty(P.LStats.xmax))
                ctrHoleRX = ds.P.xc + ds.P.holeatctr*ds.P.hx_hole(1)/2;   % central hole right-x-coordinate
                a1 = ds.P.a_hole(1);
                a1(isnan(a1)) = 0;
                adjHoleLX = ds.P.xc ...
                            + (1-ds.P.holeatctr)*a1/2 ...
                            + (ds.P.holeatctr)*ds.P.a_hole(2) ...
                            - ds.P.hx_hole(1+ds.P.holeatctr)/2; % adjacent hole left-x-coordinate

                P.LStats.xmin = ctrHoleRX;
                P.LStats.xmax = adjHoleLX;
            end
            LStats = P.LStats;
        else
            LStats = [];
        end
        
        [ds,model,~] = CalcStrCplSiV(ds,model,mModes,xpos,ypos,zpos,P.zSiV,LStats,1);
        
    end
    
    %% Save file
    % filenames with coupling results
    fileName = P.fileBase;
    if P.calcG
        CfBase = ['wl_',num2str(ds.cpl.optWvl*1e9,'%.0f'),'nm_',...
                  'wM_',num2str(ds.cpl.mechFreq*1e-9,'%.2f'),'GHz_',...
                  'gO_',num2str(ds.cpl.gMax*1e-3,'%.0f'),'kHz'];
        fileName = [fileName,'_',CfBase];
    end

    if P.calcS
        LSiVMax = ds.cpl.SiV.LSiVMaxMode; 
        if P.calcG
            CfBase = ['lS_',num2str(real(LSiVMax(ds.cpl.mSol)*1e-6),'%.2f'),'MHz'];
        else
            CfBase = ['wM_',num2str(ds.cpl.mechFreq*1e-9,'%.2f'),'GHz_',...
                      'lS_',num2str(real(max(LSiVMax*1e-6)),'%.2f'),'MHz'];
        end
        fileName = [fileName,'_',CfBase];
    end

    % mphsave(model,[datLoc,fileName,'.mph']);
    save([datLoc,fileName,'.mat'],'ds');
    
    %% Plot - electric field, displacement, strain, strain coupling
    % plot (y-component of) electric field
    if P.plotOpt
        PlotEy(model,ds,1,datLoc,1);
    end
    
    % plot mechanical displacement and strain profiles
    if P.plotMech
        PlotDispStr(model,ds,mModes,datLoc,1);
    end
    %%
    if P.plotStrCpl
        % pSlc = data struct containing fields z111, zm111, zm1m11, and/or
        % z1m11, each with subfield pos (array of size 3 x length(modes))
        
        pSlc = zeros(3,length(mModes),length(P.zSiV));
        for mIdx = 1:length(mModes)
            for oi = 1:length(P.zSiV)
                maxSec = ds.cpl.SiV.LSiVMaxSec(1,1,mIdx,oi);
                maxPos = ds.cpl.SiV.LSiVMaxPos(1:3,1,mIdx,oi,maxSec);
                pSlc(1:3,mIdx,oi) = maxPos(1:3);
            end
        end
        PlotStrCplSiVXY(ds,model,mModes,pSlc,P.zSiV,datLoc)
        PlotStrCplSiVYZ(ds,model,mModes,pSlc,P.zSiV,datLoc)
        
        % plot at custom coordinates
        if isfield(P,'ySlc') && isfield(P,'zSlc') 
            % plot at center between two holes for hole-based geometry
            if ~isfield(P,'celltype') 
                ctrHoleRX = P.xc + ds.P.hx_hole(1)/2;   % central hole right-x-coordinate
                adjHoleLX = P.xc + ds.P.a_hole(2) - ds.P.hx_hole(2)/2; % adjacent hole left-x-coordinate
                P.xSlc = 0.5*(ctrHoleRX+adjHoleLX)*P.holeatctr;
            end
            
            pSlc = zeros(3,length(mModes),length(P.zSiV));
            for mIdx = 1:length(mModes)
                for oi = 1:length(P.zSiV)
                    pSlc(1:3,mIdx,oi) = [P.xSlc;P.ySlc;P.zSlc];
                end
            end
            
            pltXY = PlotStrCplSiVXY(ds,model,mModes,pSlc,P.zSiV,datLoc);
            pltYZ = PlotStrCplSiVYZ(ds,model,mModes,pSlc,P.zSiV,datLoc);
            ds.cpl.SiV.LXYSlc = pltXY.LSiVSlc;
            ds.cpl.SiV.LYZSlc = pltYZ.LSiVSlc;
            ds.cpl.SiV.LXYModes = pltXY.LSiVSlcModes;
            ds.cpl.SiV.LYZModes = pltYZ.LSiVSlcModes;
        end
    end
    
    %% Save file
    if P.storeMPH
        mphsave(model,[datLoc,fileName,'.mph']);
    end
    save([datLoc,fileName,'.mat'],'ds');
catch lasterror % if geometry cannot be fabbed
    disp(lasterror.message)
    disp('ERROR stack:')
    for lsi=1:length(lasterror.stack)
        display([num2str(lsi),': line ',...
                 num2str(lasterror.stack(lsi).line),...
                 ' in file: ',lasterror.stack(lsi).file])
    end
    
    
    % mphsave(model,[datLoc,'error_',P.fileBase,'.mph']);
    save([datLoc,'error_',P.fileBase,'.mat'],'ds');
    if isfield(P,'rethrowErrors') && P.rethrowErrors
        rethrow(lasterror);
    end
end

tEnd = toc(tStart);
disp(['Simulation time = ',num2str(tEnd/60,'%.2f'),' mins'])
disp(['Files saved in ',datLoc])
close all
