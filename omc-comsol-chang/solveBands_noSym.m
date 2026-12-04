function ds = solveBands_noSym(P)
%SOLVEBANDS Summary of this function goes here
%   Detailed explanation goes here
if ~strcmp(P.datLoc(end),'\')
    datLoc = [P.datLoc,'\'];
else
    datLoc = P.datLoc;
end
% create directory to save files
if ~exist(datLoc,'dir')
    mkdir(datLoc)
end

% create base folder name (TODO: need to update)
if ~isfield(P,'fileBase')
    if strcmp(P.celltype,'rib')
        % Values after defaults: w is the width actually built (explicit P.w / P.L,
        % else the L(a) rule); d defaults to 0.
        Pv = ribDefaultParams(P);
        fBase = ['hole_unitCell','a_',num2str(Pv.a*1e9,'%.0f'),'nm_',...
            's_',num2str(Pv.s*1e9,'%.0f'),'nm',...
            'w_',num2str(2*ribLength(Pv,Pv.a)*1e9,'%.0f'),'nm_', ...
            't_',num2str(Pv.t*1e9,'%.0f'),'nm_', ...
            'th_',num2str(Pv.th*1e9,'%.0f'),'nm_', ...
            'd_',num2str(Pv.d*180/pi,'%.0f'),'deg'];
        % Fillets exist only in the merged rib builder; they are appended only
        % when nonzero, so legacy LN names (d ~= 0, no fillets) are unchanged.
        if Pv.r1 > 0 || Pv.r2 > 0
            fBase = [fBase,'_r1_',num2str(Pv.r1*1e9,'%.0f'),'nm_r2_',num2str(Pv.r2*1e9,'%.0f'),'nm'];
        end
        if isfield(P,'prefname')
            fBase = [P.prefname,'_',fBase];
        end
        P.fileBase = fBase;
    elseif strcmp(P.celltype,'rib2')
        % Same fields as solveBands' rib2 name, with a 'rib2_noSym_' prefix so
        % that a solveBands result in the same datLoc is never taken for this
        % one (both solvers skip the solve when <fileBase>_bds.mat exists).
        Pv = rib2DefaultParams(P);
        fBase = ['rib2_noSym_','a_',num2str(Pv.a*1e9,'%.0f'),'nm_',...
            'w_',num2str(Pv.beamW*1e9,'%.0f'),'nm_', ...
            'hx_',num2str(Pv.notchHx*1e9,'%.0f'),'nm_', ...
            'hy_',num2str(Pv.notchHy*1e9,'%.0f'),'nm_', ...
            'th_',num2str(Pv.th*1e9,'%.0f'),'nm_', ...
            'rxt_',num2str(Pv.rxtal,'%.0f'),'_'];
        if isfield(P,'prefname')
            fBase = [P.prefname,'_',fBase];
        end
        P.fileBase = fBase;
    end
end
fBase = P.fileBase;
if isempty(dir([datLoc,fBase,'_bds.mat']))
    tStart = tic;
    disp('Solving with no symmetric boundary condition');
    full = runBands_noSym(P);

    %find gaps
    [full.midGap,full.gapSize] = findGaps(full);
    
    %% test
    % write to data structure
    ds.full = full;
    
    %% find complete bandgaps
    
    [full.midGap,full.gapSize] = findGaps(full);
    ds.full = full;
    
    % save data structures
    if P.savedat
        fname_mat = [fBase,'_bds.mat'];
        pathMat = [P.datLoc,fname_mat];
        save(pathMat,'ds');
    end
    
    %% plot bandstructure
    if P.savebndplot
       figure; hold on
       maxFreqs = [0 0 0 0];

       p1 = plot(full.k_norm,full.F*1e-9,'-k','linewidth',2,'DisplayName','full');

        if P.bandStruct_2D

            % plot full bandgaps
            if ~isempty(full.midGap)
                for k = 1:length(full.gapSize)
                    bgp = patch([0 3 3 0],1e-9.*(full.midGap(k) + 0.5*[full.gapSize(k) ...
                        full.gapSize(k) -full.gapSize(k) -full.gapSize(k)]),180/255*[1 0 0],'EdgeColor','none');
                    alpha(bgp,0.2);
                end
            end

            % plot complete midgap frequencies
            for k = 1:length(full.midGap)
                midfreqs = full.midGap(k)*ones(length(full.k_norm),1);
                plot(full.k_norm,midfreqs*1e-9,'.--r','linewidth',0.5);
            end

            xlabel('k','FontSize',12);
            ylabel('Frequency (GHz)','FontSize',12);
            amax = max([full.F(:)])*1e-9;
            axis([0 3 0 amax]);
            %         axis tight
            set(gca,'XTick',[0; 1; 2; 3]);
            %         set(gca,'XTickLabel',{'G','C'},'fontname','symbol','fontsize',16)
            set(gca,'XTickLabel',{'\Gamma','X','M','\Gamma'},'fontsize',12)
        else 

            % plot full bandgaps
            if ~isempty(full.midGap)
                for k = 1:length(full.gapSize)
                    bgp = patch([0 1 1 0],1e-9.*(full.midGap(k) + 0.5*[full.gapSize(k) ...
                        full.gapSize(k) -full.gapSize(k) -full.gapSize(k)]),180/255*[1 0 0],'EdgeColor','none');
                    alpha(bgp,0.2);
                end
            end

            % plot complete midgap frequencies
            for k = 1:length(full.midGap)
                midfreqs = full.midGap(k)*ones(length(full.k_norm),1);
                plot(full.k_norm,midfreqs*1e-9,'.--r','linewidth',0.5);
            end

            xlabel('k','FontSize',12);
            ylabel('Frequency (GHz)','FontSize',12);
            amax = max([full.F(:)])*1e-9;
            axis([0 1 0 amax]);
            %         axis tight
            set(gca,'XTick',[0; 1]);
            %         set(gca,'XTickLabel',{'G','C'},'fontname','symbol','fontsize',16)
            set(gca,'XTickLabel',{'\Gamma','X'},'fontsize',12)
            
        if strcmp(P.celltype,'rib')
            Pv = ribDefaultParams(P);
            bandtitle = {['hole_unitCell_','a_',num2str(Pv.a*1e9,'%.0f'),'nm_',...
            's_',num2str(Pv.s*1e9,'%.0f'),'nm',...
            'w_',num2str(2*ribLength(Pv,Pv.a)*1e9,'%.0f'),'nm_', ...
            't_',num2str(Pv.t*1e9,'%.0f'),'nm_', ...
            'th_',num2str(Pv.th*1e9,'%.0f'),'nm_', ...
            'd_',num2str(Pv.d*180/pi,'%.0f'),'deg']};
        else 
            bandtitle = 'Default plot';
        end
        title(bandtitle);
        box on
        hold off
       
        end
        % save band diagram as .png and .fig
        pathFig = [P.datLoc,fBase,'_fullBands'];
        saveas(gcf,[pathFig,'.png']);
        saveas(gcf,[pathFig,'.fig']);
    end
    tEnd = toc(tStart);
    disp(['Simulation time = ',num2str(tEnd/60,'%.2f'),'mins'])
else
    disp('Data folder exists in working directory')
    ds.full = [];
    ds.afull = [];
    
end

end
