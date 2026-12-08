function [fig, pass, info] = PlotMechQvsFreq(varargin)
%PLOTMECHQVSFREQ  Mechanical Q vs frequency for every solved mechanical mode.
%   One marker per solved mode (log Q axis, frequency in GHz), a dashed line
%   at the Q threshold, and a star on the modes that pass the thresholds.
%   Needs no COMSOL: it works on a results struct or on plain arrays.
%
%   [fig,pass,info] = PlotMechQvsFreq(ds)
%   [fig,pass,info] = PlotMechQvsFreq(ds, Name,Value, ...)
%       ds is the results struct returned by RunNanobeamFEM (and stored as
%       'ds' in the results .mat). Read from it:
%         ds.mfem.freqs    frequency of EVERY solved mode [Hz]
%         ds.mfem.QAll     radiation Q of every solved mode, |Im|/(2|Re|) of
%                          the complex eigenvalue (exists only with a PML or
%                          a low-reflecting end; otherwise Q is NaN)
%         ds.mfem.locInd   modes kept by P.extractLocMechModes
%         ds.cpl.gOM       g_OM [Hz], (optical solution, mechanical solution),
%                          only when P.calcG; computed for locInd modes only
%         ds.P.mQmin, ds.P.g0min, ds.P.fileBase   defaults for the options
%
%   [fig,pass,info] = PlotMechQvsFreq(freqs, Q)
%   [fig,pass,info] = PlotMechQvsFreq(freqs, Q, g0, Name,Value, ...)
%       freqs [Hz], Q and g0 [Hz] are vectors with one element per mode.
%       g0 = [] or all-NaN means "g_OM not available". NaN in g0 marks a
%       mode whose g_OM was not computed.
%
%   [fig,pass,info] = PlotMechQvsFreq({ds1, ds2, ...}, Name,Value, ...)
%       GROUPED: the modes of several runs in ONE plot, e.g. the two y
%       parities of the same device (P.meveny = +1 and -1). Each group has
%       its own marker shape and colour and its own legend entries; the
%       star rule below is applied to all the modes together. A [] entry
%       (failed run) is an empty group. pass is then a column with the
%       groups one after the other; info.group, info.modeIdx and the table
%       info.modes say which run and which solution number each row is.
%       Stars are labelled <group>:<solution number>.
%       A group WITHOUT g_OM next to a group with g_OM: its g0 is NaN, so
%       its modes cannot pass. List it in 'zeroG0' to state instead that
%       its g0 is zero (same result for the star, and info.g0 says 0).
%
%   Star (pass) rule
%       g_OM available:      Q >= mQmin  AND  |g0| >= g0min
%       g_OM not available:  Q >= mQmin  (the title and legend say so)
%     A mode whose Q is NaN, Inf, zero or negative cannot be drawn on a log
%     axis: it is left out, counted in the title, and never passes. When
%     g_OM is available, a mode with NaN g0 does not pass.
%
%   Name-value options
%     'mQmin'     Q threshold. Default ds.P.mQmin, else 1e7 (the Q_mech gate
%                 of optimize_oblong_maxdef.m, OPT.QmechMin).
%     'g0min'     |g0| threshold [Hz]. Default ds.P.g0min, else 80e3.
%     'locInd'    indices of the modes kept by the localisation filter. The
%                 other modes are drawn as hollow grey markers. [] (default
%                 for arrays) = no filter information, one style for all.
%                 Default for ds: ds.mfem.locInd when P.extractLocMechModes.
%                 Grouped: a cell, one entry per group (default: from each ds).
%     'groupLabels' grouped only: one legend text per group, e.g.
%                 {'y-even (meveny = +1)','y-odd (meveny = -1)'}.
%                 Default 'group 1', 'group 2', ...
%     'zeroG0'    grouped only: logical, one per group (or one for all).
%                 true = a g0 that was NOT computed in that group is 0, not
%                 NaN. For a group whose g_OM vanishes by symmetry and was
%                 therefore skipped (y-odd mechanical modes: the run with
%                 P.meveny = -1). Default false.
%     'oSol'      row of ds.cpl.gOM (optical solution number) to use.
%                 Default ds.cpl.oSol, else the row with the largest |g0|.
%     'savePlots' 1 to save <datLoc><fileBase>_mechQvsFreq.png (default 0).
%     'saveFig'   1 to also save the .fig (default 0).
%     'datLoc'    output folder. Required when saving.
%     'fileBase'  file name base. Default ds.P.fileBase, else 'nanobeam'.
%                 Grouped: the common ds.P.fileBase with the y-parity token
%                 replaced (..._X0_Y1_Z0 and ..._X0_Y-1_Z0 give
%                 ..._X0_Yboth_Z0) when the groups differ only in that
%                 token; otherwise the first fileBase + '_grouped'.
%     'Visible'   'on' (default) or 'off'.
%
%   Outputs
%     fig   figure handle
%     pass  logical, same size as the frequency vector: the starred modes
%     info  struct: freqGHz, Q, g0, valid, isLoc, hasG, mQmin, g0min,
%           nExcluded, pngFile, figFile, ax, hKept, hFiltered, hStar, hThr,
%           group (group number of each mode), modeIdx (its solution number
%           in that run), groupLabels, hGroupKept, hGroupFiltered (one
%           handle per group, a placeholder where nothing was drawn), and
%           modes: a table with one row per mode (group, label, mode,
%           freqGHz, Q, g0_kHz, isLoc, valid, pass).
%           info.modes(info.modes.pass,:) lists the starred modes.
%
%   Example (no COMSOL)
%     f = linspace(8,9,12)*1e9;  Q = logspace(3,9,12);
%     PlotMechQvsFreq(f, Q, [], 'mQmin', 1e6);
%
%   Example (saved result, no re-solve)
%     S = load(fullfile(datLoc,'<fileBase>.mat'));    % holds ds
%     PlotMechQvsFreq(S.ds, 'mQmin', 1e7, 'g0min', 80e3);
%
%   Example (both y parities, saved results)
%     E = load(fullfile(datLoc,'<fileBase ..._Y1_Z0 ...>.mat'));
%     O = load(fullfile(datLoc,'<fileBase ..._Y-1_Z0>.mat'));
%     [~,~,info] = PlotMechQvsFreq({E.ds, O.ds}, 'zeroG0', [false true], ...
%         'groupLabels', {'y-even (meveny = +1)','y-odd (meveny = -1)'});
%     disp(info.modes(info.modes.pass,:))
%
%   Base MATLAB only (R2019b or later). See also RunNanobeamFEM,
%   SolveNanobeamFEM, CalcGOM, PlotDispStr.

    %% inputs
    [freqs, Q, g0, def, nv] = splitInputs(varargin);

    ip = inputParser;
    ip.FunctionName = 'PlotMechQvsFreq';
    isScalarNum = @(x) isnumeric(x) && isscalar(x) && ~isnan(x);
    isFlag      = @(x) (islogical(x) || isnumeric(x)) && isscalar(x);
    isText      = @(x) ischar(x) || (isstring(x) && isscalar(x));
    ip.addParameter('mQmin',     def.mQmin,    isScalarNum);
    ip.addParameter('g0min',     def.g0min,    isScalarNum);
    ip.addParameter('locInd',    def.locInd,   @(x) isnumeric(x) || islogical(x) || iscell(x));
    ip.addParameter('groupLabels', {},         @(x) iscell(x) || isstring(x) || ischar(x));
    ip.addParameter('zeroG0',    false,        @(x) islogical(x) || isnumeric(x));
    ip.addParameter('oSol',      [],           @(x) isempty(x) || isScalarNum(x));
    ip.addParameter('savePlots', false,        isFlag);
    ip.addParameter('saveFig',   false,        isFlag);
    ip.addParameter('datLoc',    '',           isText);
    ip.addParameter('fileBase',  def.fileBase, isText);
    ip.addParameter('Visible',   'on',         isText);
    ip.parse(nv{:});
    opt = ip.Results;

    grouped = iscell(freqs);                % {ds1, ds2, ...}
    if grouped
        [freqs, Q, g0, grp, modeIdx, isLoc, labels] = arraysFromGroups(freqs, opt);
    elseif isstruct(freqs)                  % results struct: pull the arrays
        [freqs, Q, g0] = arraysFromDs(freqs, opt.oSol);
    end

    outSize = size(freqs);
    n = numel(freqs);
    if numel(Q) ~= n
        error('PlotMechQvsFreq:sizeMismatch', ...
              'Q has %d elements, freqs has %d.', numel(Q), n);
    end
    if isempty(g0)
        g0 = NaN(n,1);
    elseif numel(g0) ~= n
        error('PlotMechQvsFreq:sizeMismatch', ...
              'g0 has %d elements, freqs has %d (use [] or NaN).', numel(g0), n);
    end
    freqs = double(freqs(:));
    Q     = double(real(Q(:)));
    g0    = abs(real(double(g0(:))));

    %% masks
    if ~grouped                             % one group: all the modes
        if iscell(opt.locInd)
            error('PlotMechQvsFreq:badGroups', ...
                  'A cell locInd needs a cell of results structs as first input.');
        end
        isLoc   = locMask(opt.locInd, n);   % kept by the localisation filter
        grp     = ones(n,1);
        modeIdx = (1:n)';
        labels  = {''};
    end
    hasFilt = ~all(isLoc);
    nG      = numel(labels);

    [pass, valid, hasG] = mechQPassMask(freqs, Q, g0, opt.mQmin, opt.g0min);
    nExcluded = n - nnz(valid);

    %% figure
    cKept = [0.145 0.490 0.878; ...         % blue (group 1; the only one when not grouped)
             0.000 0.620 0.451; ...         % bluish green
             0.800 0.475 0.655; ...         % reddish purple
             0.337 0.337 0.337];            % dark grey
    mkrs  = {'o','s','d','^'};              % marker shape per group
    cStar = [0.957 0.447 0.188];            % orange
    cFilt = [0.60 0.60 0.60];               % grey
    cInk  = [0.10 0.10 0.10];
    cAxis = [0.25 0.25 0.25];

    fig = figure('Visible', char(opt.Visible), 'Color', 'w', ...
                 'Name', 'Mechanical Q vs frequency');
    % Fixed light look, so that the saved PNG does not depend on the MATLAB
    % desktop theme (R2025a+ has a dark theme; the colours below assume white).
    if isprop(fig, 'Theme')
        try
            theme(fig, 'light');
        catch
        end
    end
    ax = axes('Parent', fig, 'Color', 'w', 'XColor', cAxis, 'YColor', cAxis, ...
              'GridColor', cAxis);
    hold(ax, 'on');
    fGHz = freqs/1e9;

    hStar = gobjects(0);
    hGroupFiltered = gobjects(1,nG);  hGroupKept = gobjects(1,nG);
    legH = gobjects(0);       legS = {};

    for k = 1:nG
        mkr = mkrs{mod(k-1, numel(mkrs)) + 1};
        cK  = cKept(mod(k-1, size(cKept,1)) + 1, :);
        pre = '';
        if grouped, pre = sprintf('[%d] %s: ', k, labels{k}); end
        m = valid & ~isLoc & grp == k;
        if any(m)
            h = plot(ax, fGHz(m), Q(m), mkr, 'MarkerSize', 6, ...
                'MarkerEdgeColor', cFilt, 'MarkerFaceColor', 'none', 'LineWidth', 1);
            addTips(h, modeIdx(m), g0(m));
            hGroupFiltered(k) = h;
            legH(end+1) = h; %#ok<AGROW>
            legS{end+1} = sprintf('%snot localised, filtered out (%d)', pre, nnz(m)); %#ok<AGROW>
        end
        m = valid & isLoc & grp == k;
        if any(m)
            h = plot(ax, fGHz(m), Q(m), mkr, 'MarkerSize', 7, ...
                'MarkerEdgeColor', 'w', 'MarkerFaceColor', cK, 'LineWidth', 0.75);
            addTips(h, modeIdx(m), g0(m));
            hGroupKept(k) = h;
            legH(end+1) = h; %#ok<AGROW>
            if hasFilt
                legS{end+1} = sprintf('%slocalised mode (%d)', pre, nnz(m)); %#ok<AGROW>
            else
                legS{end+1} = sprintf('%smechanical mode (%d)', pre, nnz(m)); %#ok<AGROW>
            end
        end
    end
    hFiltered = hGroupFiltered(isgraphics(hGroupFiltered));
    hKept     = hGroupKept(isgraphics(hGroupKept));

    if hasG
        ruleStr = sprintf('Q >= %.3g and |g0| >= %.3g kHz', opt.mQmin, opt.g0min/1e3);
    else
        ruleStr = sprintf('Q >= %.3g only, g_OM not available', opt.mQmin);
    end
    if any(pass)
        hStar = plot(ax, fGHz(pass), Q(pass), 'p', 'MarkerSize', 17, ...
            'MarkerEdgeColor', cInk, 'MarkerFaceColor', cStar, 'LineWidth', 0.75);
        addTips(hStar, modeIdx(pass), g0(pass));
        legH(end+1) = hStar;
        legS{end+1} = sprintf('pass: %s (%d)', ruleStr, nnz(pass));
        if nnz(pass) <= 12                  % label the stars with the mode number
            idx = find(pass);
            for k = 1:numel(idx)
                lbl = sprintf('   %d', modeIdx(idx(k)));
                if grouped, lbl = sprintf('   %d:%d', grp(idx(k)), modeIdx(idx(k))); end
                text(ax, fGHz(idx(k)), Q(idx(k)), lbl, ...
                     'Color', cInk, 'FontSize', 9, 'Interpreter', 'none', ...
                     'VerticalAlignment', 'bottom', 'Clipping', 'on');
            end
        end
    end

    hThr = gobjects(0);
    thrOK = isfinite(opt.mQmin) && opt.mQmin > 0;   % drawable on a log axis
    if thrOK
        hThr = yline(ax, opt.mQmin, '--', 'Color', cInk, 'LineWidth', 1);
        legH(end+1) = hThr;
        legS{end+1} = sprintf('Q threshold = %.3g', opt.mQmin);
    end

    set(ax, 'YScale', 'log', 'Box', 'on', 'XGrid', 'on', 'YGrid', 'on', ...
            'YMinorGrid', 'off', 'GridAlpha', 0.12, 'TickDir', 'out', 'Layer', 'top');
    xlabel(ax, 'Mechanical frequency (GHz)', 'Color', cInk);
    ylabel(ax, 'Mechanical Q', 'Color', cInk);

    % y limits: all valid modes and the threshold, with a margin
    yAll = Q(valid);
    if thrOK, yAll(end+1) = opt.mQmin; end
    if isempty(yAll), yAll = [1; 10]; end
    ylim(ax, [min(yAll)/3, max(yAll)*3]);
    if any(valid)
        fLo = min(fGHz(valid));  fHi = max(fGHz(valid));
        pad = max(0.03*(fHi - fLo), 1e-3*max(abs(fHi), 1));
        xlim(ax, [fLo - pad, fHi + pad]);
    else
        text(ax, 0.5, 0.5, 'no mechanical mode with a finite, positive Q', ...
             'Units', 'normalized', 'HorizontalAlignment', 'center', ...
             'Color', [0.4 0.4 0.4], 'Interpreter', 'none');
    end

    line1 = sprintf('Mechanical Q vs frequency: %d modes, %d pass (%s)', ...
                    n, nnz(pass), ruleStr);
    if grouped
        line1 = sprintf('Mechanical Q vs frequency: %d modes in %d groups, %d pass (%s)', ...
                        n, nG, nnz(pass), ruleStr);
    end
    if nExcluded > 0
        line2 = sprintf('%d mode(s) not shown: Q is NaN, Inf or <= 0', nExcluded);
        title(ax, {line1, line2}, 'Interpreter', 'none', 'FontWeight', 'normal', 'Color', cInk);
    else
        title(ax, line1, 'Interpreter', 'none', 'FontWeight', 'normal', 'Color', cInk);
    end
    if ~isempty(legH)
        legend(ax, legH, legS, 'Location', 'southoutside', 'Interpreter', 'none', ...
               'Box', 'off', 'TextColor', cInk);
    end
    hold(ax, 'off');

    %% save
    pngFile = '';  figFile = '';
    if opt.savePlots || opt.saveFig
        datLoc = char(opt.datLoc);
        if isempty(datLoc)
            error('PlotMechQvsFreq:noDatLoc', ...
                  'Give ''datLoc'' to save the plot.');
        end
        if ~strcmp(datLoc(end), filesep) && ~strcmp(datLoc(end), '/')
            datLoc = [datLoc, filesep];
        end
        if ~exist(datLoc, 'dir'), mkdir(datLoc); end
        base = [datLoc, char(opt.fileBase), '_mechQvsFreq'];
        if opt.savePlots
            pngFile = [base, '.png'];
            saveas(fig, pngFile);
        end
        if opt.saveFig
            figFile = [base, '.fig'];
            % stored 'on' so that a .fig saved from a hidden figure opens visibly
            vis = get(fig, 'Visible');
            set(fig, 'Visible', 'on');  savefig(fig, figFile);  set(fig, 'Visible', vis);
        end
    end

    %% outputs
    modes = table(grp, reshape(labels(grp), [], 1), modeIdx, fGHz, Q, g0/1e3, ...
                  isLoc, valid, pass, 'VariableNames', {'group','label','mode', ...
                  'freqGHz','Q','g0_kHz','isLoc','valid','pass'});
    pass = reshape(pass, outSize);
    info = struct('freqGHz', fGHz, 'Q', Q, 'g0', g0, 'valid', valid, ...
                  'isLoc', isLoc, 'hasG', hasG, 'mQmin', opt.mQmin, ...
                  'g0min', opt.g0min, 'nExcluded', nExcluded, ...
                  'pngFile', pngFile, 'figFile', figFile, 'ax', ax, ...
                  'hKept', hKept, 'hFiltered', hFiltered, 'hStar', hStar, ...
                  'hThr', hThr, 'group', grp, 'modeIdx', modeIdx, ...
                  'hGroupKept', hGroupKept, 'hGroupFiltered', hGroupFiltered);
    info.groupLabels = labels;              % cells after struct(): no struct array
    info.modes       = modes;
end

% -------------------------------------------------------------------------
function isLoc = locMask(locInd, n)
% Logical n-by-1: the modes kept by the localisation filter. [] = all.
    isLoc = true(n,1);
    if isempty(locInd), return, end
    if islogical(locInd)
        if numel(locInd) ~= n
            error('PlotMechQvsFreq:sizeMismatch', ...
                  'A logical locInd needs one element per mode.');
        end
        isLoc = locInd(:);
    else
        li = locInd(locInd >= 1 & locInd <= n);
        isLoc = false(n,1);
        isLoc(li) = true;
    end
end

% -------------------------------------------------------------------------
function [freqs, Q, g0, grp, modeIdx, isLoc, labels] = arraysFromGroups(dsList, opt)
% Concatenate the per-mode arrays of several results structs (columns).
    nG = numel(dsList);
    labels = reshape(cellstr(opt.groupLabels), 1, []);
    if isempty(labels)
        labels = arrayfun(@(k) sprintf('group %d', k), 1:nG, 'UniformOutput', false);
    elseif numel(labels) ~= nG
        error('PlotMechQvsFreq:badGroups', ...
              '%d groupLabels for %d groups.', numel(labels), nG);
    end
    locList = opt.locInd;
    if ~iscell(locList) || numel(locList) ~= nG
        error('PlotMechQvsFreq:badGroups', ...
              'Grouped input: locInd must be a cell with one entry per group.');
    end
    zeroG = logical(opt.zeroG0(:)');
    if isscalar(zeroG)
        zeroG = repmat(zeroG, 1, nG);
    elseif numel(zeroG) ~= nG
        error('PlotMechQvsFreq:badGroups', ...
              'zeroG0 has %d elements for %d groups.', numel(zeroG), nG);
    end
    freqs = zeros(0,1);  Q = zeros(0,1);  g0 = zeros(0,1);
    grp   = zeros(0,1);  modeIdx = zeros(0,1);  isLoc = false(0,1);
    for k = 1:nG
        dsk = dsList{k};
        if isempty(dsk), dsk = struct(); end        % failed run: no modes
        [fk, Qk, gk] = arraysFromDs(dsk, opt.oSol);
        nk = numel(fk);
        if zeroG(k), gk(isnan(gk)) = 0; end         % not computed = zero by symmetry
        freqs   = [freqs; fk(:)];                   %#ok<AGROW>
        Q       = [Q; Qk(:)];                       %#ok<AGROW>
        g0      = [g0; gk(:)];                      %#ok<AGROW>
        grp     = [grp; k*ones(nk,1)];              %#ok<AGROW>
        modeIdx = [modeIdx; (1:nk)'];               %#ok<AGROW>
        isLoc   = [isLoc; locMask(locList{k}, nk)]; %#ok<AGROW>
    end
end

% -------------------------------------------------------------------------
function fb = groupFileBase(fbs)
% File name base of a grouped plot, from the ds.P.fileBase of the groups.
    fbs = fbs(~cellfun(@isempty, fbs));
    if isempty(fbs), fb = 'nanobeam_grouped'; return, end
    noY = regexprep(fbs, '(X-?\d+_?)Y-?\d+(_?Z-?\d+)', '$1Yboth$2', 'once');
    if isscalar(fbs)
        fb = fbs{1};                        % one run only: its own name
    elseif numel(unique(fbs)) > 1 && isscalar(unique(noY))
        fb = noY{1};                        % the groups differ in the y parity only
    else
        fb = [fbs{1}, '_grouped'];
    end
end

% -------------------------------------------------------------------------
function [pass, valid, hasG] = mechQPassMask(freqs, Q, g0, mQmin, g0min)
% valid: drawable on a log axis. pass: the star. hasG: any g0 was computed.
    valid = isfinite(freqs) & isfinite(Q) & Q > 0;
    hasG  = any(isfinite(g0));
    pass  = valid & Q >= mQmin;
    if hasG
        pass = pass & (g0 >= g0min);        % NaN g0 -> false
    end
end

% -------------------------------------------------------------------------
function [first, Q, g0, def, nv] = splitInputs(args)
% Separate (ds, ...) from (freqs, Q, [g0], ...) and collect the defaults.
    def = struct('mQmin', 1e7, 'g0min', 80e3, 'locInd', [], 'fileBase', 'nanobeam');
    Q = [];  g0 = [];
    if isempty(args)
        error('PlotMechQvsFreq:notEnoughInputs', ...
              'Give a results struct ds, or freqs and Q.');
    end
    first = args{1};
    if iscell(first)                        % {ds1, ds2, ...}: grouped
        nv = args(2:end);
        nG = numel(first);
        def.locInd = cell(1,nG);
        fbs = cell(1,nG);
        gotP = false;
        for k = 1:nG
            dk = first{k};
            if isempty(dk), continue, end   % failed run
            if ~isstruct(dk) || ~isscalar(dk)
                error('PlotMechQvsFreq:badGroups', ...
                      'Grouped input: every cell must hold a results struct ds (or []).');
            end
            [~, ~, ~, defK] = splitInputs({dk});
            def.locInd{k} = defK.locInd;
            if isfield(dk,'P') && isstruct(dk.P)
                if isfield(dk.P,'fileBase'), fbs{k} = char(dk.P.fileBase); end
                if ~gotP                    % thresholds: first group that has them
                    gotP = true;
                    def.mQmin = defK.mQmin;  def.g0min = defK.g0min;
                end
            end
        end
        def.fileBase = groupFileBase(fbs);
        return
    end
    if isstruct(first)
        nv = args(2:end);
        if isfield(first,'P') && isstruct(first.P)
            P = first.P;
            if isfield(P,'mQmin') && ~isempty(P.mQmin), def.mQmin = P.mQmin; end
            if isfield(P,'g0min') && ~isempty(P.g0min), def.g0min = P.g0min; end
            if isfield(P,'fileBase') && ~isempty(P.fileBase), def.fileBase = P.fileBase; end
            filtOn = ~isfield(P,'extractLocMechModes') || ...
                     (~isempty(P.extractLocMechModes) && P.extractLocMechModes);
        else
            filtOn = true;
        end
        if filtOn && isfield(first,'mfem') && isfield(first.mfem,'locInd')
            def.locInd = first.mfem.locInd;
        end
        return
    end
    if isempty(first) && (numel(args) < 2 || ischar(args{2}) || isstring(args{2}))
        first = struct();                   % PlotMechQvsFreq([], ...): ds of a failed run
        nv = args(2:end);
        return
    end
    if ~isnumeric(first) || numel(args) < 2 || ~isnumeric(args{2})
        error('PlotMechQvsFreq:badInput', ...
              'Give a results struct ds, or numeric freqs and Q.');
    end
    Q = args{2};
    if numel(args) >= 3 && (isnumeric(args{3}) || islogical(args{3}))
        g0 = args{3};
        nv = args(4:end);
    else
        nv = args(3:end);
    end
end

% -------------------------------------------------------------------------
function [freqs, Q, g0] = arraysFromDs(ds, oSol)
% Per-mode arrays for EVERY solved mechanical mode, from the results struct.
    freqs = zeros(1,0);  Q = zeros(1,0);  g0 = zeros(1,0);
    if ~isfield(ds,'mfem') || ~isfield(ds.mfem,'freqs')
        warning('PlotMechQvsFreq:noMech', ...
                'No ds.mfem.freqs: there are no mechanical modes to plot.');
        return
    end
    mfem  = ds.mfem;
    freqs = reshape(mfem.freqs, 1, []);
    n     = numel(freqs);
    if isfield(mfem,'QAll') && numel(mfem.QAll) == n
        Q = reshape(mfem.QAll, 1, []);
    else
        warning('PlotMechQvsFreq:noQ', ...
                ['No ds.mfem.QAll: the mechanical Q is only computed with ' ...
                 'P.solveMechPML = 1 (or a low-reflecting end).']);
        Q = NaN(1,n);
    end

    g0 = NaN(1,n);
    if isfield(ds,'cpl') && isfield(ds.cpl,'gOM') && ~isempty(ds.cpl.gOM)
        G = abs(real(ds.cpl.gOM));          % (optical solution, mechanical solution)
        if isempty(oSol)
            if isfield(ds.cpl,'oSol') && isscalar(ds.cpl.oSol) && ...
                    ds.cpl.oSol >= 1 && ds.cpl.oSol <= size(G,1)
                oSol = ds.cpl.oSol;
            else
                [~, oSol] = max(max(G, [], 2));
            end
        elseif oSol < 1 || oSol > size(G,1) || oSol ~= round(oSol)
            error('PlotMechQvsFreq:badOSol', ...
                  'oSol = %g is not a row of ds.cpl.gOM (%d rows).', oSol, size(G,1));
        end
        % gOM is indexed by absolute solution number and is zero-filled for
        % the modes CalcGOM did not visit; it visits mfem.locInd only.
        done = 1:min(n, size(G,2));
        if isfield(mfem,'locInd') && ~isempty(mfem.locInd)
            done = intersect(done, mfem.locInd(:)');
        end
        g0(done) = G(oSol, done);
    end
end

% -------------------------------------------------------------------------
function addTips(h, modeIdx, g0)
% Data tips: frequency, Q, solution number and g0 (cosmetic; never fatal).
    try
        h.DataTipTemplate.DataTipRows(1).Label = 'f (GHz)';
        h.DataTipTemplate.DataTipRows(2).Label = 'Q';
        h.DataTipTemplate.DataTipRows(end+1) = dataTipTextRow('mode', modeIdx(:)');
        h.DataTipTemplate.DataTipRows(end+1) = dataTipTextRow('|g0| (kHz)', g0(:)'/1e3);
    catch
    end
end
