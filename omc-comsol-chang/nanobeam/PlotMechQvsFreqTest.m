classdef PlotMechQvsFreqTest < matlab.unittest.TestCase
%PLOTMECHQVSFREQTEST  Pure-MATLAB tests of PlotMechQvsFreq (no COMSOL needed).
%   results = runtests('PlotMechQvsFreqTest');
%   Every figure is created with 'Visible','off' and closed at teardown.

    properties
        figs = gobjects(0);
    end

    methods (TestClassSetup)
        function paths(testCase)
            here = fileparts(mfilename('fullpath'));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(here));
        end
    end

    methods (TestMethodTeardown)
        function closeFigs(testCase)
            close(testCase.figs(isgraphics(testCase.figs)));
            testCase.figs = gobjects(0);
        end
    end

    methods (Access = private)
        function [fig, pass, info] = makePlot(testCase, varargin)
            [fig, pass, info] = PlotMechQvsFreq(varargin{:}, 'Visible', 'off');
            testCase.figs(end+1) = fig;
        end
    end

    methods (Static, Access = private)
        function ds = syntheticDs()
            % 6 solved modes; modes 2, 4, 5 localised; g_OM for those only
            ds.P.fileBase = 'synthetic_holeRib2';
            ds.P.extractLocMechModes = 1;
            ds.P.g0min = 80e3;
            ds.P.mQmin = 1e6;
            ds.mfem.freqs  = [8.1 8.3 8.5 8.6 8.7 8.9]*1e9;
            ds.mfem.QAll   = [1e2 5e6 3e7 2e6 1e4 4e1];
            ds.mfem.locInd = [2 4 5];
            gOM = zeros(2,5);                 % zero-filled, absolute indexing
            gOM(2,[2 4 5]) = [-120e3 30e3 200e3] + 1i*5;
            ds.cpl.gOM  = gOM;
            ds.cpl.oSol = 2;
        end
    end

    methods (Test, TestTags = {'PureMATLAB'})

        function starNeedsQandG(testCase)
            f  = [8.0 8.2 8.4 8.6]*1e9;
            Q  = [1e8 1e8 1e3 1e3];
            g0 = [100e3 10e3 100e3 10e3];
            [~, pass, info] = testCase.makePlot(f, Q, g0, 'mQmin', 1e6, 'g0min', 80e3);
            testCase.verifyEqual(pass, [true false false false]);
            testCase.verifyTrue(info.hasG);
            testCase.verifyEqual(numel(info.hStar.XData), 1);
            testCase.verifyEqual(info.hStar.XData, 8.0, 'AbsTol', 1e-12);
            testCase.verifyEqual(info.hStar.Marker, 'pentagram');
        end

        function starOnQAloneWithoutG(testCase)
            f = [8.0 8.2 8.4]*1e9;
            Q = [1e8 1e3 2e6];
            [~, pass, info] = testCase.makePlot(f, Q, [], 'mQmin', 1e6);
            testCase.verifyEqual(pass, [true false true]);
            testCase.verifyFalse(info.hasG);
            ttl = strjoin(cellstr(info.ax.Title.String), ' ');
            testCase.verifySubstring(ttl, 'g_OM not available');
            % g0 omitted altogether, and g0 all NaN, behave the same
            [~, pass2] = testCase.makePlot(f, Q, 'mQmin', 1e6);
            [~, pass3] = testCase.makePlot(f, Q, NaN(1,3), 'mQmin', 1e6);
            testCase.verifyEqual(pass2, pass);
            testCase.verifyEqual(pass3, pass);
        end

        function nanG0ForUncomputedModesFails(testCase)
            f  = [8.0 8.2 8.4]*1e9;
            Q  = [1e8 1e8 1e8];
            g0 = [NaN -90e3 NaN];             % sign of g0 does not matter
            [~, pass, info] = testCase.makePlot(f, Q, g0, 'mQmin', 1e6, 'g0min', 80e3);
            testCase.verifyEqual(pass, [false true false]);
            testCase.verifyEqual(info.nExcluded, 0);      % all three are drawn
            testCase.verifyEqual(numel(info.hKept.XData), 3);
        end

        function badQIsExcludedAndCounted(testCase)
            f = (8.0:0.1:8.5)*1e9;
            Q = [NaN Inf -5 0 1e7 1e2];
            [~, pass, info] = testCase.makePlot(f, Q, [], 'mQmin', 1e6);
            testCase.verifyEqual(pass, [false false false false true false]);
            testCase.verifyEqual(info.valid', [false false false false true true]);
            testCase.verifyEqual(info.nExcluded, 4);
            testCase.verifyEqual(sort(info.hKept.YData), [1e2 1e7]);
            testCase.verifyEqual(info.ax.YScale, 'log');
            testCase.verifyGreaterThan(info.ax.YLim(1), 0);
            ttl = strjoin(cellstr(info.ax.Title.String), ' ');
            testCase.verifySubstring(ttl, '4 mode(s) not shown');
        end

        function thresholdEdgeIsInclusive(testCase)
            f  = [8.0 8.1 8.2 8.3]*1e9;
            Q  = [1e6 1e6*(1-1e-12) 1e6 2e6];
            g0 = [80e3 80e3 80e3*(1-1e-12) 80e3];
            [~, pass] = testCase.makePlot(f, Q, g0, 'mQmin', 1e6, 'g0min', 80e3);
            testCase.verifyEqual(pass, [true false false true]);
        end

        function emptyInput(testCase)
            [fig, pass, info] = testCase.makePlot([], []);
            testCase.verifyTrue(isgraphics(fig, 'figure'));
            testCase.verifyEmpty(pass);
            testCase.verifyClass(pass, 'logical');
            testCase.verifyEmpty(info.hStar);
            testCase.verifyEqual(info.nExcluded, 0);
            testCase.verifyGreaterThan(info.ax.YLim(1), 0);
        end

        function emptyOrFailedDs(testCase)
            % RunNanobeamFEM returns ds = [] when the run failed
            [fig, pass] = testCase.verifyWarning( ...
                @() testCase.makePlot([]), 'PlotMechQvsFreq:noMech');
            testCase.verifyTrue(isgraphics(fig, 'figure'));
            testCase.verifyEmpty(pass);
            testCase.verifyWarning( ...
                @() testCase.makePlot([], 'mQmin', 1e5), 'PlotMechQvsFreq:noMech');
        end

        function allQInvalid(testCase)
            [~, pass, info] = testCase.makePlot([8 9]*1e9, [NaN NaN], [], 'mQmin', 1e6);
            testCase.verifyEqual(pass, [false false]);
            testCase.verifyEqual(info.nExcluded, 2);
            testCase.verifyEmpty(info.hKept);
            testCase.verifyEqual(info.hThr.Value, 1e6);
        end

        function figureIsInvisibleAndHasThresholdLine(testCase)
            [fig, ~, info] = testCase.makePlot([8 9]*1e9, [1e3 1e8], [], 'mQmin', 1e6);
            testCase.verifyEqual(char(fig.Visible), 'off');
            testCase.verifyEqual(info.hThr.Value, 1e6);
            testCase.verifyEqual(info.hThr.LineStyle, '--');
            testCase.verifyLessThan(info.ax.YLim(1), 1e3);
            testCase.verifyGreaterThan(info.ax.YLim(2), 1e8);
            testCase.verifyEqual(info.ax.XLabel.String, 'Mechanical frequency (GHz)');
        end

        function passKeepsInputOrientation(testCase)
            [~, passRow] = testCase.makePlot([8 9]*1e9,  [1e3 1e8],  [], 'mQmin', 1e6);
            [~, passCol] = testCase.makePlot([8;9]*1e9,  [1e3;1e8],  [], 'mQmin', 1e6);
            testCase.verifySize(passRow, [1 2]);
            testCase.verifySize(passCol, [2 1]);
        end

        function filteredModesGetLighterStyle(testCase)
            f = [8.0 8.2 8.4 8.6]*1e9;
            Q = [1e3 1e7 1e4 1e8];
            [~, pass, info] = testCase.makePlot(f, Q, [], 'mQmin', 1e6, 'locInd', [2 3]);
            testCase.verifyEqual(info.isLoc', [false true true false]);
            testCase.verifyEqual(info.hFiltered.XData, [8.0 8.6], 'AbsTol', 1e-12);
            testCase.verifyEqual(info.hKept.XData, [8.2 8.4], 'AbsTol', 1e-12);
            testCase.verifyEqual(info.hFiltered.MarkerFaceColor, 'none');
            % the star rule is thresholds only: a filtered-out mode can pass on Q
            testCase.verifyEqual(pass, [false true false true]);
        end

        function dsStructInput(testCase)
            ds = testCase.syntheticDs();
            [~, pass, info] = testCase.makePlot(ds);
            % thresholds from ds.P: mQmin 1e6, g0min 80e3
            % mode 2: Q 5e6, |g0| 120k -> pass.   mode 3: high Q, not computed.
            % mode 4: Q 2e6, |g0| 30k -> fail.    mode 5: |g0| 200k, Q 1e4 -> fail.
            testCase.verifyEqual(pass, [false true false false false false]);
            testCase.verifySize(pass, [1 6]);
            testCase.verifyEqual(info.g0', [NaN 120e3 NaN 30e3 200e3 NaN]);
            testCase.verifyEqual(info.isLoc', logical([0 1 0 1 1 0]));
            testCase.verifyEqual(info.mQmin, 1e6);
            testCase.verifyEqual(info.g0min, 80e3);
            % explicit options override ds.P
            [~, pass2] = testCase.makePlot(ds, 'mQmin', 1e3, 'g0min', 20e3);
            testCase.verifyEqual(pass2, logical([0 1 0 1 1 0]));
        end

        function dsWithoutOpticsStarsOnQ(testCase)
            ds = testCase.syntheticDs();
            ds = rmfield(ds, 'cpl');
            [~, pass, info] = testCase.makePlot(ds);
            testCase.verifyFalse(info.hasG);
            testCase.verifyEqual(pass, logical([0 1 1 1 0 0]));
        end

        function dsWithoutPMLHasNoQ(testCase)
            ds = testCase.syntheticDs();
            ds.mfem = rmfield(ds.mfem, 'QAll');
            [~, pass, info] = testCase.verifyWarning( ...
                @() testCase.makePlot(ds), 'PlotMechQvsFreq:noQ');
            testCase.verifyFalse(any(pass));
            testCase.verifyEqual(info.nExcluded, 6);
        end

        function dsFilterOffAndLocIndPastTheEnd(testCase)
            % extractLocMechModes = 0 sets locInd = 1:P.mneigs, which can be
            % longer than the list of modes COMSOL returned
            ds = testCase.syntheticDs();
            ds = rmfield(ds, 'cpl');
            ds.P.extractLocMechModes = 0;
            ds.mfem.locInd = 1:40;
            [~, ~, info] = testCase.makePlot(ds);
            testCase.verifyTrue(all(info.isLoc));
            testCase.verifyEmpty(info.hFiltered);
            % same out-of-range indices given explicitly are clipped
            [~, ~, info2] = testCase.makePlot(ds, 'locInd', [2 40]);
            testCase.verifyEqual(info2.isLoc', logical([0 1 0 0 0 0]));
        end

        function savesPngAndFigNextToOtherOutputs(testCase)
            tmp = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            ds = testCase.syntheticDs();
            datLoc = fullfile(tmp.Folder, 'out');          % no trailing separator, not yet created
            [~, ~, info] = testCase.makePlot(ds, 'datLoc', datLoc, 'savePlots', 1, 'saveFig', 1);
            expPng = fullfile(datLoc, 'synthetic_holeRib2_mechQvsFreq.png');
            expFig = fullfile(datLoc, 'synthetic_holeRib2_mechQvsFreq.fig');
            testCase.verifyEqual(info.pngFile, expPng);
            testCase.verifyEqual(exist(expPng, 'file'), 2);
            testCase.verifyEqual(exist(expFig, 'file'), 2);
            % nothing is saved by default
            [~, ~, info0] = testCase.makePlot(ds);
            testCase.verifyEmpty(info0.pngFile);
        end

        function inputErrors(testCase)
            testCase.verifyError(@() PlotMechQvsFreq([1 2 3]*1e9, [1 2], 'Visible', 'off'), ...
                'PlotMechQvsFreq:sizeMismatch');
            testCase.verifyError(@() PlotMechQvsFreq([1 2]*1e9, [1 2], [1 2 3], 'Visible', 'off'), ...
                'PlotMechQvsFreq:sizeMismatch');
            testCase.verifyError(@() PlotMechQvsFreq(), 'PlotMechQvsFreq:notEnoughInputs');
            testCase.verifyError(@() PlotMechQvsFreq([1 2]*1e9, [1e3 1e8], [], ...
                'savePlots', 1, 'Visible', 'off'), 'PlotMechQvsFreq:noDatLoc');
            close all hidden
        end
    end
end
