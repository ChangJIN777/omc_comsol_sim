classdef HoleRib2GeomTest < matlab.unittest.TestCase
%HOLERIB2GEOMTEST  Pure-MATLAB tests of the 'holeRib2' geometry tables.
%   results = runtests('HoleRib2GeomTest');     (no COMSOL needed)
%   Reference numbers: notebook cell 9 (TN = 6), um, notebook frame, where the
%   true centre hole sits at x = -0.44240; the model frame puts it at 0.
%   The reference tables were computed from the notebook's MASK values (cavity
%   beam 0.87 um, holes hx 0.14504 / hy 0.42772 um). holeRib2DefaultParams uses
%   the unbiased DESIGN values instead, so the table tests build the mask
%   parameter set explicitly (maskParams); designDefaults tests the defaults.

    properties (Constant)
        um  = 1e-6;
        x0  = 0.44240e-6;        % notebook frame -> model frame shift
        tol = 1e-11;             % tables are rounded to 1e-5 um (ties at 5e-12)
    end

    methods (TestClassSetup)
        function paths(testCase)
            here = fileparts(mfilename('fullpath'));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(here));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fileparts(here), 'Position', 'end'));
        end
    end

    methods (Test, TestTags = {'PureMATLAB'})

        function sectionCellsMatchNotebook(testCase)
            P = holeRib2DefaultParams(struct());
            TR = rib2SectionCells(P.rib2R);
            TL = rib2SectionCells(P.rib2L);
            testCase.verifySize(TR, [25 4]);
            testCase.verifySize(TL, [25 4]);
            testCase.verifyEqual(TR([1 2 9 25],1)', [0 0.52613 4.37000 13.56712]*testCase.um, 'AbsTol', testCase.tol);
            testCase.verifyEqual(TR(1:3,2)', [0.52325 0.52900 0.53475]*testCase.um, 'AbsTol', testCase.tol);
            testCase.verifyEqual(TR(1:2,3)', [0.03922 0.04664]*testCase.um, 'AbsTol', testCase.tol);
            testCase.verifyEqual(TR(1:2,4)', [0.09158 0.10890]*testCase.um, 'AbsTol', testCase.tol);
            testCase.verifyEqual(TR(10:25,2:4), repmat([0.575 0.106 0.2475]*testCase.um, 16, 1), 'AbsTol', 1e-15);
            testCase.verifyEqual(TL([16 25],1)', [8.39212 13.33425]*testCase.um, 'AbsTol', 2*testCase.tol);
            testCase.verifyEqual(TL(17:25,2:4), flipud(TL(1:9,2:4)), 'AbsTol', 1e-15);
            testCase.verifyEqual(nnz(abs(TL(:,2) - 0.575e-6) < 1e-15), 7);   % 5 + 2 full cells
        end

        function holesMatchNotebook(testCase)
            P = createHoleRib2Geom(HoleRib2GeomTest.maskParams());
            D = P.dev;
            testCase.verifySize(D.holes, [39 3]);
            idx  = [1 2 5 6 11 16 17 21 22 39];          % 1-based = notebook i + 1
            xRef = [-8.08513 -7.56465 -5.99114 -5.46261 -2.82094 -0.44240 0 1.93614 2.46181 11.45481];
            testCase.verifyEqual(D.holes(idx,1)', xRef*testCase.um + testCase.x0, 'AbsTol', 2*testCase.tol);
            testCase.verifyEqual(D.holeLat(1:5)', [0.52001 0.52094 0.52317 0.52583 0.52806]*testCase.um, 'AbsTol', testCase.tol);
            testCase.verifyEqual(D.holes(1:5,2)', [0.10000 0.11126 0.12252 0.13378 0.14504]*testCase.um, 'AbsTol', testCase.tol);
            testCase.verifyEqual(D.holes(11:16,2)', [0.14904 0.15905 0.17207 0.18508 0.19509 0.19909]*testCase.um, 'AbsTol', testCase.tol);
            testCase.verifyEqual(D.holes(11:16,3)', [0.41194 0.37248 0.32119 0.26990 0.23044 0.21466]*testCase.um, 'AbsTol', testCase.tol);
            testCase.verifyEqual(D.holes(17:21,2:3), flipud(D.holes(11:15,2:3)), 'AbsTol', 1e-15);
            % legacy fields
            testCase.verifyEqual(P.holeatctr, 1);
            testCase.verifyEqual(P.hx_hole(1), D.holes(16,2));
            testCase.verifyEqual(P.a_hole(2), 0.44240e-6, 'AbsTol', testCase.tol);
            testCase.verifyEqual(P.w, 870e-9, 'AbsTol', 1e-15);
        end

        function layoutMatchesNotebook(testCase)
            P = createHoleRib2Geom(HoleRib2GeomTest.maskParams());
            D = P.dev;  nmTol = 1e-9;                    % layout numbers have 3 decimals
            testCase.verifyEqual(D.xL, -26.472e-6 + testCase.x0, 'AbsTol', nmTol);
            testCase.verifyEqual(D.xR,  29.100e-6 + testCase.x0, 'AbsTol', nmTol);
            testCase.verifyEqual([D.wL D.wR], [870 750]*1e-9, 'AbsTol', 1e-15);
            testCase.verifyEqual(numel(D.blocks), 5);
            testCase.verifyEqual([D.blocks.isShield], logical([0 1 0 1 0]));
            testCase.verifyEqual([D.blocks.isCavity], logical([0 0 1 0 0]));
            edges = [D.blocks(2).x([1 end])' D.blocks(4).x([1 end])'];
            testCase.verifyEqual(edges, [-23.472 -9.614 12.984 27.100]*testCase.um + testCase.x0, 'AbsTol', nmTol);
            cav = D.seg(D.seg(:,5) == 4, 1:2);
            testCase.verifyEqual(cav, [-8.614 11.984]*testCase.um + testCase.x0, 'AbsTol', nmTol);
            cL = D.cells(D.cells(:,7) < 0, :);  cR = D.cells(D.cells(:,7) > 0, :);
            testCase.verifySize(cL, [25 7]);  testCase.verifySize(cR, [25 7]);
            testCase.verifyEqual(cL(1,1), -23.21000e-6 + testCase.x0, 'AbsTol', 2*testCase.tol);
            testCase.verifyEqual(cR(1,1),  13.24543e-6 + testCase.x0, 'AbsTol', 2*testCase.tol);
            testCase.verifyEqual(cR(1,3:4), [0.03922 0.09158]*testCase.um, 'AbsTol', testCase.tol);   % taper at the cavity
            testCase.verifyEqual(cR(end,3:4), [0.106 0.2475]*testCase.um, 'AbsTol', 1e-15);           % mirror at the bulk
            testCase.verifyEqual(D.notch(:,2), 375e-9*ones(50,1), 'AbsTol', 1e-15);
            testCase.verifyEqual(numel(D.blocks(2).x), 2);                                            % flat run collapsed
        end

        function tn8Layout(testCase)
            P0 = HoleRib2GeomTest.maskParams();  P0.cav.TN = 8;
            D = createHoleRib2Geom(P0).dev;
            testCase.verifySize(D.holes, [43 3]);
            cav = D.seg(D.seg(:,5) == 4, 1:2);
            testCase.verifyEqual(cav, [-9.581 12.953]*testCase.um + 0.44100e-6, 'AbsTol', 1e-9);
        end

        function symmetrisedHalf(testCase)
            P0 = HoleRib2GeomTest.maskParams();  P0.symX = 1;
            D = createHoleRib2Geom(P0).dev;
            testCase.verifyEqual(D.xL, 0);
            testCase.verifyEqual(numel(D.blocks), 3);
            testCase.verifySize(D.holes, [24 3]);
            testCase.verifyEqual(D.holes(1,1), 0, 'AbsTol', 1e-15);
            testCase.verifyTrue(all(D.cells(:,7) > 0));
        end

        function jsonRoundTrip(testCase)
            import matlab.unittest.fixtures.TemporaryFolderFixture
            tmp = testCase.applyFixture(TemporaryFolderFixture);
            P = createHoleRib2Geom(HoleRib2GeomTest.maskParams());   % has transition segments
            R = P.devRaw;  u = 1e6;  off = 0.4424;       % write in an offset frame, um
            kinds = {'strip','transition','cell','cavity_beam'};
            for k = size(R.seg,1):-1:1
                seg(k) = struct('x0',R.seg(k,1)*u-off, 'x1',R.seg(k,2)*u-off, ...
                    'w0',R.seg(k,3)*u, 'w1',R.seg(k,4)*u, 'kind',kinds{R.seg(k,5)});
            end
            G.thickness = 0.33;
            G.beam_segments = seg;
            G.holes = struct('x',R.holes(:,1)*u-off, 'a',R.holes(:,2)*u, ...
                'hx',R.holes(:,3)*u, 'hy',R.holes(:,4)*u, 'x_cavity_centre',-off);
            names = {'left',-1; 'right',1};
            for s = 1:2
                c = R.cells(R.cells(:,7) == names{s,2}, :);
                % one struct array per side (built fresh, so the counts may differ)
                cl = struct('x',num2cell(c(:,1)*u-off), 'a',num2cell(c(:,2)*u), ...
                    'notchHx',num2cell(c(:,3)*u), 'notchHy',num2cell(c(:,4)*u), ...
                    'wL',num2cell(c(:,5)*u), 'wR',num2cell(c(:,6)*u));
                G.rib2.(names{s,1}).cells = cl;
            end
            file = fullfile(tmp.Folder, 'dev.json');
            fid = fopen(file, 'w');  fwrite(fid, jsonencode(G));  fclose(fid);
            PJ = createHoleRib2Geom(struct('th',330e-9,'rxtal',0,'geomJSON',file));   % JSON: no cav defaults
            testCase.verifyEqual(PJ.dev.holes, P.dev.holes, 'AbsTol', 1e-13);
            testCase.verifyEqual(PJ.dev.notch, P.dev.notch, 'AbsTol', 1e-13);
            testCase.verifyEqual(PJ.dev.seg,   P.dev.seg,   'AbsTol', 1e-13);
            testCase.verifyEqual(numel(PJ.dev.blocks), 5);
        end

        function designDefaults(testCase)
            % Defaults are the unbiased design values: no width transitions, the
            % cavity beam joins the rib2 cells directly, every cell validates.
            for rx = [0 45]
                P = createHoleRib2Geom(struct('th',330e-9,'rxtal',rx,'anisoMat',1));
                D = P.dev;
                testCase.verifyEqual([P.cav.w P.cav.hx P.cav.hy], [750 196 578]*1e-9, 'AbsTol', 1e-15);
                testCase.verifyEqual([P.rib2L.beamW P.rib2R.beamW], [750 750]*1e-9, 'AbsTol', 1e-15);
                testCase.verifyEqual([P.rib2R.a P.rib2R.notchHx P.rib2R.notchHy], [575 106 247.5]*1e-9, 'AbsTol', 1e-15);
                testCase.verifyFalse(any(D.seg(:,5) == 2), 'transition segment present');
                testCase.verifyEqual(D.wCav, P.rib2R.beamW, 'AbsTol', 1e-15);
                testCase.verifyEqual(P.w, 750e-9, 'AbsTol', 1e-15);
                testCase.verifyEqual(D.seg(:,3:4), 750e-9*ones(size(D.seg,1),2), 'AbsTol', 1e-15);
                testCase.verifyEqual(D.notch(:,2), 375e-9*ones(50,1), 'AbsTol', 1e-15);
                % outline contiguous: segments and blocks butt
                testCase.verifyLessThan(max(abs(D.seg(2:end,1) - D.seg(1:end-1,2))), 1e-15);
                nB = numel(D.blocks);
                testCase.verifyEqual(nB, 5);
                for b = 1:nB
                    testCase.verifyEqual(D.blocks(b).hw, 375e-9*ones(2,1), 'AbsTol', 1e-15);   % flat
                end
                for b = 1:nB-1
                    testCase.verifyEqual(D.blocks(b+1).x(1), D.blocks(b).x(end), 'AbsTol', 1e-15);
                end
                testCase.verifyEqual([D.blocks.isShield], logical([0 1 0 1 0]));
                testCase.verifyEqual([D.blocks.isCavity], logical([0 0 1 0 0]));
                % cavity buffer (= a) straight into the first rib2 cell on each side
                cav = D.seg(D.seg(:,5) == 4, 1:2);
                testCase.verifySize(cav, [1 2]);
                testCase.verifyEqual(D.blocks(3).x([1 end])', cav, 'AbsTol', 1e-15);
                testCase.verifyEqual(cav(1), D.holes(1,1) - P.cav.a, 'AbsTol', 1e-15);
                testCase.verifyEqual(cav(2), D.holes(end,1) + P.cav.a, 'AbsTol', 1e-15);
                cL = D.cells(D.cells(:,7) < 0, :);  cR = D.cells(D.cells(:,7) > 0, :);
                testCase.verifyEqual(cR(1,1) - cR(1,2)/2, cav(2), 'AbsTol', 1e-15);
                testCase.verifyEqual(cL(end,1) + cL(end,2)/2, cav(1), 'AbsTol', 1e-15);
                % createHoleRib2Geom validated every cell (anisoMat = 1, so rxtal
                % is checked too); repeat it explicitly here
                for k = 1:size(D.cells,1)
                    V = struct('a',D.cells(k,2), 'th',P.th, 'beamW',D.cells(k,5), ...
                        'notchHx',D.cells(k,3), 'notchHy',D.cells(k,4), ...
                        'minFeature',P.minFeature, 'mbeveny',1, 'rxtal',rx, 'anisoMat',1);
                    validateRib2Params(V);
                end
            end
        end

        function errors(testCase)
            testCase.verifyError(@() createHoleRib2Geom(struct('rxtal',0)), 'holeRib2:missingFields');
            testCase.verifyError(@() createHoleRib2Geom(struct('th',330e-9)), 'holeRib2:missingFields');
            P0 = struct('th',330e-9,'rxtal',0);  P0.rib2R.notchHy = 380e-9;  P0.rib2R.nTaper = 0;      % >= beamW/2; no taper so notchSeversBeam fires first
            testCase.verifyError(@() createHoleRib2Geom(P0), 'rib2:notchSeversBeam');
            P1 = struct('th',330e-9,'rxtal',10,'anisoMat',1);
            testCase.verifyError(@() createHoleRib2Geom(P1), 'rib2:rxtalBreaksMirror');
        end

        function fileBaseDistinguishesDevices(testCase)
            base = struct('th',330e-9,'rxtal',0,'celltype','holeRib2','xsect','rect', ...
                'mevenx',0,'meveny',1,'mevenz',1);
            A = CreateFileBase(base);
            B = base;  B.symX = 1;       B = CreateFileBase(B);
            C = base;  C.cav.TN = 8;     C = CreateFileBase(C);
            testCase.verifyNotEqual(A.fileBase, B.fileBase);
            testCase.verifyNotEqual(A.fileBase, C.fileBase);
            testCase.verifyTrue(startsWith(A.fileBase, 'th330nm_holeRib2_gen_'));
        end

        function cavityShieldSpacing(testCase)
            % P.lay.cavBufL / cavBufR move each shield; default = P.cav.a
            base = struct('th',330e-9,'rxtal',0);
            P0 = createHoleRib2Geom(base);  D0 = P0.dev;
            testCase.verifyFalse(isfield(P0.lay,'cavBufL'));       % not added by default
            % explicit default (= a) and [] give the same device
            PA = base;  PA.lay.cavBufL = P0.cav.a;  PA.lay.cavBufR = [];
            DA = createHoleRib2Geom(PA).dev;
            testCase.verifyEqual(DA.seg, D0.seg, 'AbsTol', 1e-15);
            testCase.verifyEqual(DA.cells, D0.cells, 'AbsTol', 1e-15);
            % right buffer 2 um: right shield and strip shift by 2 um - a, left unchanged
            b = 2e-6;  sh = b - P0.cav.a;
            PB = base;  PB.lay.cavBufR = b;
            DB = createHoleRib2Geom(PB).dev;
            cav = DB.seg(DB.seg(:,5) == 4, :);
            testCase.verifyEqual(cav(2), max(DB.holes(:,1)) + b, 'AbsTol', 1e-15);
            testCase.verifyEqual(cav(1), D0.seg(D0.seg(:,5) == 4, 1), 'AbsTol', 1e-15);
            R0 = D0.cells(:,7) > 0;  RB = DB.cells(:,7) > 0;
            testCase.verifyEqual(DB.cells(RB,1), D0.cells(R0,1) + sh, 'AbsTol', 1e-13);
            testCase.verifyEqual(DB.cells(~RB,:), D0.cells(~R0,:), 'AbsTol', 1e-15);
            testCase.verifyEqual(DB.cells(find(RB,1),1) - DB.cells(find(RB,1),2)/2, cav(2), 'AbsTol', 1e-13);
            testCase.verifyEqual(DB.xR, D0.xR + sh, 'AbsTol', 1e-13);
            testCase.verifyEqual(DB.xL, D0.xL, 'AbsTol', 1e-15);
            testCase.verifyEqual(DB.holes, D0.holes, 'AbsTol', 1e-15);
            testCase.verifyLessThan(max(abs(DB.seg(2:end,1) - DB.seg(1:end-1,2))), 1e-15);
            % left buffer: left shield shifts outward
            PC = base;  PC.lay.cavBufL = 1.5e-6;
            DC = createHoleRib2Geom(PC).dev;
            L0 = D0.cells(:,7) < 0;  LC = DC.cells(:,7) < 0;
            testCase.verifyEqual(DC.cells(LC,1), D0.cells(L0,1) - (1.5e-6 - P0.cav.a), 'AbsTol', 1e-13);
            % too short (gap < minFeature) and invalid values error
            PD = base;  PD.lay.cavBufR = P0.cav.hx/2 + 10e-9;
            testCase.verifyError(@() createHoleRib2Geom(PD), 'holeRib2:cavBufTooShort');
            PE = base;  PE.lay.cavBufL = -1e-6;
            testCase.verifyError(@() createHoleRib2Geom(PE), 'MATLAB:createHoleRib2Geom:expectedPositive');
            % file name: a new buffer gives a new name, the default device keeps its own
            fb = @(Q) CreateFileBase(setfield(setfield(setfield(Q,'celltype','holeRib2'), ...
                'xsect','rect'),'mevenx',0)).fileBase;
            base2 = base;  base2.meveny = 1;  base2.mevenz = 1;
            PF = base2;  PF.lay.cavBufR = b;
            testCase.verifyNotEqual(fb(PF), fb(base2));
        end

        function noCavityButtedShields(testCase)
            % P.cav = [], centerLen = 0 (default): the two shields butt at x = 0
            P0 = struct('th',330e-9,'rxtal',0);  P0.cav = [];
            P = createHoleRib2Geom(P0);  D = P.dev;
            testCase.verifyEqual(P.lay.centerLen, 0);
            testCase.verifyFalse(D.hasCavity);
            testCase.verifyFalse(any([D.blocks.isCavity]));
            testCase.verifyFalse(any(D.seg(:,5) == 4));
            testCase.verifySize(D.holes, [0 3]);
            testCase.verifySize(D.holeLat, [0 1]);
            % contiguous outline, constant width, no transition
            testCase.verifyLessThan(max(abs(D.seg(2:end,1) - D.seg(1:end-1,2))), 1e-15);
            testCase.verifyEqual(D.seg(:,3:4), 750e-9*ones(size(D.seg,1),2), 'AbsTol', 1e-15);
            testCase.verifyFalse(any(D.seg(:,5) == 2));
            % [stripL] [rib2L rib2R] [stripR]: butted shields are ONE shield block
            testCase.verifyEqual(numel(D.blocks), 3);
            testCase.verifyEqual([D.blocks.isShield], logical([0 1 0]));
            cL = D.cells(D.cells(:,7) < 0, :);  cR = D.cells(D.cells(:,7) > 0, :);
            testCase.verifySize(cL, [25 7]);  testCase.verifySize(cR, [25 7]);
            testCase.verifyEqual(cL(end,1) + cL(end,2)/2, 0, 'AbsTol', 1e-15);   % x = 0 at the joint
            testCase.verifyEqual(cR(1,1) - cR(1,2)/2, 0, 'AbsTol', 1e-15);
            testCase.verifyEqual(D.xL, -(sum(cL(:,2)) + P.lay.stripL), 'AbsTol', 1e-13);
            testCase.verifyEqual(D.xR,   sum(cR(:,2)) + P.lay.stripR,  'AbsTol', 1e-13);
            % the shields themselves are those of the device with a cavity
            Dc = createHoleRib2Geom(struct('th',330e-9,'rxtal',0)).dev;
            testCase.verifyTrue(Dc.hasCavity);
            testCase.verifyEqual(D.cells(:,2:7), Dc.cells(:,2:7), 'AbsTol', 1e-15);
            % legacy fields read downstream
            testCase.verifyEqual(P.holeatctr, 0);
            testCase.verifyEqual(P.w, 750e-9, 'AbsTol', 1e-15);
            testCase.verifyEqual(D.wCav, 750e-9, 'AbsTol', 1e-15);
            testCase.verifyEqual(P.a, 575e-9, 'AbsTol', 1e-15);
            testCase.verifyEmpty(P.hx_hole);
            testCase.verifyEmpty(P.geomHalf);
            testCase.verifyEqual(P.beamLen, D.xR - D.xL);
            testCase.verifyEqual(P.beamLenHalf, D.xR);
        end

        function noCavityCentreSegment(testCase)
            % centerLen > 0: plain beam centred on x = 0 between the two shields
            Lc = 1.5e-6;
            P0 = struct('th',330e-9,'rxtal',0);  P0.cav = [];  P0.lay.centerLen = Lc;
            P = createHoleRib2Geom(P0);  D = P.dev;
            testCase.verifyLessThan(max(abs(D.seg(2:end,1) - D.seg(1:end-1,2))), 1e-15);
            testCase.verifyEqual(numel(D.blocks), 5);
            testCase.verifyEqual([D.blocks.isShield], logical([0 1 0 1 0]));
            testCase.verifyFalse(any([D.blocks.isCavity]));
            ctr = D.seg(D.seg(:,1) < 0 & D.seg(:,2) > 0, :);
            testCase.verifyEqual(ctr, [-Lc/2 Lc/2 750e-9 750e-9 1], 'AbsTol', 1e-15);
            testCase.verifyEqual(D.blocks(3).x([1 end])', [-Lc/2 Lc/2], 'AbsTol', 1e-15);
            cL = D.cells(D.cells(:,7) < 0, :);  cR = D.cells(D.cells(:,7) > 0, :);
            testCase.verifyEqual(cL(end,1) + cL(end,2)/2, -Lc/2, 'AbsTol', 1e-15);
            testCase.verifyEqual(cR(1,1) - cR(1,2)/2, Lc/2, 'AbsTol', 1e-15);
            D0 = createHoleRib2Geom(struct('th',330e-9,'rxtal',0,'cav',[])).dev;
            testCase.verifyEqual(D.xR - D.xL, D0.xR - D0.xL + Lc, 'AbsTol', 1e-13);
            % centerW ~= beamW: one transition on each side of the centre segment
            P0.lay.centerW = 600e-9;
            P = createHoleRib2Geom(P0);  D = P.dev;
            testCase.verifyLessThan(max(abs(D.seg(2:end,1) - D.seg(1:end-1,2))), 1e-15);
            testCase.verifyLessThan(max(abs(D.seg(2:end,3) - D.seg(1:end-1,4))), 1e-15);
            tr = D.seg(D.seg(:,5) == 2, :);
            testCase.verifySize(tr, [2 5]);
            testCase.verifyEqual(tr(:,1:2), [-Lc/2-P.lay.transLen -Lc/2; Lc/2 Lc/2+P.lay.transLen], 'AbsTol', 1e-15);
            testCase.verifyEqual(tr(:,3:4), [750 600; 600 750]*1e-9, 'AbsTol', 1e-15);
            testCase.verifyEqual([D.wCav P.w], [600 600]*1e-9, 'AbsTol', 1e-15);
            testCase.verifyEqual([D.wL D.wR], [750 750]*1e-9, 'AbsTol', 1e-15);   % strips at the shield width
            testCase.verifyEqual(numel(D.blocks), 5);
            testCase.verifyEqual(D.notch(:,2), 375e-9*ones(50,1), 'AbsTol', 1e-15);
        end

        function noCavityOneShield(testCase)
            % P.cav = [] with one shield = []: strip - shield - strip
            P0 = struct('th',330e-9,'rxtal',0);  P0.cav = [];  P0.rib2L = [];
            P = createHoleRib2Geom(P0);  D = P.dev;
            testCase.verifySize(D.cells, [25 7]);
            testCase.verifyTrue(all(D.cells(:,7) > 0));
            testCase.verifyEqual(D.xL, -P.lay.stripL, 'AbsTol', 1e-15);
            testCase.verifyEqual(D.cells(1,1) - D.cells(1,2)/2, 0, 'AbsTol', 1e-15);
            testCase.verifyEqual([D.blocks.isShield], logical([0 1 0]));
            testCase.verifyLessThan(max(abs(D.seg(2:end,1) - D.seg(1:end-1,2))), 1e-15);
            P0 = struct('th',330e-9,'rxtal',0);  P0.cav = [];  P0.rib2R = [];
            D = createHoleRib2Geom(P0).dev;
            testCase.verifySize(D.cells, [25 7]);
            testCase.verifyTrue(all(D.cells(:,7) < 0));
            testCase.verifyEqual(D.xR, 2e-6, 'AbsTol', 1e-15);
            testCase.verifyEqual(D.cells(end,1) + D.cells(end,2)/2, 0, 'AbsTol', 1e-15);
            % symmetrised half of the two-shield device: rib2R and its mirror image
            P0 = struct('th',330e-9,'rxtal',0,'symX',1);  P0.cav = [];
            D = createHoleRib2Geom(P0).dev;
            testCase.verifyEqual(D.xL, 0);
            testCase.verifyTrue(all(D.cells(:,7) > 0));
            testCase.verifyEqual([D.blocks.isShield], logical([1 0]));
        end

        function noCavityErrors(testCase)
            P0 = struct('th',330e-9,'rxtal',0);  P0.cav = [];
            PA = P0;  PA.rib2L = [];  PA.rib2R = [];             % nothing left
            testCase.verifyError(@() createHoleRib2Geom(PA), 'holeRib2:noSections');
            PB = P0;  PB.rib2R = [];  PB.symX = 1;               % nothing at x >= 0 but a strip
            testCase.verifyError(@() createHoleRib2Geom(PB), 'holeRib2:noSections');
            PC = P0;  PC.solveOpt = 1;                           % no optics without a cavity
            testCase.verifyError(@() createHoleRib2Geom(PC), 'holeRib2:noCavityOptics');
            PD = P0;  PD.solveOpt = 0;  PD.calcG = 1;
            testCase.verifyError(@() createHoleRib2Geom(PD), 'holeRib2:noCavityOptics');
            PE = P0;  PE.lay.centerLen = -1e-6;
            testCase.verifyError(@() createHoleRib2Geom(PE), 'MATLAB:createHoleRib2Geom:expectedNonnegative');
            PF = P0;  PF.solveOpt = 0;  PF.calcG = 0;  PF.optRegion = 'cavity';   % unused without optics
            testCase.verifyFalse(createHoleRib2Geom(PF).dev.hasCavity);
        end

        function noCavityFileBase(testCase)
            base = struct('th',330e-9,'rxtal',0,'celltype','holeRib2','xsect','rect', ...
                'mevenx',0,'meveny',1,'mevenz',1);
            A = CreateFileBase(base);
            N = base;  N.cav = [];                 N = CreateFileBase(N);
            M = base;  M.cav = [];  M.lay.centerLen = 1e-6;   M = CreateFileBase(M);
            O = base;  O.cav = [];  O.rib2L = [];  O = CreateFileBase(O);
            testCase.verifyTrue(startsWith(N.fileBase, 'th330nm_holeRib2_gen_noCav_'));
            testCase.verifyFalse(contains(A.fileBase, 'noCav'));
            testCase.verifyNotEqual(N.fileBase, M.fileBase);
            testCase.verifyNotEqual(N.fileBase, O.fileBase);
            testCase.verifyTrue(contains(O.fileBase, '_gen_noCav_'));
            % a device with a cavity keeps its name: no centre fields in its P.lay
            testCase.verifyFalse(isfield(holeRib2DefaultParams(base).lay, 'centerLen'));
        end

        function noCavityJsonRoundTrip(testCase)
            % JSON without cavity_beam segment and without holes = shield-only file
            import matlab.unittest.fixtures.TemporaryFolderFixture
            tmp = testCase.applyFixture(TemporaryFolderFixture);
            P0 = struct('th',330e-9,'rxtal',0);  P0.cav = [];  P0.lay.centerLen = 0.8e-6;
            P = createHoleRib2Geom(P0);
            R = P.devRaw;  u = 1e6;  off = 3.21;          % write in an offset frame, um
            kinds = {'strip','transition','cell','cavity_beam'};
            for k = size(R.seg,1):-1:1
                seg(k) = struct('x0',R.seg(k,1)*u-off, 'x1',R.seg(k,2)*u-off, ...
                    'w0',R.seg(k,3)*u, 'w1',R.seg(k,4)*u, 'kind',kinds{R.seg(k,5)});
            end
            G.thickness = 0.33;
            G.beam_segments = seg;
            names = {'left',-1; 'right',1};
            for s = 1:2
                c = R.cells(R.cells(:,7) == names{s,2}, :);
                G.rib2.(names{s,1}).cells = struct('x',num2cell(c(:,1)*u-off), ...
                    'a',num2cell(c(:,2)*u), 'notchHx',num2cell(c(:,3)*u), ...
                    'notchHy',num2cell(c(:,4)*u), 'wL',num2cell(c(:,5)*u), 'wR',num2cell(c(:,6)*u));
            end
            file = fullfile(tmp.Folder, 'shield.json');           % no "holes" at all
            fid = fopen(file, 'w');  fwrite(fid, jsonencode(G));  fclose(fid);
            PJ = createHoleRib2Geom(struct('th',330e-9,'rxtal',0,'geomJSON',file));
            testCase.verifyFalse(PJ.dev.hasCavity);
            testCase.verifySize(PJ.dev.holes, [0 3]);
            testCase.verifyEqual(PJ.dev.seg,   P.dev.seg,   'AbsTol', 1e-13);   % x = 0 at the centre midpoint
            testCase.verifyEqual(PJ.dev.notch, P.dev.notch, 'AbsTol', 1e-13);
            testCase.verifyEqual(numel(PJ.dev.blocks), 5);
            G.holes = struct('x',[], 'a',[], 'hx',[], 'hy',[], 'x_cavity_centre',-off);
            file2 = fullfile(tmp.Folder, 'shield2.json');         % empty holes, explicit centre
            fid = fopen(file2, 'w');  fwrite(fid, jsonencode(G));  fclose(fid);
            PJ2 = createHoleRib2Geom(struct('th',330e-9,'rxtal',0,'geomJSON',file2));
            testCase.verifyEqual(PJ2.dev.seg, P.dev.seg, 'AbsTol', 1e-13);
            % holes without a cavity_beam segment stay an error
            G.holes = struct('x',-off, 'a',0.5, 'hx',0.2, 'hy',0.4, 'x_cavity_centre',-off);
            file3 = fullfile(tmp.Folder, 'bad.json');
            fid = fopen(file3, 'w');  fwrite(fid, jsonencode(G));  fclose(fid);
            testCase.verifyError(@() createHoleRib2Geom(struct('th',330e-9,'rxtal',0,'geomJSON',file3)), ...
                'holeRib2:noCavity');
        end
    end

    methods (Static)
        function P = maskParams()
            % The notebook's MASK parameter set (beam_width 0.750 + 0.12 um,
            % holes x 0.74) the reference tables were computed from.
            P = struct('th',330e-9, 'rxtal',0);
            P.cav.w  = 870e-9;
            P.cav.hx = 0.14504e-6;      % 0.196 * 0.74 um
            P.cav.hy = 0.42772e-6;      % 0.578 * 0.74 um
        end
    end
end
