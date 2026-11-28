function S = loadOmcV2FabRun2(saveMat)
%LOADOMCV2FABRUN2 Collect the "1D OMC fab run 2" data into one struct.
%
%   S = loadOmcV2FabRun2()       builds the struct from the omcV2_*_fit.csv
%                                files in this folder.
%   S = loadOmcV2FabRun2(true)   also saves it as omcV2_fabRun2.mat here.
%
%   Source: Notion page "1D OMC fab run 2"
%   (https://app.notion.com/p/38ab9a6e3b728014b0d3c4fd3513bd17).
%
%   All lengths in S are in nm (areas in nm^2, angles in degrees, optical
%   wavelength in nm, mechanical frequency in GHz).
%
%   The CSVs are ImageJ "Analyze Particles" results from SEM images of the
%   holes, one row per fitted hole. fit.raw is the CSV exactly as stored:
%   its length columns are in nm when the image was calibrated
%   (rawUnit = 'nm') and in pixels otherwise (rawUnit = 'px'); FeretX/FeretY
%   are always pixel coordinates in ImageJ. fit.holes is always in nm.
%   For a pixel-unit fit, nmPerPx is estimated from a calibrated fit of
%   the same device by matching the mirror-region hole pitch (mean of the
%   three largest pitches in each image); scaleSource records which one.
%
%   The beam runs along the image x axis and the fitted ellipses have
%   Angle ~ 90 deg, so Major is the hole extent across the beam (hy) and
%   Minor the extent along the beam (hx). These are given as hy and hx in
%   S.devices(k).sem.fits(m).holes, sorted by XM (left to right).
%
%   Fields:
%     S.design   the GDS sweep (nominal parameters and the a/MN/w lists)
%     S.devices  one entry per measured device: dose, label, decoded GDS
%                parameters, measured optical/mechanical resonances and
%                SEM results (thickness, width, hole fits)

if nargin < 1, saveMat = false; end
here = fileparts(mfilename('fullpath'));

%% Design (GDS sweep), all lengths in nm
d.a_nominal        = 529;
d.hx               = 196*0.74;     % holes shrunk to 74% of design
d.hy               = 578*0.74;
d.holeShrink       = 0.74;
d.tether_width     = 1000 + 120;
d.tethL            = 20e3;
d.trenchW          = 20e3;
d.tetherW          = 6e3;
d.retro_taper_length = 55e3;
d.TN               = 8;
d.MN_Right         = 18;
d.WN               = 5;
d.C_lattice_tapering_prefactor = 1 - 0.17;
d.oblong           = 2.7;
d.hx_tapering_prefactor = d.C_lattice_tapering_prefactor^(1 - d.oblong);
d.hy_tapering_prefactor = d.C_lattice_tapering_prefactor^(1 + d.oblong);
d.taper_holes      = true;
d.add_clamp        = false;
d.addCenterSpace   = false;
d.centerSpacing    = 0;
d.a_list           = [503 529 542];
d.MN_left_list     = [3 5 7 9 11];
d.beam_width_list  = [750+80, 750+120];   % width bias 80 / 120 nm
d.labelFormat      = 'a%dMN%dw%d';  % a index (0-based), MN_Left, w index (0-based)
d.targetThickness = 283;             % excluding the extra from the iso etch
S.design = d;
S.name   = '1D OMC fab run 2';
S.source = 'https://app.notion.com/p/38ab9a6e3b728014b0d3c4fd3513bd17';

%% Measured devices: {dose, label, lambda_opt_nm, f_mech_GHz}
%  NaN = not recorded on the Notion page
meas = {
    470, 'a2MN3w0', 1576.9, 8.95
    440, 'a0MN5w1', 1546.2, 8.54
    440, 'a1MN5w0', 1572.5, NaN
    460, 'a0MN3w1', 1532.0, 8.58
    470, 'a0MN5w0', 1583.9, 9.26
    430, 'a0MN3w1', NaN,    NaN
    };

%% SEM results per (dose, label)
%  fits: {csv file, SEM image it was taken from, length unit}
sem = struct('dose', {}, 'label', {}, 'thickness_nm', {}, 'width_nm', {}, ...
    'images', {}, 'fits', {});
sem(end+1) = struct('dose', 460, 'label', 'a0MN3w1', ...
    'thickness_nm', 331.5, 'width_nm', NaN, ...
    'images', {{'omcV2_27.tif'}}, ...
    'fits', {{'omcV2_22_fit.csv', 'omcV2_22.tif', 'nm'}});
sem(end+1) = struct('dose', 430, 'label', 'a0MN3w1', ...
    'thickness_nm', 327.44, 'width_nm', 767.5, ...
    'images', {{'omcV2_30.tif'}}, ...
    'fits', {{'omcV2_03_fit.csv', 'omcV2_03.tif', 'nm'
              'omcV2_01_fit.csv', 'omcV2_01.tif', 'px'
              'omcV2_04_fit.csv', 'omcV2_04.tif', 'nm'}});

%% Build the device array
for k = 1:size(meas, 1)
    dev = struct();
    dev.dose  = meas{k, 1};
    dev.label = meas{k, 2};
    dev.gds   = decodeLabel(dev.label, d);
    dev.lambda_opt_nm = meas{k, 3};
    dev.f_mech_GHz    = meas{k, 4};

    dev.sem = struct('thickness_nm', NaN, 'width_nm', NaN, ...
        'images', {{}}, 'fits', struct([]));
    m = find([sem.dose] == dev.dose & strcmpi({sem.label}, dev.label));
    if ~isempty(m)
        dev.sem.thickness_nm = sem(m).thickness_nm;
        dev.sem.width_nm     = sem(m).width_nm;
        dev.sem.images       = sem(m).images;
        f = sem(m).fits;
        for j = 1:size(f, 1)
            fit = readFit(fullfile(here, f{j, 1}), f{j, 3});
            fit.image = f{j, 2};
            if j == 1
                dev.sem.fits = fit;
            else
                dev.sem.fits(j) = fit;
            end
        end
        dev.sem.fits = calibratePixelFits(dev.sem.fits);
    end
    S.devices(k) = dev; %#ok<AGROW>
end

if saveMat
    save(fullfile(here, 'omcV2_fabRun2.mat'), 'S');
end
end

function g = decodeLabel(label, d)
% 'a0MN3w1' -> GDS parameters (nm)
tok = sscanf(lower(label), 'a%dmn%dw%d');
g.aIdx       = tok(1);
g.MN_Left    = tok(2);
g.wIdx       = tok(3);
g.a          = d.a_list(g.aIdx + 1);
g.beam_width = d.beam_width_list(g.wIdx + 1);
g.hx         = d.hx;
g.hy         = d.hy;
g.TN         = d.TN;
g.MN_Right   = d.MN_Right;
g.WN         = d.WN;
end

function fit = readFit(csvFile, lengthUnit)
opts = detectImportOptions(csvFile, 'VariableNamingRule', 'modify');
w = warning('off', 'MATLAB:table:ModifiedAndSavedVarnames');
T = readtable(csvFile, opts);
warning(w);
T.Properties.VariableNames{1} = 'idx';
T.Properties.VariableNames = strrep(T.Properties.VariableNames, 'Circ_', 'Circ');
T.Label = string(T.Label);

[~, order] = sort(T.XM);
holes = table();
holes.idx      = T.idx(order);
holes.x        = T.XM(order);
holes.y        = T.YM(order);
holes.hx       = T.Minor(order);     % along the beam
holes.hy       = T.Major(order);     % across the beam
holes.area     = T.Area(order);
holes.angle    = T.Angle(order);
holes.solidity = T.Solidity(order);
holes.circ     = T.Circ(order);
holes.pitch    = [NaN; diff(holes.x)];
% Solidity < 0.9 marks a blob that is not a single clean ellipse
% (merged or clipped hole); treat its fit with care.
holes.suspect  = holes.solidity < 0.9;

[~, name, ext] = fileparts(csvFile);
fit.file        = [name ext];
fit.image       = '';
fit.rawUnit     = lengthUnit;
fit.nmPerPx     = NaN;
fit.scaleSource = '';
if strcmp(lengthUnit, 'nm')
    fit.scaleSource = 'SEM calibration';
end
fit.raw         = T;
fit.holes       = holes;
end

function fits = calibratePixelFits(fits)
% Put pixel-unit fits into nm using a calibrated fit of the same device.
isPx = strcmp({fits.rawUnit}, 'px');
ref  = find(~isPx, 1);
for j = find(isPx)
    if isempty(ref)
        warning('loadOmcV2FabRun2:noScale', ...
            '%s is in pixels and has no calibrated fit to scale from.', fits(j).file);
        continue
    end
    s = mirrorPitch(fits(ref).holes) / mirrorPitch(fits(j).holes);
    h = fits(j).holes;
    h{:, {'x', 'y', 'hx', 'hy', 'pitch'}} = h{:, {'x', 'y', 'hx', 'hy', 'pitch'}} * s;
    h.area = h.area * s^2;
    fits(j).holes       = h;
    fits(j).nmPerPx     = s;
    fits(j).scaleSource = sprintf('mirror pitch matched to %s', fits(ref).file);
end
end

function p = mirrorPitch(holes)
pv = sort(holes.pitch(~isnan(holes.pitch)), 'descend');
p  = mean(pv(1:min(3, numel(pv))));
end
