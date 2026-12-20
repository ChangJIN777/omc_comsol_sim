function G = breathingGap(F, fy, opt)
%BREATHINGGAP  Largest-ratio gap with a breathing (y-polarized) edge band.
%
%   G   = breathingGap(F, fy)
%   G   = breathingGap(F, fy, opt)
%   opt = breathingGap('defaults')
%
%   The rule of python-scripts/scripts/run_opt_comsol.py (breathing_gap,
%   :231-261) on top of src/bandgap.py all_gaps (:90-124):
%     - sort the frequencies of every k-point (fy is carried along);
%     - a gap lies between sorted columns i and i+1 when
%       max_k F(:,i) < min_k F(:,i+1);
%     - its centre must lie in opt.fWindow;
%     - candidates are ranked by ratio = width/centre, largest first;
%     - the first one with max(mean_k fy(:,i), mean_k fy(:,i+1)) >=
%       opt.fyThresh wins. Only ONE edge band has to be breathing.
%
%   INPUTS
%     F     [nk x nbands] frequencies in Hz of ONE sector (y-even), e.g.
%           ds.sym.F of solveBands. NaN entries are ignored.
%     fy    [nk x nbands], same layout as F: the fraction
%           sum|v|^2 / sum(|u|^2+|v|^2+|w|^2) of each mode, v = displacement
%           along the beam width y (runBands with P.exportFy = 1 -> ds.fy).
%     opt   struct, all fields optional:
%       fyThresh  default 0.5
%       fWindow   [lo hi] Hz for the gap centre, default [2.5e9 20e9]
%
%   OUTPUT  struct G
%     midGap, gapSize (Hz), gapRat (= gapSize/midGap); 0 when there is none
%     lowerBand   sorted column index i of the band below the gap (0 = none)
%     fyEdge      [fyMean(i) fyMean(i+1)] of the chosen gap (NaN = none)
%     candidates  table of every gap in the window, largest ratio first:
%                 lowerBand, midGap, gapSize, gapRat, fyLower, fyUpper
%     status      'ok' | 'no_gap'
%
%   See also FINDGAPS, OMCSCOREGP, BAYESOPTUNITCELL.

if nargin == 1 && (ischar(F) || isstring(F)) && strcmp(F, 'defaults')
    G = struct('fyThresh', 0.5, 'fWindow', [2.5e9 20e9]);
    return;
end
narginchk(2, 3);
def = breathingGap('defaults');
if nargin < 3 || isempty(opt), opt = struct(); end
fn = fieldnames(def);
for k = 1:numel(fn)
    if ~isfield(opt, fn{k}) || isempty(opt.(fn{k}))
        opt.(fn{k}) = def.(fn{k});
    end
end
validateattributes(F, {'numeric'}, {'2d', 'real', 'nonempty'}, mfilename, 'F');
if ~isequal(size(fy), size(F))
    error('breathingGap:sizeMismatch', ...
        'fy is %s but F is %s; they must have the same layout.', ...
        mat2str(size(fy)), mat2str(size(F)));
end

[nk, nb]  = size(F);
[Fs, col] = sort(F, 2);                         % NaN sorts last
row       = repmat((1:nk).', 1, nb);
fys       = fy(sub2ind([nk nb], row, col));
fyMean    = mean(fys, 1, 'omitnan');

lowerBand = zeros(0, 1);  midGap = zeros(0, 1);  gapSize = zeros(0, 1);
for i = 1:nb-1
    topLower = max(Fs(:, i),   [], 'omitnan');
    botUpper = min(Fs(:, i+1), [], 'omitnan');
    if ~(isfinite(topLower) && isfinite(botUpper)) || botUpper <= topLower
        continue;
    end
    centre = (topLower + botUpper)/2;
    if centre < opt.fWindow(1) || centre > opt.fWindow(2)
        continue;
    end
    lowerBand(end+1, 1) = i;                    %#ok<AGROW>
    midGap(end+1, 1)    = centre;               %#ok<AGROW>
    gapSize(end+1, 1)   = botUpper - topLower;  %#ok<AGROW>
end
gapRat = gapSize ./ midGap;
[~, order] = sort(gapRat, 'descend');
lowerBand = lowerBand(order);  midGap = midGap(order);
gapSize   = gapSize(order);    gapRat = gapRat(order);
fyLower   = reshape(fyMean(lowerBand), [], 1);
fyUpper   = reshape(fyMean(lowerBand + 1), [], 1);
G.candidates = table(lowerBand, midGap, gapSize, gapRat, fyLower, fyUpper);

k = find(max(fyLower, fyUpper) >= opt.fyThresh, 1, 'first');
if isempty(k)
    G.midGap = 0;  G.gapSize = 0;  G.gapRat = 0;
    G.lowerBand = 0;  G.fyEdge = [NaN NaN];
    G.status = 'no_gap';
else
    G.midGap = midGap(k);  G.gapSize = gapSize(k);  G.gapRat = gapRat(k);
    G.lowerBand = lowerBand(k);  G.fyEdge = [fyLower(k) fyUpper(k)];
    G.status = 'ok';
end
end
