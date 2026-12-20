function G = completeGap(Fsec, opt)
%COMPLETEGAP  Largest-ratio COMPLETE gap of several symmetry sectors.
%
%   G   = completeGap(Fsec)
%   G   = completeGap(Fsec, opt)
%   opt = completeGap('defaults')
%
%   A complete gap is a frequency interval that no band of any sector enters
%   at any k. This function uses BAND CONTINUITY: within one sector the i-th
%   lowest frequency is a continuous function of k, so band i covers the whole
%   interval [min_k F_i, max_k F_i], also between the sampled k-points. The
%   covered set is the union of those intervals over all bands and sectors;
%   the gaps are what is left. (Treating every sampled frequency as a flat
%   line, as interval_gap in python-scripts/src/bandgap.py does, reports a
%   false gap between two k-samples of ONE dispersive band.)
%
%   THE LOWEST BANDS ARE REQUIRED. "The i-th lowest" is only the same band at
%   every k when each sector holds its LOWEST modes, i.e. the eigenvalue
%   search of the mechanical solve starts at (or very near) 0 Hz. With a
%   search centred at, say, 8 GHz the returned set starts at a different band
%   at different k, the columns are not bands, and the result is not valid.
%
%   TRUSTED CEILING. Only N bands per sector are known. Band N+1 of sector s
%   lies above band N at every k, hence above min_k F_N. So nothing unknown
%   can lie below
%       fCeil = min over sectors of min_k F_N
%   A gap is reported only up to fCeil: one that the known bands show
%   extending past fCeil is CLIPPED there (a rigorous lower bound of its
%   width; G.clipped = true). G.truncated is true when fCeil is below
%   opt.fWindow(2): then part of the window could not be examined and more
%   bands (P.nbands) are needed.
%
%   INPUTS
%     Fsec  cell array of [nk x nbands] frequency matrices in Hz, one per
%           sector (e.g. {ds.sym.F, ds.asym.F} of solveBands with
%           TwoSymPlanes = 0, solveasym = 1), or one matrix. Rows need not be
%           sorted. NaN = a mode the solver did not return at that k, taken
%           to be one of the HIGHEST there (NaN sorts last): a band with a
%           NaN at some k is not trusted, and fCeil drops to the band below.
%     opt   struct, all fields optional:
%       fWindow   [lo hi] Hz, the gap CENTRE must lie in here; default [4e9 12e9]
%       sectors   used by bayesoptUnitCell only: the fields of ds to combine,
%                 default {'sym', 'asym'}
%
%   OUTPUT  struct G
%     midGap, gapSize (Hz), gapRat (= gapSize/midGap); 0 when there is none
%     fLo, fHi    edges of the chosen gap (Hz), NaN when there is none
%     clipped     the chosen gap ends at fCeil rather than at a known band
%     fCeil       trusted ceiling (Hz)
%     truncated   fCeil < opt.fWindow(2)
%     candidates  table of every gap with its centre in the window, largest
%                 ratio first: fLo, fHi, midGap, gapSize, gapRat, clipped
%     status      'ok' | 'no_gap'
%
%   EXAMPLE
%     k = linspace(0, 1, 9).';
%     G = completeGap({[4e9*k, 6e9 + 1e9*k], [3e9 + 2e9*k, 9e9 + 0*k]});
%     % covered: 0-5, 6-7 and 9 GHz. G.fLo = 5e9, G.fHi = 6e9; fCeil = 6e9, so
%     % the 7-9 GHz opening above it is not reported.
%
%   See also BREATHINGGAP, FINDGAPS, RIB2SCOREGP, BAYESOPTUNITCELL.

if nargin == 1 && (ischar(Fsec) || isstring(Fsec)) && strcmp(Fsec, 'defaults')
    G.fWindow = [4e9 12e9];
    G.sectors = {'sym', 'asym'};
    return;
end
narginchk(1, 2);
def = completeGap('defaults');
if nargin < 2 || isempty(opt), opt = struct(); end
fn = fieldnames(def);
for k = 1:numel(fn)
    if ~isfield(opt, fn{k}) || isempty(opt.(fn{k}))
        opt.(fn{k}) = def.(fn{k});
    end
end
if ~iscell(Fsec), Fsec = {Fsec}; end
validateattributes(opt.fWindow, {'numeric'}, ...
    {'vector', 'numel', 2, 'real', 'nondecreasing'}, mfilename, 'opt.fWindow');

% --- covered intervals of every known band, and the trusted ceiling ---------
bandLo = zeros(0, 1);  bandHi = zeros(0, 1);
fCeil  = Inf;
for s = 1:numel(Fsec)
    F = Fsec{s};
    validateattributes(F, {'numeric'}, {'2d', 'real', 'nonempty'}, mfilename, 'Fsec{s}');
    Fs    = sort(F, 2);                         % NaN sorts last
    whole = all(isfinite(Fs), 1);               % bands known at every k
    nOK   = find(~whole, 1, 'first') - 1;       % leading run of complete columns
    if isempty(nOK), nOK = size(Fs, 2); end
    if nOK == 0
        fCeil = 0;                              % nothing is known in this sector
        continue;
    end
    bandLo = [bandLo; min(Fs(:, 1:nOK), [], 1).'];  %#ok<AGROW>
    bandHi = [bandHi; max(Fs(:, 1:nOK), [], 1).'];  %#ok<AGROW>
    fCeil  = min(fCeil, min(Fs(:, nOK)));
end

% --- gaps = complement of the union of the intervals, below fCeil -----------
[bandLo, order] = sort(bandLo);
bandHi = bandHi(order);
fLo = zeros(0, 1);  fHi = zeros(0, 1);  clipped = false(0, 1);
top = -Inf;                                     % top of the merged covered set
for i = 1:numel(bandLo)
    if bandLo(i) > top && isfinite(top) && top < fCeil
        fLo(end+1, 1)     = top;                        %#ok<AGROW>
        fHi(end+1, 1)     = min(bandLo(i), fCeil);      %#ok<AGROW>
        clipped(end+1, 1) = bandLo(i) > fCeil;          %#ok<AGROW>
    end
    top = max(top, bandHi(i));
end
% (Above the last known band nothing is known: top >= fCeil always.)

midGap  = (fLo + fHi)/2;
gapSize = fHi - fLo;
keep    = gapSize > 0 & midGap >= opt.fWindow(1) & midGap <= opt.fWindow(2);
fLo = fLo(keep);  fHi = fHi(keep);  clipped = clipped(keep);
midGap = midGap(keep);  gapSize = gapSize(keep);
gapRat = gapSize ./ midGap;
[~, order] = sort(gapRat, 'descend');
fLo = fLo(order);  fHi = fHi(order);  clipped = clipped(order);
midGap = midGap(order);  gapSize = gapSize(order);  gapRat = gapRat(order);
G.candidates = table(fLo, fHi, midGap, gapSize, gapRat, clipped);

G.fCeil     = fCeil;
G.truncated = fCeil < opt.fWindow(2);
if isempty(gapRat)
    G.midGap = 0;  G.gapSize = 0;  G.gapRat = 0;
    G.fLo = NaN;  G.fHi = NaN;  G.clipped = false;
    G.status = 'no_gap';
else
    G.midGap = midGap(1);  G.gapSize = gapSize(1);  G.gapRat = gapRat(1);
    G.fLo = fLo(1);  G.fHi = fHi(1);  G.clipped = clipped(1);
    G.status = 'ok';
end
end
