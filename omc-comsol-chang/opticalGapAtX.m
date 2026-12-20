function O = opticalGapAtX(freqs, a, opt)
%OPTICALGAPATX  Optical gap of a 1-D cell from the eigenfrequencies at X only.
%
%   O = opticalGapAtX(freqs, a)
%   O = opticalGapAtX(freqs, a, opt)
%
%   The "x_only" rule of python-scripts/src/optical_tidy3d.py (:367-373,
%   :434-447), used by scripts/run_opt_comsol.py:
%     1. take the real part, keep f > opt.minFreq (scattering-boundary
%        pseudo-modes sit near 0), sort;
%     2. keep the guided modes, f < f_LL = c/(2a) (strict; opt.llTol = 0);
%     3. fewer than two guided modes: NO GAP;
%     4. otherwise the gap is between the two LOWEST guided modes.
%   No frequency window is applied to the gap centre.
%
%   INPUTS
%     freqs   eigenfrequencies in Hz at kx = pi/a, real or complex, any shape.
%             They must already be ONE parity family (TE-like: z = 0 PMC,
%             y = 0 PEC); this function does no parity filtering.
%     a       lattice constant in metres.
%     opt     struct, all fields optional:
%       minFreq       Hz, default 10e12
%       lambdaTarget  m,  default 1550e-9 (centre reported when there is no gap)
%       llTol         relative light-line margin, default 0 (Python: strict <)
%
%   OUTPUT  struct O
%     freqs     all finite real parts, sorted (Hz)
%     guided    the modes kept by steps 1-2, sorted (Hz)
%     nGuided   numel(guided)
%     f_LL      c/(2a) (Hz)
%     G_o       (f_hi - f_lo)/f_o_c, or 0 when there is no gap
%     f_lo,f_hi gap edges (Hz), NaN when there is no gap
%     f_o_c     gap centre (Hz); c/lambdaTarget when there is no gap, so the
%               detuning penalty of omcScoreGP is then zero (as Python)
%     status    'ok' | 'no_gap'
%
%   EXAMPLE
%     O = opticalGapAtX([3e12 173.9e12 214.9e12 240e12], 640e-9);
%     % O.G_o = 0.2109, O.nGuided = 2 (f_LL = 234.2 THz)
%
%   See also SOLVEOPTICALX_HOLE, OMCSCOREGP, BAYESOPTUNITCELL.

narginchk(2, 3);
if nargin < 3 || isempty(opt), opt = struct(); end
minFreq      = getOpt(opt, 'minFreq', 10e12);
lambdaTarget = getOpt(opt, 'lambdaTarget', 1550e-9);
llTol        = getOpt(opt, 'llTol', 0);
validateattributes(a, {'numeric'}, {'scalar', 'real', 'finite', 'positive'}, mfilename, 'a');

c0 = 299792458;
f  = real(double(freqs(:))).';
f  = sort(f(isfinite(f)));

O.freqs   = f;
O.f_LL    = c0/(2*a);
O.guided  = f(f > minFreq & f < O.f_LL*(1 - llTol));
O.nGuided = numel(O.guided);
if O.nGuided >= 2
    O.f_lo   = O.guided(1);
    O.f_hi   = O.guided(2);
    O.f_o_c  = (O.f_lo + O.f_hi)/2;
    O.G_o    = (O.f_hi - O.f_lo)/O.f_o_c;
    O.status = 'ok';
else
    O.f_lo   = NaN;
    O.f_hi   = NaN;
    O.f_o_c  = c0/lambdaTarget;
    O.G_o    = 0;
    O.status = 'no_gap';
end
end

function v = getOpt(opt, name, default)
if isfield(opt, name) && ~isempty(opt.(name))
    v = opt.(name);
else
    v = default;
end
end
