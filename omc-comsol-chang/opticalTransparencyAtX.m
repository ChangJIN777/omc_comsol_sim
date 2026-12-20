function O = opticalTransparencyAtX(freqs, a, opt)
%OPTICALTRANSPARENCYATX  Band-1 transparency of a 1-D cell from the modes at X.
%
%   O   = opticalTransparencyAtX(freqs, a)
%   O   = opticalTransparencyAtX(freqs, a, opt)
%   opt = opticalTransparencyAtX('defaults')
%
%   For a section that must PASS light (the rib2 phononic shield), not confine
%   it. The opposite question to opticalGapAtX: is the telecom window inside
%   band 1 of the TE-like family, and how far below the band edge?
%
%   PHYSICS. Band 1 of a periodic waveguide is guided at every k and rises
%   monotonically from Gamma to X, where it ends at f1. Below f1 a lossless
%   Bloch mode exists; between f1 and f2 (the first gap at X) there is none.
%   A strip mode entering the section at f_t < f1 is reflected by the
%   impedance mismatch, which grows as f_t approaches the band edge. For an
%   abrupt uniform -> semi-infinite grating interface, coupled-mode theory
%   gives, with f_c = (f1+f2)/2, h = (f2-f1)/2 and x = (f_c - f_t)/h:
%       R = (x - sqrt(x^2 - 1))^2    for x >= 1   (f_t at or below f1)
%       R = 1                         for x <  1   (f_t in the gap or above)
%   Checked against a 1-D transfer-matrix model: accurate for a weak gap,
%   conservative (R too high) for a strong one, monotone in x.
%
%   RULE
%     1. real part of every eigenfrequency; keep the finite ones above
%        opt.minFreq (scattering-boundary pseudo-modes sit near 0) and above
%        c/(2*a*nDiamond): no mode of the structure can lie below the light
%        line of bulk diamond at k = pi/a;
%     2. f1, f2 = the two LOWEST remaining modes;
%     3. fewer than two modes, or f1 >= c/(2a)*(1 - llTol) (band 1 not found
%        below the light line): status 'failed', every number NaN;
%     4. f_t = c/min(opt.lambdaWindow): the window edge nearest to the band
%        edge, i.e. the worst case of the window;
%     5. x, R as above;  m = (f1 - f_t)/f_t  (relative clearance of the band
%        edge above f_t; negative when f_t is in the gap).
%   f2 may lie above the light line (a leaky band 2); its real part is used.
%
%   INPUTS
%     freqs   eigenfrequencies in Hz at kx = pi/a, real or complex, any shape.
%             ONE parity family (TE-like: z = 0 PMC, y = 0 PEC); this function
%             does no parity filtering.
%     a       lattice constant in metres.
%     opt     struct, all fields optional:
%       lambdaWindow  [m], default [1500e-9 1600e-9]
%       nDiamond      default 2.386
%       minFreq       Hz, default 10e12
%       llTol         relative light-line margin for f1, default 0
%
%   OUTPUT  struct O
%     freqs    all finite real parts, sorted (Hz)
%     modes    the modes kept by step 1, sorted (Hz);  nModes = numel(modes)
%     f_LL     c/(2a) (Hz);  f_D = c/(2*a*nDiamond) (Hz)
%     f1, f2   band-1 and band-2 frequencies at X (Hz)
%     f_t      target frequency c/min(lambdaWindow) (Hz)
%     f_c, h   gap centre and half-width (Hz)
%     x        normalised detuning (f_c - f_t)/h
%     R        reflection estimate, 0..1
%     D        -log10(R) (Inf for R = 0)
%     m        clearance (f1 - f_t)/f_t
%     lambda1  c/f1 (m), the band-edge wavelength
%     status   'ok' | 'failed';  reason '' | 'too_few_modes' | 'no_band1'
%     message  text for the log when status is 'failed'
%
%   EXAMPLE
%     O = opticalTransparencyAtX([3e12 225e12 262e12 300e12], 400e-9);
%     % f_t = 199.86 THz, x = 2.36, R = 0.049, m = 0.126
%
%   See also SOLVEOPTICALX_RIB2, RIB2SCOREGP, OPTICALGAPATX, BAYESOPTUNITCELL.

if nargin == 1 && (ischar(freqs) || isstring(freqs)) && strcmp(freqs, 'defaults')
    O = struct('lambdaWindow', [1500e-9 1600e-9], 'nDiamond', 2.386, ...
        'minFreq', 10e12, 'llTol', 0);
    return;
end
narginchk(2, 3);
def = opticalTransparencyAtX('defaults');
if nargin < 3 || isempty(opt), opt = struct(); end
fn = fieldnames(def);
for k = 1:numel(fn)
    if ~isfield(opt, fn{k}) || isempty(opt.(fn{k}))
        opt.(fn{k}) = def.(fn{k});
    end
end
validateattributes(a, {'numeric'}, {'scalar', 'real', 'finite', 'positive'}, mfilename, 'a');
validateattributes(opt.lambdaWindow, {'numeric'}, ...
    {'vector', 'real', 'finite', 'positive'}, mfilename, 'opt.lambdaWindow');
validateattributes(opt.nDiamond, {'numeric'}, ...
    {'scalar', 'real', 'finite', '>=', 1}, mfilename, 'opt.nDiamond');

c0 = 299792458;
f  = real(double(freqs(:))).';
f  = sort(f(isfinite(f)));

O.freqs  = f;
O.f_LL   = c0/(2*a);
O.f_D    = O.f_LL/opt.nDiamond;
O.modes  = f(f > opt.minFreq & f > O.f_D);
O.nModes = numel(O.modes);
O.f_t    = c0/min(opt.lambdaWindow);
O.f1 = NaN;  O.f2 = NaN;  O.f_c = NaN;  O.h = NaN;
O.x  = NaN;  O.R  = NaN;  O.D   = NaN;  O.m = NaN;  O.lambda1 = NaN;
O.status = 'failed';  O.reason = '';  O.message = '';

if O.nModes < 2
    O.reason  = 'too_few_modes';
    O.message = sprintf(['%d mode(s) above max(minFreq, c/(2*a*nDiamond)) = %.1f THz; ', ...
        'two are needed (raise neigs or check the shift).'], ...
        O.nModes, max(opt.minFreq, O.f_D)*1e-12);
    if O.nModes == 1, O.f1 = O.modes(1); end
    return;
end
O.f1 = O.modes(1);
O.f2 = O.modes(2);
if O.f1 >= O.f_LL*(1 - opt.llTol)
    O.reason  = 'no_band1';
    O.message = sprintf(['lowest mode %.1f THz is not below the light line c/(2a) = ', ...
        '%.1f THz: band 1 was not found.'], O.f1*1e-12, O.f_LL*1e-12);
    return;
end

O.f_c = (O.f1 + O.f2)/2;
O.h   = max((O.f2 - O.f1)/2, eps(O.f_c));   % f1 == f2: a vanishing gap, not 0/0
O.x   = (O.f_c - O.f_t)/O.h;
if O.x >= 1
    % (x - sqrt(x^2-1))^2 without the cancellation at large x
    O.R = 1/(O.x + sqrt(O.x^2 - 1))^2;
else
    O.R = 1;
end
O.D       = -log10(O.R) + 0;                % -0 -> +0
O.m       = (O.f1 - O.f_t)/O.f_t;
O.lambda1 = c0/O.f1;
O.status  = 'ok';
end
