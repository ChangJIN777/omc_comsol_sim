function [score, T] = omcScoreGP(G_o, f_o_c, G_m, f_m_c, a, S)
%OMCSCOREGP  GP-friendly version of the Python hole-cell score (HIGHER = better).
%
%   [score, T] = omcScoreGP(G_o, f_o_c, G_m, f_m_c, a)
%   [score, T] = omcScoreGP(G_o, f_o_c, G_m, f_m_c, a, S)
%   S          = omcScoreGP('defaults')
%
%   Same terms and targets as score_result in
%   python-scripts/scripts/run_opt_comsol.py (:288-370, require_opt and
%   require_mech true, g_min_mech_GHz set):
%
%     df_m   = G_m*f_m_c in GHz                       (0 if not finite or f_m_c <= 0)
%     base   = G_o + df_m
%     pen_g  = lambdaOpt*max(0, gMinOpt - G_o)^2 + max(0, gMinMechGHz - df_m)^2/gMinMechGHz
%     pen_of = lambdaOptF*r/(1 + r),  r = (|f_o_c - optTarget|/optTol)^optPower
%     pen_lc = lambdaLightcone*max(0, (f_o_c - c/(2a))/(c/(2a)))^2
%     pen_mf = lambdaMechF*((mechFmin - f)/mechFmin)^2   for f_m_c < mechFmin
%              lambdaMechF*((f - mechFmax)/mechFmax)^2   for f_m_c > mechFmax
%              (only when G_m > 0 and f_m_c > 0)
%
%   Python:  score = max(-9000, base - pen_g - pen_of - pen_lc - pen_mf).
%   HERE:    score = max(S.floor, base - pen_g - soft(pen_of) - soft(pen_lc) - soft(pen_mf)),
%            soft(p) = C*log1p(p/C),  C = S.penaltyScale.
%
%   WHY. The three 2000-high penalties are sized for Optuna's rank-based TPE.
%   A Gaussian process models the VALUES, so a few points at -2000 set the
%   kernel amplitude and flatten the O(1) structure near the optimum. soft()
%     - is the identity to first order (p - p^2/(2C)), so wherever Python's
%       penalty is small the score is unchanged;
%     - is strictly increasing, so each penalty still orders designs the same;
%     - compresses 2000 to C*log(1 + 2000/C) = 7.6 for C = 1, a few times the
%       best plausible base (0.2-0.3 optical + 1.5-3 GHz mechanical);
%     - unlike a hard cap it keeps a slope everywhere the Python penalty has one.
%   pen_g is at most 0.2 + 1.6 and is not transformed.
%
%   NO OPTICAL GAP (G_o <= 0). Python sets f_o_c = optTarget, so a cell with no
%   optical gap pays only lambdaOpt*gMinOpt^2 = 0.2 and outranks any real gap
%   detuned by more than ~1 THz. With S.noGapMode = 'worstDetuned' (default)
%   it instead pays the full detuning penalty, soft(lambdaOptF) (7.6 for C = 1),
%   and no light-cone term (meaningless without a gap). A real gap, however far
%   detuned, then always scores above a no-gap cell with the same mechanics.
%   S.noGapMode = 'python' keeps Python's rule.
%   S.penaltyScale = Inf, S.floor = -9000 and S.noGapMode = 'python' reproduce
%   the Python score.
%
%   INPUTS  (scalars)
%     G_o     optical gap ratio at X (0 = none)       f_o_c  its centre, Hz
%     G_m     mechanical gap ratio (0 = none)         f_m_c  its centre, Hz
%     a       lattice constant, m ([] skips the light-cone term)
%
%   OUTPUTS
%     score   NaN when G_o or G_m is not finite (the caller treats it as a
%             failed evaluation).
%     T       struct of the terms: df_m_GHz, base, pen_g, pen_of, pen_lc,
%             pen_mf (Python values; pen_of/pen_lc after the no-gap rule), soft_of, soft_lc, soft_mf, and
%             pythonScore (the unmodified Python score, for comparison).
%
%   EXAMPLE  (best cell of the Python v4 campaign)
%     score = omcScoreGP(0.212, 299792458/1547e-9, 0.299, 5.45e9, 640e-9)
%
%   See also OPTICALGAPATX, BREATHINGGAP, BAYESOPTUNITCELL.

c0 = 299792458;
if nargin == 1 && (ischar(G_o) || isstring(G_o)) && strcmp(G_o, 'defaults')
    S.gMinOpt         = 0.1;        % configs/run_opt_comsol.yaml g_min_opt
    S.lambdaOpt       = 20;         % LAMBDA_OPT
    S.gMinMechGHz     = 1.6;        % g_min_mech_GHz (20 % of 8 GHz)
    S.optTarget       = c0/1550e-9; % OPT_F_TARGET, Hz
    S.optTol          = 2e12;       % optical_freq_tol_THz, Hz
    S.optPower        = 8;          % OPT_F_POWER
    S.lambdaOptF      = 2000;       % lambda_optical_freq
    S.lambdaLightcone = 2000;       % LAMBDA_LIGHTCONE
    S.lambdaMechF     = 2000;       % lambda_mech_window
    S.mechFmin        = 5e9;        % MECH_F_MIN, Hz
    S.mechFmax        = 10e9;       % MECH_F_MAX, Hz
    S.penaltyScale    = 1;          % C of soft(); Inf = Python's raw penalties
    S.floor           = -20;        % lowest real score (Python: -9000)
    S.noGapMode       = 'worstDetuned'; % no optical gap: 'worstDetuned' | 'python'
    score = S;
    return;
end
narginchk(5, 6);
def = omcScoreGP('defaults');
if nargin < 6 || isempty(S), S = struct(); end
fn = fieldnames(def);
for k = 1:numel(fn)
    if ~isfield(S, fn{k}) || isempty(S.(fn{k}))
        S.(fn{k}) = def.(fn{k});
    end
end

T = struct('df_m_GHz', NaN, 'base', NaN, 'pen_g', NaN, 'pen_of', NaN, ...
    'pen_lc', NaN, 'pen_mf', NaN, 'soft_of', NaN, 'soft_lc', NaN, ...
    'soft_mf', NaN, 'pythonScore', NaN);
if ~(isscalar(G_o) && isscalar(G_m) && isfinite(G_o) && isfinite(G_m))
    score = NaN;
    return;
end

% --- the Python terms, unmodified -------------------------------------------
df_m = G_m * f_m_c * 1e-9;
if ~isfinite(df_m) || f_m_c <= 0
    df_m = 0;
end
base  = G_o + df_m;
pen_g = S.lambdaOpt*max(0, S.gMinOpt - G_o)^2 ...
      + max(0, S.gMinMechGHz - df_m)^2/S.gMinMechGHz;

r = (abs(f_o_c - S.optTarget)/S.optTol)^S.optPower;
if isfinite(r)
    pen_of = S.lambdaOptF*r/(1 + r);
else
    pen_of = S.lambdaOptF;
end

pen_lc = 0;
if ~isempty(a)
    lightLine = c0/(2*a);
    pen_lc = S.lambdaLightcone*max(0, (f_o_c - lightLine)/lightLine)^2;
end

pen_mf = 0;
if S.lambdaMechF > 0 && G_m > 0 && f_m_c > 0
    if f_m_c < S.mechFmin
        pen_mf = S.lambdaMechF*((S.mechFmin - f_m_c)/S.mechFmin)^2;
    elseif f_m_c > S.mechFmax
        pen_mf = S.lambdaMechF*((f_m_c - S.mechFmax)/S.mechFmax)^2;
    end
end

pythonScore = max(-9000, base - pen_g - pen_of - pen_lc - pen_mf);  % before any change

% --- no optical gap: rank below every real gap (see header) ---------------
noGap = G_o <= 0;
if noGap && strcmpi(S.noGapMode, 'worstDetuned')
    pen_of = S.lambdaOptF;      % as for a gap far from the target
    pen_lc = 0;                 % no gap, no band above the light line
elseif ~any(strcmpi(S.noGapMode, {'worstDetuned','python'}))
    error('omcScoreGP:noGapMode', ...
        'S.noGapMode must be ''worstDetuned'' or ''python'', not ''%s''.', S.noGapMode);
end

% --- the GP-friendly compression --------------------------------------------
C = S.penaltyScale;
soft_of = softPenalty(pen_of, C);
soft_lc = softPenalty(pen_lc, C);
soft_mf = softPenalty(pen_mf, C);
score = max(S.floor, base - pen_g - soft_of - soft_lc - soft_mf);

T.df_m_GHz = df_m;     T.base    = base;     T.pen_g  = pen_g;
T.pen_of   = pen_of;   T.pen_lc  = pen_lc;   T.pen_mf = pen_mf;
T.soft_of  = soft_of;  T.soft_lc = soft_lc;  T.soft_mf = soft_mf;
T.pythonScore = pythonScore;
end

function s = softPenalty(p, C)
%SOFTPENALTY  C*log1p(p/C); the identity for C = Inf.
if isinf(C)
    s = p;
else
    s = C*log1p(p/C);
end
end
