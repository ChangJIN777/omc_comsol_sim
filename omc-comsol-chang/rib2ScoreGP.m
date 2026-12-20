function [score, T] = rib2ScoreGP(R, m, G_m, f_m_c, S)
%RIB2SCOREGP  Score of a rib2 shield cell: optical transparency + complete gap.
%
%   [score, T] = rib2ScoreGP(R, m, G_m, f_m_c)
%   [score, T] = rib2ScoreGP(R, m, G_m, f_m_c, S)
%   S          = rib2ScoreGP('defaults')
%
%   HIGHER is better. The mechanical half is the rib2-v1 score of
%   python-scripts/src/objective_rib.py (rib2_score, :664-691), identical to
%   the mechanical terms of omcScoreGP. The optical half REPLACES the optical
%   gap of omcScoreGP: the shield must pass the light, so it rewards a low
%   reflection in band 1 and penalises a band edge too close to the window.
%
%     df_m    = G_m*f_m_c in GHz                    (0 if not finite or f_m_c <= 0)
%     o_term  = wO*min(-log10(R), Dcap)             (0 for R = 1; no reward
%                                                    beyond R = 10^-Dcap)
%     pen_gm  = max(0, gMinMechGHz - df_m)^2/gMinMechGHz
%     pen_mf  = lambdaMechF*((mechFmin - f)/mechFmin)^2   for f_m_c < mechFmin
%               lambdaMechF*((f - mechFmax)/mechFmax)^2   for f_m_c > mechFmax
%               (only when G_m > 0 and f_m_c > 0)
%     pen_clr = lambdaClr*max(0, mMin - m)^2
%
%     score = max(floor, df_m + o_term - pen_gm - soft(pen_mf) - soft(pen_clr)),
%     soft(p) = C*log1p(p/C),  C = S.penaltyScale   (as omcScoreGP)
%
%   R and m come from opticalTransparencyAtX. Both are continuous where the
%   target frequency crosses the band edge (x = 1: R = 1, o_term = 0), and
%   pen_clr keeps a slope inside the gap, where R is flat at 1, so the
%   optimizer is pushed back out. There is no light-cone term: band 1 below
%   c/(2a) is guided.
%
%   SCALE (defaults). A transparent cell (R <= 1 %) with a 1.6 GHz complete
%   gap in 5-10 GHz scores 3.6. A target 5 % inside the optical gap
%   (m = -0.05) pays soft(2000*0.08^2) = 2.6. No mechanical gap pays 1.6.
%
%   INPUTS  (scalars)
%     R       reflection estimate, 0..1           m      clearance (f1 - f_t)/f_t
%     G_m     mechanical gap ratio (0 = none)     f_m_c  its centre, Hz
%
%   OUTPUTS
%     score   NaN when R, m or G_m is not finite (the caller treats it as a
%             failed evaluation).
%     T       struct of the terms: df_m_GHz, D (= -log10 R), o_term, pen_gm,
%             pen_mf, pen_clr, soft_mf, soft_clr, rawScore (no soft, no floor).
%
%   EXAMPLE
%     score = rib2ScoreGP(0.01, 0.10, 0.20, 8e9)      % 3.6
%
%   See also OPTICALTRANSPARENCYATX, COMPLETEGAP, OMCSCOREGP, BAYESOPTUNITCELL.

if nargin == 1 && (ischar(R) || isstring(R)) && strcmp(R, 'defaults')
    S.wO           = 1;       % weight of the optical term (per decade of 1/R)
    S.Dcap         = 2;       % decades of 1/R rewarded: nothing beyond R = 1 %
    S.mMin         = 0.03;    % wanted clearance (f1 - f_t)/f_t, ~45 nm at 1500 nm
    S.lambdaClr    = 2000;    % height of the clearance penalty
    S.gMinMechGHz  = 1.6;     % targets.yaml rib2 g_min_mech_GHz (20 % of 8 GHz)
    S.mechFmin     = 5e9;     % Hz, mechanical gap-centre window ...
    S.mechFmax     = 10e9;    % ... (user decision 2026-12-19)
    S.lambdaMechF  = 2000;    % lambda_mech_window
    S.penaltyScale = 1;       % C of soft(); Inf = raw penalties
    S.floor        = -20;     % lowest real score
    score = S;
    return;
end
narginchk(4, 5);
def = rib2ScoreGP('defaults');
if nargin < 5 || isempty(S), S = struct(); end
fn = fieldnames(def);
for k = 1:numel(fn)
    if ~isfield(S, fn{k}) || isempty(S.(fn{k}))
        S.(fn{k}) = def.(fn{k});
    end
end

T = struct('df_m_GHz', NaN, 'D', NaN, 'o_term', NaN, 'pen_gm', NaN, ...
    'pen_mf', NaN, 'pen_clr', NaN, 'soft_mf', NaN, 'soft_clr', NaN, 'rawScore', NaN);
if ~(isscalar(R) && isscalar(m) && isscalar(G_m) ...
        && isfinite(R) && isfinite(m) && isfinite(G_m))
    score = NaN;
    return;
end

% --- mechanical terms (Python rib2-v1) ---------------------------------------
df_m = G_m * f_m_c * 1e-9;
if ~isfinite(df_m) || f_m_c <= 0
    df_m = 0;
end
pen_gm = max(0, S.gMinMechGHz - df_m)^2/S.gMinMechGHz;
pen_mf = 0;
if S.lambdaMechF > 0 && G_m > 0 && f_m_c > 0
    if f_m_c < S.mechFmin
        pen_mf = S.lambdaMechF*((S.mechFmin - f_m_c)/S.mechFmin)^2;
    elseif f_m_c > S.mechFmax
        pen_mf = S.lambdaMechF*((f_m_c - S.mechFmax)/S.mechFmax)^2;
    end
end

% --- optical terms -------------------------------------------------------------
Rc      = min(max(R, 0), 1);
D       = -log10(Rc) + 0;                   % Inf for R = 0; -0 -> +0
o_term  = S.wO*min(D, S.Dcap);
pen_clr = S.lambdaClr*max(0, S.mMin - m)^2;

C        = S.penaltyScale;
soft_mf  = softPenalty(pen_mf, C);
soft_clr = softPenalty(pen_clr, C);
score    = max(S.floor, df_m + o_term - pen_gm - soft_mf - soft_clr);

T.df_m_GHz = df_m;      T.D       = D;         T.o_term   = o_term;
T.pen_gm   = pen_gm;    T.pen_mf  = pen_mf;    T.pen_clr  = pen_clr;
T.soft_mf  = soft_mf;   T.soft_clr = soft_clr;
T.rawScore = df_m + o_term - pen_gm - pen_mf - pen_clr;
end

function s = softPenalty(p, C)
%SOFTPENALTY  C*log1p(p/C); the identity for C = Inf.
if isinf(C)
    s = p;
else
    s = C*log1p(p/C);
end
end
