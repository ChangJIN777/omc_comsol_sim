function T = rib2SectionCells(S)
%RIB2SECTIONCELLS  Native cell table of one rib2 shield section (pure MATLAB).
%
%   T = rib2SectionCells(S)   ->  T = [x a notchHx notchHy], one row per cell [m]
%
%   Port of rib2_cavity._retro_cells in
%   comsol_templates/1D_PhC_cavity_withPhononicShield_pythonTemplate.ipynb.
%   Native order: taper cells (smallest first), mirror cells, and with
%   S.bidirectional the taper again (full -> small). Cells butt:
%   x(k+1) = x(k) + (a(k)+a(k+1))/2, x(1) = 0 is the first cell CENTRE.
%   Taper cell i = 0..nTaper-1 (i = 0 next to the mirror, full size) is scaled
%   by 1-(1-prefac)*i/nTaper, so the prefactor itself is never reached.
%
%   S fields: a, notchHx, notchHy (SEMI-axes, as P.notchHx/P.notchHy), nMirror,
%   nTaper, bidirectional, notchTaperPrefac, latTaperPrefac,
%   hxTaperPrefac ([] or absent = notchTaperPrefac).

nT = S.nTaper;  nM = S.nMirror;
validateattributes(nT, {'numeric'}, {'scalar','integer','nonnegative'}, mfilename, 'S.nTaper');
validateattributes(nM, {'numeric'}, {'scalar','integer','nonnegative'}, mfilename, 'S.nMirror');
if nT + nM == 0
    error('rib2:noCells', 'A rib2 section needs at least one cell (nTaper + nMirror > 0).');
end
pHy = S.notchTaperPrefac;  pHx = pHy;
if isfield(S,'hxTaperPrefac') && ~isempty(S.hxTaperPrefac)
    pHx = S.hxTaperPrefac;
end
i   = (0:nT-1)'/max(nT,1);
aT  = S.a      *(1 - (1 - S.latTaperPrefac)*i);
hxT = S.notchHx*(1 - (1 - pHx)*i);
hyT = S.notchHy*(1 - (1 - pHy)*i);
one = ones(nM,1);
a  = [flipud(aT);  S.a*one];
hx = [flipud(hxT); S.notchHx*one];
hy = [flipud(hyT); S.notchHy*one];
if S.bidirectional
    a = [a; aT];  hx = [hx; hxT];  hy = [hy; hyT];
end
x = [0; cumsum((a(1:end-1) + a(2:end))/2)];
T = [x a hx hy];
end
