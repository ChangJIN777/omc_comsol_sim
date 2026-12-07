function tags = addRib2Notches(wpGeom, sfx, xc, yEdge, hx, hy, bothSides)
%ADDRIB2NOTCHES  Notch ellipses of rib2 cells in a work-plane geometry.
%
%   tags = addRib2Notches(wpGeom, sfx, xc, yEdge, hx, hy, bothSides)
%
%   One Ellipse per notch, centred ON the beam wall at (xc(k), +yEdge(k)), with
%   semi-axes hx(k) along x and hy(k) along y (SEMI-axes: P.notchHx/P.notchHy
%   of buildRib2UnitCell). bothSides = true adds the mirror notch at -yEdge
%   (full-y builds). The caller subtracts the returned tags from the beam
%   outline. Exact only for a flat wall (dy/dx = 0) across the notch.
%   sfx makes the tags unique: n<sfx>_<k> and n<sfx>_<k>b.

n = numel(xc);
tags = cell(1, n*(1 + logical(bothSides)));
m = 0;
for k = 1:n
    sgn = 1;
    if bothSides, sgn = [1 -1]; end
    for s = sgn
        tag = sprintf('n%s_%03d', sfx, k);
        if s < 0, tag = [tag,'b']; end %#ok<AGROW>
        e = wpGeom.feature.create(tag, 'Ellipse');
        e.set('base', 'center');
        e.set('pos', [xc(k), s*yEdge(k)]).set('semiaxes', [hx(k) hy(k)]);
        m = m + 1;  tags{m} = tag;
    end
end
end
