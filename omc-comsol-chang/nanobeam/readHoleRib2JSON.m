function R = readHoleRib2JSON(file)
%READHOLERIB2JSON  Raw device struct from the notebook's export_fem_geometry JSON.
%
%   R = readHoleRib2JSON(file)      lengths: um in the file, metres in R
%
%   R.seg    [x0 x1 w0 w1 kind]  kind 1 strip, 2 transition, 3 cell, 4 cavity_beam
%   R.holes  [x a hx hy]         hx, hy FULL axes
%   R.cells  [x a notchHx notchHy wL wR side]   SEMI-axes; side -1 left, +1 right
%   R.xCtr   x of the true centre hole (file frame);  R.th thickness or NaN
%   SHIELD-ONLY FILE  no cavity_beam segment and no holes ("holes" absent, or
%   with empty x). R.holes is 0-by-4 and R.xCtr = holes.x_cavity_centre if the
%   file gives one, else the midpoint between the inner edges of the left and
%   right rib2 sections (the inner edge of the only section, if one is absent).
%   R.raw    the decoded file (tether, trench, params: not used in v1)
%   Same struct as createHoleRib2Geom's generator returns.

G = jsondecode(fileread(file));
u = 1e-6;
kinds = {'strip','transition','cell','cavity_beam'};

S = G.beam_segments;
if iscell(S)            % jsondecode gives a cell when the objects differ in fields
    S = cellfun(@(c) struct('x0',c.x0,'x1',c.x1,'w0',c.w0,'w1',c.w1,'kind',c.kind), S);
end
[known, kc] = ismember({S.kind}, kinds);
if ~all(known)
    fprintf('readHoleRib2JSON: dropping %d segment(s) of kind: %s\n', nnz(~known), ...
        strjoin(unique({S(~known).kind}), ', '));
end
S = S(known);  kc = kc(known);
R.seg = [[S.x0]' [S.x1]' [S.w0]' [S.w1]']*u;
R.seg(:,5) = kc(:);

R.holes = zeros(0,4);  R.xCtr = NaN;
if isfield(G,'holes') && ~isempty(G.holes)
    H = G.holes;
    if isfield(H,'x') && ~isempty(H.x)
        R.holes = [H.x(:) H.a(:) H.hx(:) H.hy(:)]*u;
    end
    if isfield(H,'x_cavity_centre') && ~isempty(H.x_cavity_centre)
        R.xCtr = H.x_cavity_centre*u;
    end
end

R.cells = zeros(0,7);
sides = {'left',-1; 'right',1};
for k = 1:2
    if isfield(G,'rib2') && isfield(G.rib2, sides{k,1}) && ~isempty(G.rib2.(sides{k,1}))
        C = G.rib2.(sides{k,1}).cells;
        if iscell(C), C = [C{:}]; end
        if isempty(C), continue, end          % strip-only side: cells = []
        R.cells = [R.cells; ...
            [[C.x]' [C.a]' [C.notchHx]' [C.notchHy]' [C.wL]' [C.wR]']*u, ...
            sides{k,2}*ones(numel(C),1)];
    end
end
if isnan(R.xCtr)
    if ~isempty(R.holes)
        error('holeRib2:noCentreHole', 'The file has holes but no holes.x_cavity_centre.');
    end
    % shield-only file: x = 0 midway between the two sections
    cL = R.cells(R.cells(:,7) < 0, :);  cR = R.cells(R.cells(:,7) > 0, :);
    xIn = [max(cL(:,1) + cL(:,2)/2); min(cR(:,1) - cR(:,2)/2)];   % inner edges
    if isempty(xIn)
        error('holeRib2:noSections', 'The file has neither holes nor rib2 cells.');
    end
    R.xCtr = mean(xIn);
end
R.th = NaN;
if isfield(G,'thickness') && ~isempty(G.thickness), R.th = G.thickness*u; end
R.raw = G;
end
