function P = rib2DefaultParams(P)
%RIB2DEFAULTPARAMS  Fill in missing fields for the 'rib2' celltype.
%
%   P = rib2DefaultParams(P)
%   P = rib2DefaultParams()         % all defaults
%
%   Only fields that are ABSENT are set, so a script can override any of
%   them first. buildRib2UnitCell and the 'rib2' branches of solveBands and
%   solveBands_noSym call this, so the defaults live in one place.
%
%   GEOMETRY (SI units; beam axis = x, width = y, thickness = z)
%     A straight beam of full outer width beamW and thickness th, with one
%     half-elliptical notch per period cut into EACH side wall. The notch
%     is the part of an elliptic cylinder (axis along z, semi-axes notchHx
%     along x and notchHy along y) that lies inside the beam. Its centre is
%     on the wall, (x, y) = (0, +-beamW/2), so the notch is centred in the
%     cell and the Floquet faces x = +-a/2 cut only solid beam.
%     Solid core (narrowest width) = beamW - 2*notchHy.
%     Tooth (solid wall between notches of adjacent cells) = a - 2*notchHx.
%
%   This is the cell of python-scripts/comsol/omc_mechanical_livelink_rib2.m
%   (Python celltype 'rib2'). That template uses another frame (x thickness,
%   y width, z beam axis) and the names a, w, t, hx, hy:
%     Python  a   -> P.a        period along the beam
%     Python  w   -> P.beamW    full outer width (tooth tip to tooth tip)
%     Python  t   -> P.th       slab thickness
%     Python  hx  -> P.notchHx  notch SEMI-axis along the beam
%     Python  hy  -> P.notchHy  notch SEMI-axis along the width = notch depth
%     Python  rxt -> P.rxtal    crystal rotation about the thickness axis, deg
%   P.hx / P.hy are NOT used: celltype 'hole' (buildHoleUnitCell) reads them
%   as hole DIAMETERS, and a factor-2 mix-up would build a valid but wrong
%   cell. P.w is not used either: the 'rib' builder writes P.w = 2L.
%
%   FIELD         DEFAULT        MEANING / SOURCE
%   celltype      'rib2'
%   xsect         'rect'         vertical walls only (Python: no rib2 wedge)
%   beamMat       'diamond'      LoadMaterialParams
%   anisoMat      1              cubic stiffness tensor P.D
%   rxtal         0 deg          0 = beam (x) and width (y) along <100>,
%                                = Python rxt = 0. 45 = <110>. Only multiples
%                                of 45 keep the y = 0 mirror (validated).
%   a             500 nm         period (rib2 template)
%   beamW         700 nm         full outer width (template w)
%   th            220 nm         slab thickness (template t). NOTE the Python
%                                pipeline's own default is 250 nm
%                                (bounds.yaml rib2.fixed.t / fixed_t).
%   notchHx       150 nm         notch semi-axis along x (template hx)
%   notchHy       250 nm         notch semi-axis along y (template hy)
%   minFeature    40 nm          fabrication floor on the core beamW-2*notchHy,
%                                the tooth a-2*notchHx, the notch opening
%                                2*notchHx and th (bounds.yaml rib2.fabrication).
%                                0 disables the check.
%   holeatedge 0, plotgeom 0     read by runBands (holeatedge is read BEFORE
%                                the builder runs, so a script must set it)
%
%   Defaults give the template cell: core 200 nm, tooth 200 nm.

if nargin < 1 || isempty(P)
    P = struct();
end

defaults = {
    'celltype',   'rib2'
    'xsect',      'rect'
    'beamMat',    'diamond'
    'anisoMat',   1
    'rxtal',      0
    'a',          500e-9
    'beamW',      700e-9
    'th',         220e-9
    'notchHx',    150e-9
    'notchHy',    250e-9
    'minFeature', 40e-9
    'holeatedge', 0
    'plotgeom',   0
    };
for k = 1:size(defaults,1)
    if ~isfield(P, defaults{k,1})
        P.(defaults{k,1}) = defaults{k,2};
    end
end
end
