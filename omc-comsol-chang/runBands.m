function ds = runBands(P)
%RUNBANDS Summary of this function goes here
%   Detailed explanation goes here
%
%   OPTIONAL P FIELDS READ HERE
%     P.fixed_bc       nonzero -> apply a Fixed (zero displacement) condition.
%     P.bndSel.yFixed  PREFERRED. The NAME of a geometry selection holding the
%                      boundaries to clamp, e.g. 'geom1_yFixedSel' from
%                      buildCrossStrip. When present the Fixed feature is hung
%                      on it with selection.named, exactly as pbcX and symBCs
%                      are, and P.fixed_faces is not consulted.
%     P.fixed_faces    FALLBACK, for builders that supply no such name: a char
%                      or cellstr subset of {'xEnd1','xEnd2','yEnd1','yEnd2'},
%                      naming the P fields the builder filled with boundary
%                      indices. Default {'yEnd2'}, which reproduces the
%                      behaviour this function had before either field existed.
%                      Both are only read when P.fixed_bc is nonzero. See the
%                      boundary conditions section below.
%     P.exportFy       nonzero -> also return ds.fy [nk x nbands], laid out as
%                      ds.F: the fraction sum|v|^2/sum(|u|^2+|v|^2+|w|^2) over
%                      the mesh nodes of each mode (v = displacement along y).
%                      Used by breathingGap. Default off.
% import COMSOL class
import com.comsol.model.*
import com.comsol.model.util.*

ModelUtil.showProgress(true);

ModelUtil.clear();
clear model     

% create COMSOL model named 'model' from which COMSOL methods can be called, 
% e.g. model.save
model = ModelUtil.create('model');
% model.component.create('comp1', true);
% extract parameters from P
beamMat = P.beamMat;
a = P.a;

kpts = P.kpts;
nbands = P.nbands;
freq = P.freq;
evenz = P.mbevenz;
eveny = P.mbeveny;
max_dof = P.max_dof;
meshSize = P.meshSize;
holeatedge = P.holeatedge; % 1/0 if unit cell terminates in middle of hole/dielectric


% prefixes for filenames
if evenz == 1
    txt_zsym = 'evenz';
    txt_sol = 'even z';
elseif evenz == -1
    txt_zsym = 'oddz';
    txt_sol = 'odd z';
else 
    txt_zsym = 'no_zsym';
    txt_sol = 'no z';
end
% prefixes for filenames
if eveny == 1
    txt_ysym = 'eveny';
    txt_sol_y = 'even y';
elseif eveny == -1
    txt_ysym = 'oddy';
    txt_sol_y = 'odd y';
else 
    txt_ysym = 'no_ysym';
    txt_sol_y = 'no y';
end

% %% Define k-points for sweep over wavevectors (2D band structure)
% % adapted from phononic crystal model on COMSOL
% 
% % parameter node for COMSOL model
% % k runs from 0 to 3: 0-->1 for Gamma-X, 1-->2 for X-->M, 2-->3 for
% % M-Gamma
% model.param.set('k', '0');
% model.param.set('a', [num2str(a),'[m]']);
% model.param.set('kx', 'if(k<1,pi/a*k,if(k<2,pi/a,(3-k)*pi/a))');
% model.param.set('ky', 'if(k<1,0,if(k<2,(k-1)*pi/a,(3-k)*pi/a))');
% 
% for ki = 0:3*kpts-1
%     ds.k_norm(ki+1,1) = ki/kpts;
%     ds.kx_norm(ki+1,1) = ((ki/kpts)*(ki<kpts)+...                  % Gamma-X
%                         1*(ki>=kpts && ki<2*kpts)+...              % X-M
%                         (3*kpts-ki)/kpts*(ki>=2*kpts));            % M-Gamma
%     ds.ky_norm(ki+1,1) = (0*(ki<kpts)+...                          % Gamma-X
%                         (ki-kpts)/kpts*(ki>=kpts && ki<2*kpts)+... % X-M
%                         (3*kpts-ki)/kpts*(ki>=2*kpts));            % M-Gamma
% end
% 
% % compile expressions for input to COMSOL model
% kliststr = ['range(0,1/',num2str(kpts),',3-1/',num2str(kpts),')'];
% for ki = 1:3*kpts
%     kparamstr{ki} = ['"k", "',num2str((ki-1)/kpts),'"'];
% end

%% Define k-points for sweep over wavevectors (1D band structure)
% adapted from phononic crystal model on COMSOL

% parameter node for COMSOL model
% k runs from 0 to 3: 0-->1 for Gamma-X, 1-->2 for X-->M, 2-->3 for
% M-Gamma
model.param.set('k', '1');
model.param.set('a', sprintf('%.12g[m]', a));

% define k-points
model.param.set('kx', 'pi/a*k');
model.param.set('ky', '0');

for ki = 0:kpts
    ds.k_norm(ki+1,1) = ki/kpts;
    ds.kx_norm(ki+1,1) = (ki/kpts)*(ki<=kpts);                  % Gamma-X
    ds.ky_norm(ki+1,1) = 0;                         % Gamma-X
end
% compile expressions for input to COMSOL model
kliststr = ['range(0,1/',num2str(kpts),',1)'];
for ki = 1:kpts
    kparamstr{ki} = ['"k", "',num2str((ki-1)/kpts),'"'];
end
% kliststr = ['0'];
% for ki=0:kpts
%     ds.kx(ki+1) = 0 + (pi/P.a)*ki/kpts;
%     if ki > 0
%         kliststr = [kliststr,', ',num2str(ds.kx(ki+1))];
%     end
%     kparamstr{ki+1} = ['"k", "',num2str(ds.kx(ki+1)),'"'];
% end

%% Set up the geometry
if strcmp(P.celltype,'boomerang_strip_v2')
    [model,P] = buildBoomerangUnitCellStrip_v2(model,P);
elseif strcmp(P.celltype,'hole')
    [model,P] = buildHoleUnitCell(model,P);
elseif strcmp(P.celltype,'rib')
    % Rib cell (spine + centred rib, optional sidewall angle P.d). Its
    % optional air region would become a second domain, and the material and
    % physics below use selection.all, so it would silently turn into the
    % beam material. Refuse that.
    if isfield(P,'run_optical') && P.run_optical
        error('runBands:ribOptical', ...
            ['P.run_optical = 1 adds an air domain to the rib cell, which ' ...
             'runBands would assign the beam material. Set P.run_optical = 0 ' ...
             'for mechanical bands.']);
    end
    [model,P] = buildRibUnitCell_LN(model,P);
elseif strcmp(P.celltype,'Snowflake_strip')
    [model,P] = buildSnowflakeStrip_3D(model,P);
elseif strcmp(P.celltype,'boomerang_lower')
    [model,P] = buildLowerBoomerangUnitCell(model,P);
elseif strcmp(P.celltype,'cross_strip')
    % Square-lattice strip of P.ncell cross cells. Must be matched BEFORE the
    % bare else below, which is a fallthrough to buildBoomerangStrip_3D rather
    % than an "unknown celltype" error - without this branch a cross_strip run
    % would silently try to build a boomerang strip.
    [model,P] = buildCrossStrip(model,P);
elseif strcmp(P.celltype,'rib2')
    % Elliptical edge-notch cell (Python celltype 'rib2'). Mechanics only:
    % validateRib2Params, called by the builder, rejects P.run_optical and
    % P.fixed_bc. Must sit before the bare else (boomerang fallthrough).
    [model,P] = buildRib2UnitCell(model,P);
else
    [model,P] = buildBoomerangStrip_3D(model,P);
end

if P.plotgeom
    figure;
    mphgeom(model)
    % pathFig = [P.datLoc,fBase,'\',fBase,'_geom'];
    % saveas(gcf,[pathFig,'.fig']);
    % saveas(gcf,[pathFig,'.png']);
end

%% Define material and properties
matTags = mphmodel(model.material);
P = LoadMaterialParams(P);
% create material nodes
if ~isfield(matTags,beamMat)
    bMat = model.material.create(beamMat);
else
    bMat = model.material(beamMat);
end
bMat.label(beamMat);
bMat_def = bMat.propertyGroup('def');

% density
mbfem.rho = P.rho;
bMat_def.set('density', mbfem.rho);

% rotate crystal from [100] direction, about normal to {100}
if (isfield(P,'rxtal') && isfield(P,'D'))
    [~,D] = RotateXtalTensor(P.D,P.rxtal);
    P.D = D;
    ds.P = P;      
end

% define anisotropic material (and generate full 6x6 elasticity matrix), 
% or define material based on Young's modulus and Poisson's ratio
if isfield(P,'D')
    if length(P.D) < 21
        error('Insufficient number of stiffness constants specified');
    end
    bMat_aniso = bMat.propertyGroup.create('AnisotropicVoGrp', 'Anisotropic, Voigt notation');
    bMat_aniso.set('DVo', P.D);
    
elseif (isfield(P,'E') && isfield(P,'nu')) 
    mbfem.nu = P.nu;
    mbfem.E = P.E;
    bMat_def.set('youngsmodulus', mbfem.E);
    bMat_def.set('poissonsratio', mbfem.nu);
else
    error('No stiffness type specified');
end

% jagged_array = NET.createArray('System.Int32[]',1);
% domain_num = [1];
% jagged_array(1) = domain_num;
% mbfem.b_domind = 1;
bMat.selection.geom('geom1', 3);
model.component('comp1').geom('geom1').run;
% bMat.selection.set(mbfem.b_domind);
bMat.selection.all;


%% Setup the physics and boundary conditions
smech = model.physics.create('smech', 'SolidMechanics', 'geom1');
if (isfield(P,'rxtal') && isfield(P,'D'))
    smech.feature('lemm1').set('SolidModel', 'Anisotropic');
    smech.feature('lemm1').set('AnisotropicOption', 'AnisotropicVo');
    smech.feature('lemm1').set('DVo_mat', 'from_mat');
elseif (isfield(P,'E') && isfield(P,'nu')) 
    smech.feature('lemm1').set('SolidModel', 'Isotropic');
    smech.feature('lemm1').set('IsotropicOption', 'Enu');
    smech.feature('lemm1').set('E_mat', 'from_mat');
    smech.feature('lemm1').set('nu_mat', 'from_mat');
end
smech.feature('lemm1').set('rho_mat', 'from_mat');
% smech.selection.set(mbfem.b_domind);
smech.selection.all;
% lem = linear elastic material

%% boundary conditions
% all BCs set to free by default
clear bnds
bnds.pbc_inds = [];
if P.fixed_bc
    fixedBCs = smech.feature.create('fix1', 'Fixed', 2);
end
if P.fixed_bc && isfield(P,'bndSel') && isfield(P.bndSel,'yFixed') && ...
        ~isempty(P.bndSel.yFixed)
    %% PREFERRED PATH - a NAMED selection supplied by the geometry builder
    % Exactly how pbcX and symBCs below get their boundaries, and the only
    % mechanism in this file that has never needed the geometry to be described
    % twice. buildCrossStrip returns P.bndSel.yFixed = 'geom1_yFixedSel', a
    % BoxSelection isolating the y = yTop face, and the name re-resolves every
    % time the geometry is rebuilt - so it cannot go stale when P.ncell,
    % P.mbevenz or a fillet radius changes, the way a captured index list does.
    %
    % Note this is NOT 'geom1_yboundaries_bnd': that one deliberately holds
    % BOTH y faces because the symmetry/antisymmetry path below needs the pair.
    fixedSelTag = P.bndSel.yFixed;
    fixedBCs.selection.named(fixedSelTag);

    % Resolve it purely to check it is not empty. An empty Fixed feature is the
    % dangerous failure: COMSOL solves happily and the result looks like a
    % converged free-boundary run, so this must stay an error.
    try
        fixedInds = double(model.selection(fixedSelTag).entities(2));
    catch
        try
            fixedInds = double(model.selection(fixedSelTag).inputEntities());
        catch
            fixedInds = [];
        end
    end
    fixedInds = reshape(fixedInds, 1, []);
    if isempty(fixedInds)
        error('runBands:fixedSelEmpty', ...
            ['P.fixed_bc = 1 with the named selection ''%s'' from celltype ' ...
             '''%s'', but it resolves to no boundaries, so the Fixed ' ...
             'condition would constrain nothing and the solve would silently ' ...
             'return free-boundary modes. Check that the geometry builder ' ...
             'finalized the geometry (geom.run, not geom.runAll) before ' ...
             'returning, and that the selection box still straddles the ' ...
             'intended face.'], fixedSelTag, P.celltype);
    end
    bnds.fixed_inds = fixedInds;
    disp(['Fixed (zero displacement) BC on ',fixedSelTag, ...
          ' -> boundaries [',num2str(fixedInds),']']);
elseif P.fixed_bc
    %% FALLBACK PATH - the P.xEnd*/P.yEnd* index lists
    % For celltypes whose builders supply no named fixed-BC selection:
    % sweep_boomerangLower_code.m:67 and sweep_boomerangLower_code_v2.m:63,:113
    % run fixed_bc = 1 through buildLowerBoomerangUnitCell, which returns
    % indices only. Behaviour here is unchanged from before either field
    % existed.
    %
    % WHICH faces get the condition: P.fixed_faces, any nonempty subset of
    % {'xEnd1','xEnd2','yEnd1','yEnd2'}, naming the fields the geometry builder
    % filled in with boundary indices.
    %
    % The default {'yEnd2'} is exactly what this block did originally: only the
    % y = Ly / y = yTop face was passed to fixedBCs.selection.set (fixedYinds
    % was [fixedY2]), and the x faces were deliberately commented out so they
    % keep the Floquet pair created below.
    %
    % Do NOT list an x face here while the Floquet condition below is active:
    % clamping a face that is one half of a periodic pair over-constrains it and
    % COMSOL will either complain or silently win with the constraint.
    if isfield(P,'fixed_faces')
        fixedFaces = P.fixed_faces;
        if ischar(fixedFaces)
            fixedFaces = {fixedFaces};
        end
    else
        fixedFaces = {'yEnd2'};
    end
    validFaces = {'xEnd1','xEnd2','yEnd1','yEnd2'};
    if ~iscellstr(fixedFaces) || isempty(fixedFaces) || ...
            ~all(ismember(fixedFaces, validFaces))
        error('runBands:badFixedFaces', ...
            ['P.fixed_faces must be a char or a nonempty cellstr drawn from ' ...
             '{%s}. Leave it unset for the default {''yEnd2''}.'], ...
            strjoin(validFaces, ', '));
    end
    fixedFaces = unique(fixedFaces);

    fixedInds = [];
    for fi = 1:numel(fixedFaces)
        faceName = fixedFaces{fi};
        if ~isfield(P, faceName) || isempty(P.(faceName))
            % An empty index list would create a Fixed feature that constrains
            % nothing, which looks like a converged free-boundary solve.
            error('runBands:fixedFaceEmpty', ...
                ['P.fixed_bc = 1 asks for a fixed condition on P.%s, but the ' ...
                 'geometry builder for celltype ''%s'' returned no boundary ' ...
                 'indices for it.'], faceName, P.celltype);
        end
        fixedInds = [fixedInds, reshape(double(P.(faceName)), 1, [])]; %#ok<AGROW>
    end
    fixedInds = unique(fixedInds);
    bnds.fixed_inds = fixedInds;

    % set the fixed BCs
    fixedBCs.selection.set(fixedInds);
    disp(['Fixed (zero displacement) BC on ',strjoin(fixedFaces,', '), ...
          ' -> boundaries [',num2str(fixedInds),']']);
end

% periodic BCs for yz planes at x = +/- a/2
pbcX = smech.create('pbcX', 'PeriodicCondition', 2);
pbcX.label('Periodic BC, x-direction');
pbcX.set('PeriodicType', 'Floquet');
pbcX.selection.named('geom1_xboundaries_bnd');
pbcX.set('kFloquet', {'kx'; '0'; '0'});        %initialize Floquet vector (1D band structures)

% symmetric BC for xy plane containing point (0,0,0)
symBCs = smech.create('symBCs', 'SymmetrySolid', 2);
symBCs2 = smech.create('symBCsy', 'SymmetrySolid', 2);
symBCs.label('Symmetric BC');
symBCs2.label('Symmetric BC y');


% if (~isempty(bnds.sym_inds))
%     symBCs.selection.set(bnds.sym_inds);
% end

% anti-symmetric BC for xy plane containing point (0,0,0)
asymBCs = smech.create('asymBCs', 'Antisymmetry', 2);
asymBCs.label('Anti-symmetric BC');
asymBCs2 = smech.create('asymBCsy', 'Antisymmetry', 2);
asymBCs2.label('Anti-symmetric BC y');
bnds.asym_inds = [];


if eveny==1
    symBCs2.active(true);
    asymBCs2.active(false);
    symBCs2.selection.named('geom1_yboundaries_bnd');
end
if eveny==-1
    symBCs2.active(false);
    asymBCs2.active(true);
    asymBCs2.selection.named('geom1_yboundaries_bnd');
end

if evenz == 1
    symBCs.active(true);
    asymBCs.active(false);
    symBCs.selection.named('geom1_ZsymSel');
end
if evenz == -1 
    symBCs.active(false);
    asymBCs.active(true);
    asymBCs.selection.named('geom1_ZsymSel');
end

if evenz == 0 && eveny==0
    symBCs.active(false);
    asymBCs.active(false);
    symBCs2.active(false);
    asymBCs2.active(false);
end
    
% cross_strip has no mirror plane at y = 0 or y = Ly (buildCrossStrip emits
% both y faces as an ordinary boundary pair, not a symmetry plane), so it runs
% with eveny = 0 while evenz = +-1. The block just above only deactivates the y
% symmetry features when BOTH evenz and eveny are zero, so in that combination
% symBCsy and asymBCsy are left active carrying an empty selection. Turn them
% off explicitly. Guarded on the celltype so that no existing celltype sees any
% change - the strip scripts in this directory all run TwoSymPlanes = 1, which
% drives eveny to +-1 and never reaches this case.
if strcmp(P.celltype,'cross_strip') && eveny == 0
    symBCs2.active(false);
    asymBCs2.active(false);
end
% Same situation for rib: with P.mbeveny = 0 buildRibUnitCell_LN builds the
% full y extent and emits no 'yboundaries', so the y features would sit
% active with an empty selection.
if strcmp(P.celltype,'rib') && eveny == 0
    symBCs2.active(false);
    asymBCs2.active(false);
end
% rib2: the same for both cuts. With P.mbeveny = 0 (P.mbevenz = 0)
% buildRib2UnitCell builds the full y (z) extent and creates no
% 'yboundaries' ('ZsymSel'), so the matching pair would sit active with an
% empty selection. evenz = 0 with eveny = +-1 is the Python template's own
% configuration (TwoSymPlanes = 0, zSymCondition = 0).
if strcmp(P.celltype,'rib2')
    if eveny == 0
        symBCs2.active(false);
        asymBCs2.active(false);
    end
    if evenz == 0
        symBCs.active(false);
        asymBCs.active(false);
    end
end


mbfem.bnds = bnds;

disp('Solid Mechanics added - boundary conditions done');

%% Add the solver and the solver sequences
% add parametric and eigenfrequency study
study = model.study.create('study');
std_param = study.create('std_param', 'Parametric');
std_param.set('pname', 'k');
std_param.set('plistarr', kliststr);
std_param.set('punit', '');
std_eigv = study.create('std_eigv','Eigenfrequency');
std_eigv.set('neigsactive',true).set('neigs',nbands);
std_eigv.set('shiftactive',true).set('shift',num2str(freq));

solv = model.sol.create('solv');
solv.study('study');           % connect solver sequence to study node
solv.attach('study');         % comes from .m saved from GUI - needed?
solv_stdstep = solv.create('solv_stdstep', 'StudyStep'); % define study step, vars, solver node
solv_stdstep.set('study','study').set('studystep','std_eigv');
solv_vars = solv.create('solv_vars', 'Variables');
solv_vars.set('control','std_eigv');
solv_eigv = solv.create('solv_eigv', 'Eigenvalue');
solv_eigv.set('transform', 'eigenfrequency');
solv_eigv.set('control','std_eigv');
solv_eigv.set('eigref',num2str(freq));
solv_eigv.feature('dDef').set('linsolver', 'spooles');
solv_eigv.feature('aDef').set('complexfun', 'off');

psolv = model.sol.create('psolv');
psolv.study('study');

% add batch job configuration for parameter sweep
pbatch = model.batch.create('pbatch', 'Parametric');
pbatch_solseq = pbatch.create('pbatch_solseq', 'Solutionseq');
pbatch.study('study');
pbatch.attach('study');
pbatch.set('pname', 'k');
pbatch.set('plistarr', kliststr);
pbatch.set('punit', '');
pbatch.set('err', true);
pbatch.set('control', 'std_param');
pbatch_solseq.set('psol', 'psolv');
pbatch_solseq.set('param', kparamstr);
pbatch_solseq.set('seq', 'solv');

disp('Study, solver, sweep and batch nodes added');

%% Add Mesh
mesh_quality = meshSize;
mesh = model.mesh.create('mesh', 'geom1');
display(['Meshing with quality: ' num2str(mesh_quality)]);
mesh.autoMeshSize(mesh_quality).run;

%% Adjust mesh if max DOFs exceeded
mesh_ok = 0;
% Xmesh info - get degrees of freedom
mbfem.xmesh = mphxmeshinfo(model, 'soltag', 'solv', ...
                                   'studysteptag', 'solv_stdstep');
dofs = mbfem.xmesh.ndofs;
display(['Estimated no. of DoFs: ' num2str(dofs)]);

while (~mesh_ok) && (mesh_quality < 10)
    while (dofs >= max_dof) && (mesh_quality < 10)
        mesh_quality = mesh_quality + 1;
        display(['Meshing with quality: ' num2str(mesh_quality)]);
        mesh.autoMeshSize(mesh_quality).run;
        mbfem.xmesh = mphxmeshinfo(model, 'soltag', 'solv', ...
                                           'studysteptag', 'solv_stdstep');
        dofs = mbfem.xmesh.ndofs;
        display(['Estimated no. of DoFs: ' num2str(dofs)]);
    end
    mesh_ok = 1;
end
% mphsave('test_geom')
% % debugging 
% mphlaunch(model);
%% Solve for bands
solv.runAll;
pbatch.run;

%% set up results node 

model.result.dataset('dset1').tag('dset');
dset = model.result.dataset('dset');
dset.set('solution', 'solv');
model.result.dataset('dset2').tag('pdset');
pdset = model.result.dataset('pdset');
pdset.set('solution', 'psolv');

if P.saveplots
%     % create sector dataset
%     xySymFac = 2^abs(eveny);
%     zSym = abs(evenz)*strcmp(P.xsect,'rect');
%     zSymFac = 2^zSym;
%     
%     dsetTags = mphmodel(model.result.dataset);
%     
%     if ~isfield(dsetTags,'pdset_sec')
%         pdset_sec = model.result.dataset.create('pdset_sec', 'Sector3D');
%     else
%         pdset_sec = model.result.dataset('pdset_sec');
%     end
% 
%     pdset_sec.label('M Sol Full Beam XY');
%     pdset_sec.set('data', 'pdset');
%     pdset_sec.set('method', 'twopoint');
%     pdset_sec.setIndex('genpoints', '0', 0, 0); % set axis data
%     pdset_sec.setIndex('genpoints', '0', 0, 1);
%     pdset_sec.setIndex('genpoints', '0', 0, 2);
%     pdset_sec.setIndex('genpoints', '0', 1, 0);
%     pdset_sec.setIndex('genpoints', '0', 1, 1);
%     pdset_sec.setIndex('genpoints', '1', 1, 2);
%     pdset_sec.set('sectors', xySymFac);
%     pdset_sec.set('trans', 'rotrefl');          % transformation: rotate and reflect
%     pdset_sec.set('reflaxis', {'1' '0' '0'});   % reflection axis

    model.result.dataset.create('sec1', 'Sector3D');
    if P.TwoSymPlanes
        model.result.dataset('sec1').set('sectors', 4);
    else 
        model.result.dataset('sec1').set('sectors', 2);
    end
    if ~evenz==0 || ~eveny==0
        model.result.dataset('sec1').set('trans', 'rotrefl');
    end
    model.result.dataset('sec1').set('data', 'pdset');
    if eveny==-1 && evenz==1
        model.result.dataset('sec1').set('pddir', {'1' '0' '0'});
        model.result.dataset('sec1').set('reflaxis', {'0' '0' '1'});
        model.result.dataset('sec1').set('rotinv', true);
        model.result.dataset('sec1').set('reflinv', true);
    elseif evenz==-1 && eveny==1
        model.result.dataset('sec1').set('pddir', {'1' '0' '0'});
        model.result.dataset('sec1').set('reflaxis', {'0' '0' '1'});
        % model.result.dataset('sec1').set('reflinv', true);
        model.result.dataset('sec1').set('rotinv', true);
    elseif evenz==-1 && eveny==-1
        model.result.dataset('sec1').set('pddir', {'1' '0' '0'});
        model.result.dataset('sec1').set('reflaxis', {'0' '1' '0'});
        % model.result.dataset('sec1').set('rotinv', true);
        model.result.dataset('sec1').set('reflinv', true);
    else 
        model.result.dataset('sec1').set('pddir', {'1' '0' '0'});
        model.result.dataset('sec1').set('reflaxis', {'0' '0' '1'});
        % model.result.dataset('sec1').set('rotinv', true);
    end

%     pdsetPlot = 'pdset_sec';
% 
%     if zSym
%         if ~isfield(dsetTags,'pdset_secZ')
%             pdset_sec = model.result.dataset.create('pdset_secZ', 'Sector3D');
%         else
%             pdset_sec = model.result.dataset('pdset_secZ');
%         end
%         pdset_sec.label('M Sol Full Beam XYZ');
%         pdset_sec.set('data', 'pdset_sec');
%         pdset_sec.set('method', 'twopoint');
%         pdset_sec.setIndex('genpoints', '0', 0, 0); % set axis data
%         pdset_sec.setIndex('genpoints', '0', 0, 1);
%         pdset_sec.setIndex('genpoints', '0', 0, 2);
%         pdset_sec.setIndex('genpoints', '1', 1, 0);
%         pdset_sec.setIndex('genpoints', '0', 1, 1);
%         pdset_sec.setIndex('genpoints', '0', 1, 2);
%         pdset_sec.set('sectors', zSymFac);
%         pdset_sec.set('trans', 'rotrefl');          % transformation: rotate and reflect
%         pdset_sec.set('reflaxis', {'0' '1' '0'});   % reflection axis
%         if evenz==-1
%             pdset_sec.set('rotinv', 'on');  % odd symmetry about z-plane
%             pdset_sec.set('reflinv', 'on');
%         end
%         pdsetPlot = 'pdset_secZ';
%         
%     end

    % if evenz == -1
    %     model.result.dataset('sec1').set('reflinv', 'on');
    % end
    
    % create 3D plot group for displacement field
    dispplot = model.result.create('dispplot', 'PlotGroup3D');
    dispplot.set('data','sec1');
    dispplot.set('solrepresentation', 'solutioninfo');
    dispplot.set('titletype', 'none');
    dispplot_vol = dispplot.create('dispplot_vol', 'Volume');
    dispplot_vol.set('rangedataactive','on').set('rangecoloractive','on');
    dispplot_def = dispplot_vol.create('dispplot_def', 'Deform');
    dispplot_vol.set('data', 'parent');
    dispplot.run;

%     % create 3D plot group for strain profile
%     strplot = model.result.create('strplot', 'PlotGroup3D');
%     strplot.set('data',pdsetPlot);
%     strplot.set('solrepresentation', 'solutioninfo');
%     strplot.set('titletype', 'none');
%     strplot_slc = strplot.create('strplot_slc', 'Slice');
%     strplot_slc.set('planetype', 'quick');
%     strplot_slc.set('quickxmethod', 'coord').set('quickx', (1-holeatedge/2)*a);
%     strplot_slc.set('rangedataactive','on').set('rangecoloractive','on');
%     strplot_slc.set('data', 'parent');
%     strplot.run;
    
end

%% Save data and plots
if ~exist([P.datLoc,P.fileBase],'dir') && P.saveplots
    mkdir([P.datLoc,P.fileBase])
end

% extract solution info from parameter sweep
sols = mphsolutioninfo(model);
lambda_inds = find(strcmp(sols.psolv.mapheaders,'lambda'));
k_inds = find(strcmp(sols.psolv.mapheaders,'kx'));
inner_inds = find(strcmp(sols.psolv.mapheaders,'Inner'));
outer_inds = find(strcmp(sols.psolv.mapheaders,'Outer'));

% assemble solutions
for ki = 0:kpts
%     fem = mbfem;
    % assemble eigenvalues and eigenfrequencies
    lambda_ki = find(sols.psolv.map(:,outer_inds)==ki+1);
    fem.sol.lambda = sols.psolv.map(lambda_ki,lambda_inds);
    fem.sol.freqs = abs(fem.sol.lambda)/(2*pi);
    for nb = 1:nbands
        ds.F(ki+1,nb) = fem.sol.freqs(nb);
    end
%     ds.kx_norm = transpose(ds.kx/(pi/P.a));
    
    % save displacement and strain profile for all bands at 
    % high symmetry points (Gamma, X, M)
    if P.saveplots && mod(ki,kpts) == 0
        for nb = 1:nbands
            
            % text strings for k-points
            kpt_txts = {'G','X','M'};
            kpt_ttls = {'\Gamma','X','M'};
            
            % plot 3D displacement profile
            dispExpr = 'abs(solid.disp)';
            dispMax = mphmax(model,dispExpr,'volume','Dataset','pdset',...
                             'solnum',nb,'outersolnum',ki+1);
            dispplot.set('looplevel',{num2str(nb) num2str(ki+1)});
            dispplot_vol.set('expr',dispExpr);
            dispplot_vol.set('rangedatamin','0').set('rangedatamax',dispMax);
            dispplot_vol.set('rangecolormin','0').set('rangecolormax',dispMax);
            dispplot.run;
            
            figure;
            mphplot(model,'dispplot');
            title(['Displacement, ',txt_sol,txt_sol_y,', ',kpt_ttls{ki/kpts+1},'-point, ',...
                   'band no. ',num2str(nb),', ',...
                   '\omega_m = ' num2str(ds.F(ki+1,nb)/1e9) ' GHz']);
            %title(['Displacement at ' kpt_txt '-point, band no. ' num2str(nb) ', eigenfreq = ' num2str(ds.F(ki+1,nb)/1e9) ' GHz']);
            colorbar('eastoutside');
            caxis([0 dispMax]);
            colormap(colortable('Rainbow'));
            daspect([1 1 1]);
            view(3)
            %axis tight
            axis off
            
            % filenames of displacement plots
            fname_fig = [txt_zsym,txt_ysym,'_disp_',kpt_txts{ki/kpts+1},'_band_',num2str(nb),'.png'];
            pathFig = [P.datLoc,P.fileBase,'\',fname_fig];
            saveas(gcf,pathFig);
            close all;
        end  % for nb = 1:nbands
        
        % save fem data struct
        if ki == 0 
            ds.femG = fem;
        elseif ki == kpts 
            ds.femX = fem;
        elseif ki == 2*kpts %in: for nb = 1:nbands
            ds.femM = fem;
        end
        
    end  % P.saveplots && mod(ki,kpts) == 0
    
end

% postprocess F and k
% append results from Gamma-point simulations to end of array
% ds.F(end+1,1:nbands) = ds.F(1,1:nbands);
% ds.kx_norm(end+1) = ds.kx_norm(1);
% ds.k_norm = ds.kx_norm;     % for 1D band structures

%% optional: y-displacement fraction of every mode (opt-in)
% Off unless P.exportFy is set, so every existing caller is unaffected. Node
% sums, as python-scripts/scripts/run_opt_comsol.py (_fy_from_nodes). Uses the
% dependent variables u, v, w, and the same (outersolnum, solnum) -> ds.F
% mapping as exportBandModes.
if isfield(P,'exportFy') && ~isempty(P.exportFy) && any(P.exportFy)
    ds.fy = nan(kpts+1, nbands);
    fyChk = nan(1, kpts+1);
    for ki = 0:kpts
        dat = mpheval(model, {'u','v','w'}, 'dataset', 'pdset', 'edim', 3, ...
            'outersolnum', ki+1, 'solnum', 1:nbands, 'complexout', 'on');
        uu = dat.d1;  vv = dat.d2;  ww = dat.d3;
        if size(uu,1) ~= nbands && size(uu,2) == nbands   % modes along rows
            uu = uu.';  vv = vv.';  ww = ww.';
        end
        v2 = sum(abs(vv).^2, 2);
        ds.fy(ki+1,:) = (v2 ./ (sum(abs(uu).^2, 2) + v2 + sum(abs(ww).^2, 2))).';
        try
            fq = mphglobal(model, 'freq', 'dataset', 'pdset', ...
                'outersolnum', ki+1, 'solnum', 1:nbands);
            fyChk(ki+1) = max(abs(abs(fq(:)') - ds.F(ki+1,:))./max(ds.F(ki+1,:), 1));
        catch
        end
    end
    if any(fyChk > 1e-6)
        warning('runBands:fyOrderMismatch', ...
            ['ds.fy does not line up with the columns of ds.F (max relative ' ...
             'frequency mismatch %.2g).'], max(fyChk));
    end
end

%% optional: sample the mode shapes for band tracking (opt-in)
% Off unless P.exportModes is set, so every existing caller is unaffected.
% Must run here: the solved model is cleared by the next runBands call.
%   P.exportModes = true                  fields at X, default grid
%   P.exportModes = struct('k','all')     'X' | 'GX' | 'all' | row indices of ds.F
% See exportBandModes.m and trackRibBands.m.
if isfield(P,'exportModes') && ~isempty(P.exportModes) && ...
        (isstruct(P.exportModes) || any(P.exportModes))
    if ~strcmp(P.celltype,'rib')
        error('runBands:exportModesCelltype', ...
            ['P.exportModes is implemented for celltype ''rib'' only ' ...
             '(the sampling grid is ribModeGrid). Got ''%s''.'], P.celltype);
    end
    ds.modes = exportBandModes(model, P, ds);
end

%% saving the mph files for debugging purposes 
if P.saveMPH
    path_mph = [P.datLoc,P.fileBase,'\bands_',txt_zsym,'.mph'];
    mphsave(model, path_mph);
end

% %% test save
% datLoc = 'L:\Individuals\cchia\OMC\COMSOL\FEMscripts\testCrossBands\';
% mphsave(model,[datLoc,'testCross.mph']);


ds.P = P;
end

