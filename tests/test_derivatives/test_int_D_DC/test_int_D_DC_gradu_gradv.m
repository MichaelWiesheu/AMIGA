clear all; close all; clc;
restoredefaultpath

warning('off', 'nrbderiv:SecondDerivative');
warning('off', 'geopdes:nrbmultipatch');

addpath(genpath("../../../"));

%%
srf = GEO_Test(preview=false);

[space, mesh, space_geo, geo_conn] = test_generate_spaces(srf,"Subdivisions",[10,10]);
ControlPoints = test_modify_surface(srf, geo_conn, space_geo.ndof);
% patches = 1:numel(srf);
% %%
% 
% SubdividionsPatches = [10, 10];
% FormFunctionDegree = [2, 2];
% DegreeQuadrature = FormFunctionDegree+1;
% 
% [geometry, Boundaries, Interfaces, Subdomains, BoundaryInterfaces] = mp_geo_load(srf);
% NumberGeometries = numel(geometry);
% meshes = cell (1, NumberGeometries);
% spaces  = cell (1, NumberGeometries);
% spaces_geo = cell (1, NumberGeometries);
% % create space partition and form functions
% for iptc = 1:NumberGeometries
%   [knots, zeta] = kntrefine (geometry(iptc).nurbs.knots, SubdividionsPatches-1, FormFunctionDegree, FormFunctionDegree - 1);
%   rule      = msh_gauss_nodes (DegreeQuadrature);
%   [qn, qw]  = msh_set_quad_nodes (zeta, rule);
%   meshes{iptc} = msh_cartesian (zeta, qn, qw, geometry(iptc));
%   spaces{iptc}  = sp_bspline (knots, FormFunctionDegree, meshes{iptc});
%   spaces_geo{iptc} = sp_nurbs(geometry(iptc).nurbs, meshes{iptc});
% end
% msh_mp = msh_multipatch(meshes, Boundaries);
% space_mp  = sp_multipatch(spaces, msh_mp, Interfaces, BoundaryInterfaces);
% space_mp_geo = sp_multipatch(spaces_geo, msh_mp, Interfaces, BoundaryInterfaces);
% %%
% mshEval = cell (1, NumberGeometries);
% spaceEval  = cell (1, NumberGeometries);
% spaceEvalGeo = cell (1, NumberGeometries);
% for iPatch = 1:NumberGeometries
%     mshEval{iPatch} = msh_precompute(msh_mp.msh_patch{iPatch});
%     spaceEval{iPatch}  = sp_precompute(space_mp.sp_patch{iPatch}, mshEval{iPatch}, 'gradient', true);
%     spaceEvalGeo{iPatch}  = sp_precompute(space_mp_geo.sp_patch{iPatch}, mshEval{iPatch}, 'value', true, 'gradient', true);
% end
% space = SPACE_2D(spaceEval, space_mp.gnum, 1);
% space_geo = SPACE_2D(spaceEvalGeo, space_mp_geo.gnum, 1);
% mesh = MESH_2D(mshEval);
% %%
% ControlPoints = zeros(space_mp_geo.ndof, 4);
% for i  = 1:space_mp_geo.npatch
%     ind_loc = space_mp_geo.gnum{i};
%     ControlPoints(ind_loc, 1) = reshape(geometry(i).nurbs.coefs(1, :, :, :)./geometry(i).nurbs.coefs(4, :, :, :), [], 1);
%     ControlPoints(ind_loc, 2) = reshape(geometry(i).nurbs.coefs(2, :, :, :)./geometry(i).nurbs.coefs(4, :, :, :), [], 1);
%     ControlPoints(ind_loc, 3) = reshape(geometry(i).nurbs.coefs(3, :, :, :)./geometry(i).nurbs.coefs(4, :, :, :), [], 1);
%     ControlPoints(ind_loc, 4) = reshape(geometry(i).nurbs.coefs(4, :, :, :), [], 1);
% end
% 
% %%
nu = 1e5;
K = int_gradu_gradv(space, space, mesh, nu);

%%
tic
dK_dC_ana = nu*int_D_DC_gradu_gradv(space, space, space_geo, mesh);
toc
dK_dC_num = sptensor(size(dK_dC_ana));

%%
progressbar('Init: ')

Step = 1e-8;
for Index = 1:space_geo.ndof
    for Dim = 1:2
        % srf1 = srf;
        % 
        % 
        % ControlPoints1 = ControlPoints;
        % ControlPoints1(Index, Dim) = ControlPoints(Index, Dim) + Step;
        % % Modify Surface
        % for i  = 1:space_mp_geo.npatch
        %     ind_loc = space_mp_geo.gnum{i};
        %     srf1(i).coefs(1, :, :, :) = reshape(ControlPoints1(ind_loc, 1).*ControlPoints1(ind_loc, 4), srf1(i).number);
        %     srf1(i).coefs(2, :, :, :) = reshape(ControlPoints1(ind_loc, 2).*ControlPoints1(ind_loc, 4), srf1(i).number);
        %     srf1(i).coefs(3, :, :, :) = reshape(ControlPoints1(ind_loc, 3).*ControlPoints1(ind_loc, 4), srf1(i).number);
        % end
        % %
        % [geometry1, Boundaries1, Interfaces1, Subdomains1, BoundaryInterfaces1] = mp_geo_load(srf1);
        % NumberGeometries = numel(geometry1);
        % meshes1 = cell (1, NumberGeometries);
        % spaces1  = cell (1, NumberGeometries);
        % spaces_geo1 = cell (1, NumberGeometries);
        % % create space partition and form functions
        % for iptc = 1:NumberGeometries
        %   [knots, zeta] = kntrefine (geometry1(iptc).nurbs.knots, SubdividionsPatches-1, FormFunctionDegree, FormFunctionDegree - 1);
        %   rule      = msh_gauss_nodes (DegreeQuadrature);
        %   [qn, qw]  = msh_set_quad_nodes (zeta, rule);
        %   meshes1{iptc} = msh_cartesian (zeta, qn, qw, geometry1(iptc));
        %   spaces1{iptc}  = sp_bspline (knots, FormFunctionDegree, meshes1{iptc});
        %   spaces_geo1{iptc} = sp_nurbs(geometry1(iptc).nurbs, meshes1{iptc});
        % end
        % msh_mp1 = msh_multipatch(meshes1, Boundaries1);
        % space_mp1  = sp_multipatch(spaces1, msh_mp1, Interfaces1, BoundaryInterfaces1);
        % 
        % mshEval1 = cell (1, NumberGeometries);
        % spaceEval1  = cell (1, NumberGeometries);
        % for iPatch = 1:NumberGeometries
        %     mshEval1{iPatch} = msh_precompute(msh_mp1.msh_patch{iPatch});
        %     spaceEval1{iPatch}  = sp_precompute(space_mp1.sp_patch{iPatch}, mshEval1{iPatch}, 'gradient', true);
        % end
        % space1 = SPACE_2D(spaceEval1, space_mp1.gnum, 1);
        % mesh1 = MESH_2D(mshEval1);

        [~, srf1] = test_modify_surface(srf, geo_conn, space_geo.ndof, "Numbers", Index, "Dimensions", Dim, "Change", Step);

        [space1, mesh1] = test_generate_spaces(srf1, "Subdivisions", [10,10]);
        
        K1 = int_gradu_gradv(space1, space1, mesh1, nu);
        
        dK_dC_num(:,:,Index,Dim) = sptensor((K1-K) / Step);
    end
    progressbar(Index/space_geo.ndof)
end
progressbar('done')

%%
e_rel = 1e-4;
e_abs = 1e2;

err = abs(double(dK_dC_num-dK_dC_ana))./(max(abs(double(dK_dC_ana)*e_rel), e_abs*ones(size(dK_dC_ana))));

indices = find(err>1);
if numel(indices) > 0
    errValsAna = dK_dC_ana(indices);
    errValsNum = dK_dC_num(indices);
end

maxErrf = max(err, [], 'all')

assert(maxErrf<1, "Error norm must be smaller than one")
% quit(0)
