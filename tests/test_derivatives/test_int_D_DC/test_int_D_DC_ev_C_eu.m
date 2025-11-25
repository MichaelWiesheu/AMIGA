clear all; close all; clc;
restoredefaultpath

warning('off', 'nrbderiv:SecondDerivative');
warning('off', 'geopdes:nrbmultipatch');

addpath(genpath("../../../"));

%%
srf = GEO_Test(preview=false);

[space, mesh, space_geo, space_geo_mp] = test_generate_spaces_vec(srf);
ControlPoints = test_modify_surface(srf, space_geo_mp, space_geo.ndof);

E  =  1e6; nu = 0.3;
C = E/((1+nu)*(1-2*nu))* [1-nu, nu, 0; nu, 1-nu, 0; 0, 0, (1-2*nu)/2];

K = int_ev_C_eu(space, space, mesh, C);

%%
dK_dC_ana = int_D_DC_ev_C_eu(space, space, space_geo, mesh, C);
%%
dK_dC_num = sptensor(size(dK_dC_ana));

%%
progressbar('Init: ')

Step = 1e-8;
for Index = 1:space_geo.ndof
    for Dim = 1:2
        [~, srf1] = test_modify_surface(srf, space_geo_mp, space_geo.ndof, "Numbers", Index, "Dimensions", Dim, "Change", Step);

        [space1, mesh1] = test_generate_spaces_vec(srf1);
        
        K1 = int_ev_C_eu(space1, space1, mesh1, C);
        
        dK_dC_num(:,:,Index,Dim) = sptensor((K1-K) / Step);
    end
    progressbar(Index/space_geo.ndof)
end
progressbar('done')

%%
e_rel = 1e-4;
e_abs = 1e-1;

err = abs(double(dK_dC_num-dK_dC_ana))./(max(abs(double(dK_dC_ana)*e_rel), e_abs*ones(size(dK_dC_ana))));

indices = find(err>1);
if numel(indices) > 0
    errValsAna = dK_dC_ana(indices);
    errValsNum = dK_dC_num(indices);
end

maxErrf = max(err, [], 'all')

assert(maxErrf<1, "Error norm must be smaller than one")
