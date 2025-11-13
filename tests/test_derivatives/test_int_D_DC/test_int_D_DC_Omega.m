clear all; close all; clc;
restoredefaultpath

warning('off', 'nrbderiv:SecondDerivative');
warning('off', 'geopdes:nrbmultipatch');

addpath(genpath("../../../"));

%%
srf = GEO_Test(preview=false);

[space, mesh, space_geo, space_geo_mp] = test_generate_spaces(srf);
ControlPoints = test_modify_surface(srf, space_geo_mp, space_geo.ndof);

A = int_Omega(mesh);

%%
dA_dC_ana = int_D_DC_Omega(space_geo, mesh);
dK_dC_num = zeros(size(dA_dC_ana));

%%
progressbar('Init: ')

Step = 1e-8;
for Index = 1:space_geo.ndof
    for Dim = 1:2
        [~, srf1] = test_modify_surface(srf, space_geo_mp, space_geo.ndof, "Numbers", Index, "Dimensions", Dim, "Change", Step);

        [space1, mesh1] = test_generate_spaces(srf1);
        
        A1 = int_Omega(mesh1); 
        
        dK_dC_num(Index,Dim) = (A1-A) / Step;
    end
    progressbar(Index/space_geo.ndof)
end
progressbar('done')

%%
e_rel = 1e-5;
e_abs = 1e-5;

err = abs(double(dK_dC_num)-double(dA_dC_ana))./(max(abs(double(dA_dC_ana)*e_rel), e_abs*ones(size(dA_dC_ana))));

indices = find(err>1);
if numel(indices) > 0
    errValsAna = dA_dC_ana(indices);
    errValsNum = dK_dC_num(indices);
end

maxErrf = max(err, [], 'all')

assert(maxErrf<1, "Error norm must be smaller than one")
