clear all; close all; clc;
restoredefaultpath

warning('off', 'nrbderiv:SecondDerivative');
warning('off', 'geopdes:nrbmultipatch');

addpath(genpath("../../../"));

%%
srf = GEO_Test(preview=false);

[space, mesh, space_geo, space_geo_mp] = test_generate_spaces(srf);
ControlPoints = test_modify_surface(srf, space_geo_mp, space_geo.ndof);


rng(42);
% a = rand(space.ndof, 1)*1e-1;
z = rand(space.ndof, 1);
mat = test_MAT_Magnet(1.5, @(x,y) ones(size(x)));
db_dC = int_D_DC_gradv_v_Br_bot(space, space_geo, mesh, mat, z);

%%
db_dC_dC_ana = int_D_DC_DC_gradv_v_Br_bot(space, space_geo, mesh, mat, z);
db_dC_dC_num = zeros(size(db_dC_dC_ana));

%%
progressbar('Init: ')

Step = 1e-4;
for Index = 1:space_geo.ndof
    for Dim = 1:2
        [~, srf1] = test_modify_surface(srf, space_geo_mp, space_geo.ndof, "Numbers", Index, "Dimensions", Dim, "Change", Step);

        [space1, mesh1, space_geo1] = test_generate_spaces(srf1);
        
        db1_dC = int_D_DC_gradv_v_Br_bot(space1, space_geo1, mesh1, mat, z); 
        
        db_dC_dC_num(:,:,Index,Dim) = (db1_dC-db_dC) / Step;
    end
    progressbar(Index/space_geo.ndof)
end
progressbar('done')

%%
e_rel = 1e-5;
e_abs = 1e-5;

err = abs(double(db_dC_dC_num)-double(db_dC_dC_ana))./(max(abs(double(db_dC_dC_ana)*e_rel), e_abs*ones(size(db_dC_dC_ana))));

indices = find(err>1);
if numel(indices) > 0
    errValsAna = db_dC_dC_ana(indices);
    errValsNum = db_dC_dC_num(indices);
end

maxErrf = max(err, [], 'all')

assert(maxErrf<1, "Error norm must be smaller than one")
