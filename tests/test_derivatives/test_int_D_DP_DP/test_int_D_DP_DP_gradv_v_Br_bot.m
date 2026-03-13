clear all; close all; clc;
restoredefaultpath

warning('off', 'nrbderiv:SecondDerivative');
warning('off', 'geopdes:nrbmultipatch');

addpath(genpath("../../../"));

%%
testParams.a = 0.6;
testParams.b = 0.7;
testParams.r = 2;
% testParams.phi = 0.7;
args = namedargs2cell(testParams);
[srf, reg, bnd, allParams] = GEO_Test("preview", false, args{:});

[space, mesh, space_geo, space_geo_mp] = test_generate_spaces(srf);
ControlPoints = test_modify_surface(srf, space_geo_mp, space_geo.ndof);

params_dCdP = test_params2struct(testParams);
dCdP = getdCdP(@GEO_Test, allParams, params_dCdP, space_geo_mp);
d2CdP2 = getd2CdP2(@GEO_Test, allParams, params_dCdP, space_geo_mp);

rng(42);
v = rand(space.ndof, 1);

mat = test_MAT_Magnet(1.4, @(x,y) ones(size(x)));
dbdP = int_D_DP_gradv_v_Br_bot(space, space_geo, mesh, v, dCdP, mat);

%%
tic
db_dP_dP_ana = int_D_DP_DP_gradv_v_Br_bot(space, space_geo, mesh, v, dCdP, d2CdP2, mat);
toc
db_dP_dP_num = zeros(size(db_dP_dP_ana));

%%
nParams = size(dCdP, 3);

Step = 1e-6;
for iParam = 1:nParams
    testParams1 = testParams;
    names = fieldnames(testParams);
    testParams1.(names{iParam}) = testParams1.(names{iParam}) + Step;
    args = namedargs2cell(testParams1);
    srf1 = GEO_Test("preview", false, args{:});
    
    [space1, mesh1, space_geo1, space_geo_mp1] = test_generate_spaces(srf1);
    params_dCdP1 = test_params2struct(testParams1);
    dCdP1 = getdCdP(@GEO_Test, allParams, params_dCdP1, space_geo_mp1);

    dbdP1 = int_D_DP_gradv_v_Br_bot(space1, space_geo1, mesh1, v, dCdP1, mat);
    
    db_dP_dP_num(:, iParam) = (dbdP1-dbdP) / Step;
end

%%
e_rel = 1e-4;
e_abs = 1e-4;

err = abs(double(db_dP_dP_num)-double(db_dP_dP_ana))./(max(abs(double(db_dP_dP_ana)*e_rel), e_abs*ones(size(db_dP_dP_ana))));

indices = find(err>1);
if numel(indices) > 0
    errValsAna = db_dP_dP_ana(indices);
    errValsNum = db_dP_dP_num(indices);
end

maxErrf = max(err, [], 'all')

assert(maxErrf<1, "Error norm must be smaller than one")
