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

mat = test_MAT_Magnet(1.5, @(x,y) ones(size(x)));
rng(42);
z = rand(space.ndof, 1);
K = z'*int_gradv_Br_bot(space, mesh, mat);

params_dCdP = test_params2struct(testParams);
dCdP = getdCdP(@GEO_Test, allParams, params_dCdP, space_geo_mp);

%%
dK_dP_ana = int_D_DP_gradv_v_Br_bot(space, space_geo, mesh, z, dCdP, mat);
dK_dP_num = zeros(size(dK_dP_ana));

%%
nParams = size(dCdP, 3);

Step = 1e-6;
for iParam = 1:nParams
    testParams1 = testParams;
    testParams1.preview = false;
    names = fieldnames(testParams);
    testParams1.(names{iParam}) = testParams1.(names{iParam}) + Step;
    args = namedargs2cell(testParams1);
    srf1 = GEO_Test(args{:});
    
    [space1, mesh1] = test_generate_spaces(srf1);
    
    K1 = z'*int_gradv_Br_bot(space1, mesh1, mat);

    dK_dP_num(iParam) = (K1-K) / Step;
end

%%
e_rel = 1e-4;
e_abs = 1e-4;

err = abs(double(dK_dP_num)-double(dK_dP_ana))./(max(abs(double(dK_dP_ana)*e_rel), e_abs*ones(size(dK_dP_ana))));

indices = find(err>1);
if numel(indices) > 0
    errValsAna = dK_dP_ana(indices);
    errValsNum = dK_dP_num(indices);
end

maxErrf = max(err, [], 'all')

assert(maxErrf<1, "Error norm must be smaller than one")
