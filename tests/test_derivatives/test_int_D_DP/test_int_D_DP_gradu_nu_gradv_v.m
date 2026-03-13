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

mat = test_MAT_M27();
rng(42);
u = rand(space.ndof, 1)*1e-2;
v = rand(space.ndof, 1)*1e-2;
K = int_gradu_nu_gradv(space, space, mesh, u, mat)*v;

params_dCdP = test_params2struct(testParams);
dCdP = getdCdP(@GEO_Test, allParams, params_dCdP, space_geo_mp);

%%
dK_dP_ana = int_D_DP_gradu_nu_gradv_v(space, space, space_geo, mesh, u, v, dCdP, mat);
dK_dP_num = zeros(size(dK_dP_ana));

%%
nParams = size(dCdP, 3);

Step = 1e-8;
for iParam = 1:nParams
    testParams1 = testParams;
    testParams1.preview = false;
    names = fieldnames(testParams);
    testParams1.(names{iParam}) = testParams1.(names{iParam}) + Step;
    args = namedargs2cell(testParams1);
    srf1 = GEO_Test(args{:});
    
    [space1, mesh1] = test_generate_spaces(srf1);
    
    K1 = int_gradu_nu_gradv(space1, space1, mesh1, u, mat)*v;
    
    dK_dP_num(:, iParam) = (K1-K) / Step;
end

%%
e_rel = 1e-5;
e_abs = 1e-5;

err = abs(double(dK_dP_num)-double(dK_dP_ana))./(max(abs(double(dK_dP_ana)*e_rel), e_abs*ones(size(dK_dP_ana))));

indices = find(err>1);
if numel(indices) > 0
    errValsAna = dK_dP_ana(indices);
    errValsNum = dK_dP_num(indices);
end

maxErrf = max(err, [], 'all')

assert(maxErrf<1, "Error norm must be smaller than one")
