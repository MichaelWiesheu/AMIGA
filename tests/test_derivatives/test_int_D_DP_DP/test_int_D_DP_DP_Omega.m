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

dAdP = int_D_DP_Omega(space_geo, mesh, dCdP);

%%
dA_dP_dP_ana = int_D_DP_DP_Omega(space_geo, mesh, dCdP, d2CdP2);
dA_dP_dP_num = zeros(size(dA_dP_dP_ana));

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

    dAdP1 = int_D_DP_Omega(space_geo1, mesh1, dCdP1); 
    
    dA_dP_dP_num(:, iParam) = (dAdP1-dAdP) / Step;
end

%%
e_rel = 1e-5;
e_abs = 1e-5;

err = abs(double(dA_dP_dP_num)-double(dA_dP_dP_ana))./(max(abs(double(dA_dP_dP_ana)*e_rel), e_abs*ones(size(dA_dP_dP_ana))));

indices = find(err>1);
if numel(indices) > 0
    errValsAna = dA_dP_dP_ana(indices);
    errValsNum = dA_dP_dP_num(indices);
end

maxErrf = max(err, [], 'all')

assert(maxErrf<1, "Error norm must be smaller than one")
