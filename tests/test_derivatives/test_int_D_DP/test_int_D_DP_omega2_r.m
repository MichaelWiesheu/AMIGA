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

[space, mesh, space_geo, space_geo_mp] = test_generate_spaces_vec(srf);

omega = 10;
rho = 7600;
% m_r_omega2 = @(x,y) rho*omega^2 .* cat(1, reshape (cos(atan2(y,x)).* sqrt(x.^2 + y.^2), [1, size(x)]), reshape (sin(atan2(y,x)).* sqrt(x.^2 + y.^2), [1, size(x)]));
m_r_omega2 = @(x, y) rho*omega^2 .* cat(1, reshape (x, [1, size(x)]), reshape (y, [1, size(x)]));

f = int_f_v(space, mesh, m_r_omega2);

params_dCdP = test_params2struct(testParams);
dCdP = getdCdP(@GEO_Test, allParams, params_dCdP, space_geo_mp);

%%
dA_dP_ana = int_D_DP_omega2_r(space, space_geo, mesh, omega, rho, dCdP);
dA_dP_num = zeros(size(dA_dP_ana));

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
    
    [space1, mesh1] = test_generate_spaces_vec(srf1);
    
    f1 = int_f_v(space1, mesh1, m_r_omega2);
    
    dA_dP_num(:, iParam) = (f1-f) / Step;
end

%%
e_rel = 1e-5;
e_abs = 1e-3;
dA_dP_ana = full(dA_dP_ana);

err = abs(double(dA_dP_num)-double(dA_dP_ana))./(max(abs(double(dA_dP_ana)*e_rel), e_abs*ones(size(dA_dP_ana))));

indices = find(err>1);
if numel(indices) > 0
    errValsAna = dA_dP_ana(indices);
    errValsNum = dA_dP_num(indices);
end

maxErrf = max(err, [], 'all')

assert(maxErrf<1, "Error norm must be smaller than one")
