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

mat = test_MAT_M27();
rng(42);
u = rand(space.ndof, 1)*1e-2;
K = int_gradu_u_nu_gradv(space, space, mesh, u, mat);

%%
dK_dY_ana1 = int_del_delu_gradu_u_nu_gradv(space, space, mesh, u, mat) + int_gradu_nu_gradv(space, space, mesh, u, mat);
dK_dY_ana2 = int_d_du_gradu_u_nu_gradv(space, space, mesh, u, mat);

%%
e_rel = 1e-10;
e_abs = 1e-10;

err = abs(double(dK_dY_ana2)-double(dK_dY_ana1))./(max(abs(double(dK_dY_ana1)*e_rel), e_abs*ones(size(dK_dY_ana1))));

indices = find(err>1);
if numel(indices) > 0
    errValsAna = dK_dY_ana1(indices);
    errValsNum = dK_dY_ana2(indices);
end

maxErrf = max(err, [], 'all')

assert(maxErrf<1, "Error norm must be smaller than one")
