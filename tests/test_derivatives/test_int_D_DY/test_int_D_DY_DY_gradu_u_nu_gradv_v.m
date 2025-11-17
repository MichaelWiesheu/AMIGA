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

dCdP = getdCdP(@GEO_Test, allParams, testParams, space_geo_mp);

rng(42);
u = rand(space.ndof, 1)*1e-2;
v = rand(space.ndof, 1)*1e-2;
K = v'*int_d_du_gradu_u_nu_gradv(space, space, mesh, u, mat);
% K = v'*int_del_delu_gradu_u_nu_gradv(space, space, mesh, u, mat) + ...
%     v'*int_gradu_nu_gradv(space, space, mesh, u, mat);


%% TEST D/DY
dK_dY_ana = full(int_D_DY_DY_gradu_u_nu_gradv_v(space, space, mesh, u, v, mat));
dK_dY_num = zeros(size(dK_dY_ana));

Step = 1e-8;
for iDof = 1:space.ndof
    u1 = u;
    u1(iDof) = u1(iDof) + Step;
    
    K1 = v'*int_d_du_gradu_u_nu_gradv(space, space, mesh, u1, mat);
    % K1 = v'*int_del_delu_gradu_u_nu_gradv(space, space, mesh, u1, mat)+ ...
    %      v'*int_gradu_nu_gradv(space, space, mesh, u1, mat);
    
    
    dK_dY_num(iDof, :) = (K1-K) / Step;
end

%%
e_rel = 1e-3;
e_abs = 1e-3;

err = abs(double(dK_dY_num)-double(dK_dY_ana))./(max(abs(double(dK_dY_ana)*e_rel), e_abs*ones(size(dK_dY_ana))));

indices = find(err>1);
if numel(indices) > 0
    errValsAna = dK_dY_ana(indices);
    errValsNum = dK_dY_num(indices);
end

maxErrf = max(err, [], 'all')

assert(maxErrf<1, "Error norm must be smaller than one")
