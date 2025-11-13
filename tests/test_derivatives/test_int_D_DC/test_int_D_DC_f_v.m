clear all; close all; clc;
restoredefaultpath

warning('off', 'nrbderiv:SecondDerivative');
warning('off', 'geopdes:nrbmultipatch');

addpath(genpath("../../../"));

%%
srf = GEO_Test(preview=false);

[space, mesh, space_geo, space_geo_mp] = test_generate_spaces(srf);
ControlPoints = test_modify_surface(srf, space_geo_mp, space_geo.ndof);

f = int_f_v(space, mesh);

%%
df_dC_ana = int_D_DC_f_v(space, space_geo, mesh);
df_dC_num = sptensor(size(df_dC_ana));
%%

progressbar('Init: ')

Step = 1e-8;
for iIndex = 1:space_geo.ndof
    for Dim = 1:2
        [~, srf1] = test_modify_surface(srf, space_geo_mp, space_geo.ndof, "Numbers", iIndex, "Dimensions", Dim, "Change", Step);

        [space1, mesh1] = test_generate_spaces(srf1);

        f1 = int_f_v(space1, mesh1);

        df_dC_num(:, iIndex, Dim) = sptensor(f1-f)/Step;
    end
    progressbar(iIndex/space_geo.ndof)
end
progressbar('done')


%% Testing analytical vs numerical
df_dC_num = double(df_dC_num(:,:,:));
db_dC_ana = double(df_dC_ana(:,:,:));

e_rel = 1e-6;
e_abs = 1e-8;

errf = abs(df_dC_num-db_dC_ana)./(max(abs(db_dC_ana*e_rel), e_abs*ones(size(db_dC_ana))));

maxErrf = max(errf, [], 'all')

indicesA = find(errf>1);
valuesAana = db_dC_ana(indicesA);
valuesAnum = df_dC_num(indicesA);

assert(maxErrf<1, "Error norm must be smaller than one")


