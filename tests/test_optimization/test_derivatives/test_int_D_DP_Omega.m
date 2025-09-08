clear all; close all; clc;
restoredefaultpath

warning('off', 'nrbderiv:SecondDerivative');
warning('off', 'geopdes:nrbmultipatch');

addpath(genpath("../../../"));

%%
[srf, regions, boundaries, params] = GEO_Test(preview=false);

Region = IGA_RegionMagnetic_OPT([4,4], [2,2], 0.5);
Region.importSurface(srf, regions, boundaries);
% Materials
Region.resetMaterials();
Magnet = MAT_Magnet_OPT(Region, 1, pi/2);
Iron = MAT_M27(Region, 2);
Air = MAT_Air(Region, 3);
% Boundary Conditions
IGA_BCdirichlet(Region, 1);
%%
Region.plotGeometry();
Region.plotControlPoints();

%%
Region.solveStatic();
%%
Region.plotMagneticFluxDensity();

%%
Region.resetOptimizationResponses();
Region.resetOptimizationParameters();

Region.addOptimizationResponse("Cost");
Region.addOptimizationResponse("Area");
Region.addOptimizationResponse("Volume");

Region.addOptimizationParameter("a", 1, 0.8, 1.2);
Region.addOptimizationParameter("b", 1, 0.8, 1.2);
Region.addOptimizationParameter("r", 3, 2.8, 3.2);
% Region.addOptimizationParameter("phi", 0.78, 0.6, 0.8);
Region.addOptimizationControlPointOffset("CP1", 2, "y", 0, -0.1, 0.1);
Region.addOptimizationControlPointOffset("CP2", 15, "r", 0, -0.1, 0.1);
Region.addOptimizationControlPointOffset("CP3", 18, "x", 0, -0.1, 0.1);
Region.addOptimizationControlPointOffset("CP4", 10, "y", 0.1, -0.1, 0.2);
Region.addOptimizationControlPointOffset("CP5", [8,19], "r", 0.1, -0.1, 0.1);

Region.addOptimizationObjective("Area");
Region.addOptimizationObjective("Cost");
Region.addOptimizationObjective("Volume");

Region.setGeometryFunction(@GEO_Test);

%%
x0 = vertcat(Region.OptimizationParameters.Init);
x0(1) = 2;

Region.optimizationUpdate(x0);
A_magnet0 = int_Omega(Magnet.Mesh);
A_air0 = int_Omega(Air.Mesh);
A_iron0 = int_Omega(Iron.Mesh);

%%
dA1dP_Magnet_ana = int_D_DP_Omega(Magnet.SpaceGeo, Magnet.Mesh, Region.dCdP(Magnet.SpaceGeo.gnum,:,:));
dA1dP_Magnet_num = zeros(size(dA1dP_Magnet_ana));
dA1dP_Iron_ana = int_D_DP_Omega(Iron.SpaceGeo, Iron.Mesh, Region.dCdP(Iron.SpaceGeo.gnum,:,:));
dA1dP_Iron_num = zeros(size(dA1dP_Iron_ana));
dA1dP_Air_ana = int_D_DP_Omega(Air.SpaceGeo, Air.Mesh, Region.dCdP(Air.SpaceGeo.gnum,:,:));
dA1dP_Air_num = zeros(size(dA1dP_Air_ana));

Step = 1e-6;
for iParam = 1:numel(x0)
    x1 = x0;
    x1(iParam) = x1(iParam) + Step;
    Region.optimizationUpdate(x1);
    A_magnet1 = int_Omega(Magnet.Mesh);
    A_iron1 = int_Omega(Iron.Mesh);
    A_air1 = int_Omega(Air.Mesh);
    dA1dP_Magnet_num(iParam) = (A_magnet1 - A_magnet0)/Step;
    dA1dP_Air_num(iParam) = (A_air1 - A_air0)/Step;
    dA1dP_Iron_num(iParam) = (A_iron1 - A_iron0)/Step;
end
%%
e_rel = 1e-5;
e_abs = 1e-5;
err_magnet = abs(dA1dP_Magnet_num-dA1dP_Magnet_ana)./(max(abs(dA1dP_Magnet_ana*e_rel), e_abs*ones(size(dA1dP_Magnet_ana))));
err_air = abs(dA1dP_Air_num-dA1dP_Air_ana)./(max(abs(dA1dP_Air_ana*e_rel), e_abs*ones(size(dA1dP_Air_ana))));
err_iron = abs(dA1dP_Iron_num-dA1dP_Iron_ana)./(max(abs(dA1dP_Iron_ana*e_rel), e_abs*ones(size(dA1dP_Iron_ana))));

err_magnet_max = max(err_magnet, [], 'all');
err_air_max = max(err_air, [], 'all');
err_iron_max = max(err_iron, [], 'all');

assert(err_magnet_max <1, "Error norm must be smaller than one")
assert(err_air_max <1, "Error norm must be smaller than one")
assert(err_iron_max <1, "Error norm must be smaller than one")

%% Check cost/area/volume for whole region

[f0, gradf_ana] = Region.response_function(x0, 0);

gradf_num = zeros(size(gradf_ana));

Step = 1e-4;
for iParam = 1:numel(x0)
    x1 = x0;
    x1(iParam) = x1(iParam) + Step;
    Region.optimizationUpdate(x1);
    f1 = Region.response_function(x1, 0);
    gradf_num(:, iParam) = (f1-f0)/Step;
end
%%
e_rel = 1e-4;
e_abs = 1e-4;
err_responses = abs(gradf_num-gradf_ana)./(max(abs(gradf_ana*e_rel), e_abs*ones(size(gradf_ana))));

err_responses_max = max(err_responses, [], 'all');

assert(err_responses_max <1, "Error norm must be smaller than one")