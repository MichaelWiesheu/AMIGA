clc; clear all; close all;
restoredefaultpath;

addpath(genpath("../../../"));

%%
[srf, ~, ~, params] = GEO_Test(preview=false);

%%
Rotor = IGA_RegionMechanical_OPT([5,5], [3,3], 1e-3);
Rotor.importSurface(srf);
Rotor.calculatePlotPoints([25,25]);

%%
Rotor.resetMaterials();
nu = 0.29;
E = 1e9;
rho = 8.44e3;
IronCore = MAT_Mechanical_OPT(Rotor, [1,2,3], "PlotColor", [0.7,0.7,0.7], "ElasticityModulus", E, "PoissonRatio", nu);
IronCore.setDensity(rho);

%%
Rotor.resetBoundaryConditions();
BCdirichlet = IGA_BCdirichlet(Rotor, [1,2,3,6]);

%%
IronCore.resetExcitations();
rpm = 200;
omega = 2*pi/60*rpm;
MyExc = EXC_CentrifugalForce_OPT(IronCore, [2,3], omega);

%%
Rotor.solveStatic();

%%
Rotor.resetOptimizationParameters();
Rotor.addOptimizationControlPointOffset("R5", 19, "r", 0, 0, 0.1);
Rotor.addOptimizationParameter("a", 1, 0.8, 1.2);
Rotor.addOptimizationParameter("b", 1, 0.8, 1.2);
Rotor.addOptimizationParameter("r", 3, 2.8, 3.2);

Rotor.resetOptimizationResponses();
Rotor.addOptimizationResponseStressNorm(10e6, 10);
Rotor.addOptimizationResponse("Mass");

Rotor.setGeometryFunction(@GEO_Test, params)
%%
Rotor.resetOptimizationObjectives();
Rotor.addOptimizationObjective("StressNorm", 1);

%%
x0 = vertcat(Rotor.OptimizationParameters.Init);
steps = (Rotor.UpperBounds - Rotor.LowerBounds)*1e-8;

%% test dedx
Rotor.optimizationUpdate(x0);
y0 = Rotor.solveStatic();
% y0 = rand(size(Rotor.Solution.Displacement))*1e-2;
[Knonlin, Klin] = Rotor.StiffnessMatrix(0, y0);
[Fnonlin, Flin] = Rotor.ForceVector(0, y0);
e0 = (Knonlin + Klin)*y0 + Fnonlin + Flin;

dedx_ana = Rotor.partial_e_partial_x(0, x0, y0);
dCdP = Rotor.dCdP;
dedx_2 = - int_D_DP_ev_C_eu_u(IronCore.Space, IronCore.Space, IronCore.SpaceGeo, IronCore.Mesh, IronCore.getC(), y0, dCdP) + ...
           int_D_DP_omega2_r(IronCore.Space, IronCore.SpaceGeo, IronCore.Mesh, MyExc.Omega, IronCore.getDensity(), dCdP);
dedx_2 = full(dedx_2*1e-3);

dedx_num = zeros(size(dedx_ana));

for iParam = 1:numel(x0)
    Step = steps(iParam);
    x1 = x0;
    x1(iParam) = x1(iParam) + Step;
    Rotor.optimizationUpdate(x1);

    [Knonlin1, Klin1] = Rotor.StiffnessMatrix(0, y0);
    [Fnonlin1, Flin1] = Rotor.ForceVector(0, y0);
    e1 = (Knonlin1 + Klin1)*y0 + Fnonlin1 + Flin1;
    dedx_num(:, iParam) = (e1-e0)/Step;
end

%%
e_rel = 1e-2;
e_abs = 1e-2;

err_responses = abs(dedx_num-dedx_ana)./(max(abs(dedx_ana*e_rel), e_abs*ones(size(dedx_ana))));

maxErr = max(err_responses, [], 'all')

indicesFail = find(err_responses>1);
valuesAana = dedx_ana(indicesFail);
valuesAnum = dedx_num(indicesFail);

assert(maxErr<1, "Error norm must be smaller than 1")


%% test drdx
Rotor.optimizationUpdate(x0);
% rng(42);
% y0 = rand(size(Rotor.Solution.Displacement));
r0 = Rotor.responses(0, x0, y0);

drdx_ana = Rotor.partial_r_partial_x(0, x0, y0);
drdx_num = zeros(size(drdx_ana));

for iParam = 1:numel(x0)
    Step = steps(iParam);
    x1 = x0;
    x1(iParam) = x1(iParam) + Step;
    Rotor.optimizationUpdate(x1);

    r1 = Rotor.responses(0, x1, y0);
    drdx_num(:, iParam) = (r1-r0)/Step;
end
%%
e_rel = 1e-5;
e_abs = 1e-5;

err_responses = abs(drdx_num-drdx_ana)./(max(abs(drdx_ana*e_rel), e_abs*ones(size(drdx_ana))));

maxErr = max(err_responses, [], 'all')

indicesFail = find(err_responses>1);
valuesAana = drdx_ana(indicesFail);
valuesAnum = drdx_num(indicesFail);

assert(maxErr<1, "Error norm must be smaller than 1")


%% test drdy
Rotor.optimizationUpdate(x0);
% rng(42);
% y0 = rand(size(Rotor.Solution.Displacement))*1e-2;
r0 = Rotor.responses(0, x0, y0);

drdy_ana = full(Rotor.partial_r_partial_y(0, x0, y0));
drdy_num = zeros(size(drdy_ana));

for iDof = 1:numel(y0)
    Step = 1e-8;
    y1 = y0;
    y1(iDof) = y1(iDof) + Step;

    r1 = Rotor.responses(0, x0, y1);
    drdy_num(:, iDof) = (r1-r0)/Step;
end
%%
e_rel = 1e-4;
e_abs = 1e-4;

err_responses = abs(drdy_num-drdy_ana)./(max(abs(drdy_ana*e_rel), e_abs*ones(size(drdy_ana))));

maxErr = max(err_responses, [], 'all')

indicesFail = find(err_responses>1);
valuesAana = drdy_ana(indicesFail);
valuesAnum = drdy_num(indicesFail);

assert(maxErr<1, "Error norm must be smaller than 1")

%%
[r0, gradrAna] = Rotor.response_function(x0);

gradrAna = full(gradrAna);

%%
steps = (Rotor.UpperBounds - Rotor.LowerBounds)*1e-8;
gradrNum = zeros(size(gradrAna));

for iParam = 1:numel(x0)
    Step = steps(iParam);
    x1 = x0;
    x1(iParam) = x1(iParam) + Step;

    r1 = Rotor.response_function(x1);
    gradrNum(:, iParam) = (r1-r0)/Step;
    iParam
end
%%
e_rel = 1e-5;
e_abs = 1e-5;

err_responses = abs(gradrNum-gradrAna)./(max(abs(gradrAna*e_rel), e_abs*ones(size(gradrAna))));

maxErr = max(err_responses, [], 'all')

indicesFail = find(err_responses>1);
valuesAana = gradrAna(indicesFail);
valuesAnum = gradrNum(indicesFail);

assert(maxErr<1, "Error norm must be smaller than 1")


%% manual testing of derivatives
% dedx = Rotor.partial_e_partial_x(0, x0, y0);
% drdy = Rotor.partial_r_partial_y(0, x0, y0);
% drdx = Rotor.partial_r_partial_x(0, x0, y0);
% 
% dedxBC = dedx(Rotor.K, :) + Rotor.G'*(dedx(Rotor.R, :));
% drdyBC = drdy(:, Rotor.K) + drdy(:, Rotor.R)*Rotor.G;
% 
% dedy = Rotor.StiffnessMatrixShrink(0, y0(Rotor.K));
% 
% gradrAna1 = drdx - drdyBC*((dedy)\dedxBC);

