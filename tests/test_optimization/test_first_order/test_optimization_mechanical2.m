clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../../"))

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
IronCore = MAT_Mechanical_OPT(Rotor, [1,2], "PlotColor", [0.7,0.7,0.7], "ElasticityModulus", E, "PoissonRatio", nu);
IronCore.setDensity(rho);
IronCore2 = MAT_Mechanical_OPT(Rotor, 3, "PlotColor", [0.7,0.4,0.7], "ElasticityModulus", E, "PoissonRatio", nu);
IronCore2.setDensity(rho);

%%
Rotor.resetBoundaryConditions();
BCdirichlet = IGA_BCdirichlet(Rotor, [1,2,3,6]);

%%
IronCore.resetExcitations();
rpm = 200;
omega = 2*pi/60*rpm;
MyExc = EXC_CentrifugalForce_OPT(IronCore, [1,2], omega);
MyExc2 = EXC_CentrifugalForce_OPT(IronCore2, 3, omega);

%%
Rotor.solveStatic();

%%
Rotor.resetOptimizationParameters();
Rotor.addOptimizationParameter("a", 1, 0.8, 5);
Rotor.addOptimizationParameter("b", 1, 0.8, 2);
Rotor.addOptimizationParameter("r", 3, 2.8, 10);

Rotor.addOptimizationControlPointOffset("R5", 19, "r", 0, 0, 0.1);

Rotor.resetOptimizationResponses();
Rotor.addOptimizationResponseStressNorm(20e6, 100);
Rotor.addOptimizationResponse("Mass");

Rotor.setGeometryFunction(@GEO_Test, params)
%%
Rotor.resetOptimizationObjectives();
Rotor.resetOptimizationConstraints();
Rotor.addOptimizationConstraint("StressNorm", "<", 0.8);
Rotor.addOptimizationObjective("Mass", -1);

%%
x0 = vertcat(Rotor.OptimizationParameters.Init);
y0 = Rotor.solveStatic();

%%

xopt = Rotor.optimize(x0);

%%
[errAbs, errRel, r0, gradrAna, gradrNum] = Rotor.checkResponses(x0);

e_rel = 1e-3;
e_abs = 1e-3;

err_gradient = abs(gradrNum-gradrAna)./(max(abs(gradrAna*e_rel), e_abs*ones(size(gradrAna))));

maxErr = max(err_gradient, [], 'all')

indicesFail = find(err_gradient>1);

assert(maxErr<1, "Error norm must be smaller than 1")