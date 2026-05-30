clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../"))

%%
% rotating disc plane stress
% https://www.eng.auburn.edu/~htippur/mech6300-16/rotating%20disk.pdf

%% Geometry
R1 = 25e-3;
R2 = 500e-3;
srf = nrbruled(nrbcirc(R1, [0,0], 0, pi/2), nrbcirc(R2, [0,0] ,0, pi/2));

%% Discretization
Rotor = IGA_RegionMechanical([20, 20], [5,5], 0.1);
Rotor.importSurface(srf);
Rotor.calculatePlotPoints([20,20]);

%% Materials
Rotor.resetMaterials();
nu = 0.29;
E = 2e9;
rho = 8.44e3;
IronCore = MAT_Mechanical(Rotor, 1, "PlotColor", [0.7,0.7,0.7], "ElasticityModulus", E, "PoissonRatio", nu);
IronCore.setDensity(rho);

%% Boundary Conditions
Rotor.resetBoundaryConditions();
BCnormal= IGA_BCnormal(Rotor, 3);
BCperiodicNormal = IGA_BCperiodicNormal(Rotor, 2, 1);

%% Centrifugal force excitation
IronCore.resetExcitations();
rpm = 1000;
omega = 2*pi/60*rpm;
EXC_CentrifugalForce(IronCore, 1, omega);

%% Evaluation points
xEval = linspace(R1, R2, 100);
yEval = zeros(size(xEval));
Rotor.setEvaluationPoints([xEval; yEval]);

%% Solve
Rotor.solveStatic();

%% Postprocessing
Rotor.plotScalar("StressX")
Rotor.plotScalar("Displacement")

%% analytical
r = linspace(R1, R2, 100);
sigt = rho*omega^2*(3+nu)/8*(R1^2 + R2^2 + (R1^2*R2^2)./r.^2 - (1+3*nu)./(3+nu).*r.^2);
sigr = rho*omega^2*(3+nu)/8*(R1^2 + R2^2 - (R1^2*R2^2)./r.^2 - r.^2);

figure
title("Analytical vs numerical values")
hold on
plot(r, sigr, "red");
plot(r, sigt, "blue")

%% automatic testing displacement
u_r = @(r) (3+nu)/8 *(rho*omega^2*r)/E .*((1-nu).*(R1^2+R2^2) + (1+nu)*(R1^2*R2^2./r.^2) - r.^2*(1+nu)*(1-nu)/(3+nu));
u_ana = @(x,y) cat(1, ...
            reshape(cos(atan2(y,x)).*u_r( sqrt(x.^2+y.^2)), [1, size(x)]), ...
            reshape(sin(atan2(y,x)).*u_r( sqrt(x.^2+y.^2)), [1, size(x)]));

err= int_L2(IronCore.Space, IronCore.Mesh, Rotor.Solution.Displacement, u_ana);
assert(abs(err) < 1e-3);

%% automatic testing stresses
EvalStresses = IronCore.getStress(Rotor.Solution.EvaluationStrain);
sigr_num = EvalStresses(1,:);
sigt_num = EvalStresses(2,:);
scatter(xEval, sigr_num, "MarkerEdgeColor", "red")
scatter(xEval, sigt_num, "MarkerEdgeColor", "blue")

legend(["radial analytic", "tangential analytic", "radial numeric", "tangential numeric"]);

relErr_r = (sigr_num-sigr)./sigr;
relErr_t = (sigt_num-sigt)./sigt;

assert(abs(mean(relErr_r(2:end-1))) < 1e-4); % ignore first and last points
assert(abs(mean(relErr_t(2:end-1))) < 1e-4); % ignore first and last points