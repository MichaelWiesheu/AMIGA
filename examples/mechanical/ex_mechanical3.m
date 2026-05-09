clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../"))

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

% Rotor.plotGeometry();

%% Boundary Conditions
Rotor.resetBoundaryConditions();
BCperiodicNormal = IGA_BCperiodicNormal(Rotor, 2, 1, [-1, 0], [0, -1]);
BCnormal= IGA_BCnormal(Rotor, 3);

%% Centrifugal force excitation
IronCore.resetExcitations();
rpm = 1000;
omega = 2*pi/60*rpm;
EXC_CentrifugalForce(IronCore, 1, omega);

%% Evaluation points
% xEval = linspace(R1, R2, 100);
% yEval = zeros(size(xEval));
% Rotor.setEvaluationPoints([xEval; yEval]);

[~, K] = Rotor.StiffnessMatrix();
Kred = Rotor.StiffnessMatrixReduced();

%% Solve
Rotor.solveStatic();

%% Postprocessing
Rotor.plotScalar("StressX")
Rotor.plotScalar("StressVonMises")

%% analytical
r = linspace(R1, R2, 100);
sigt = rho*omega^2*(3+nu)/8*(R1^2 + R2^2 + (R1^2*R2^2)./r.^2 - (1+3*nu)./(3+nu).*r.^2);
sigr = rho*omega^2*(3+nu)/8*(R1^2 + R2^2 - (R1^2*R2^2)./r.^2 - r.^2);

figure
title("Analytical vs numerical values")
hold on
plot(r, sigr, "red");
plot(r, sigt, "blue")

%% numerical
% EvalStresses = IronCore.getStress(Rotor.Solution.EvaluationStrain);
% sigr_num = EvalStresses(1,:);
% sigt_num = EvalStresses(2,:);
% scatter(xEval, sigr_num, "MarkerEdgeColor", "red")
% scatter(xEval, sigt_num, "MarkerEdgeColor", "blue")
% 
% legend(["radial analytic", "tangential analytic", "radial numeric", "tangential numeric"]);
% 
% relErr_r = (sigr_num-sigr)./sigr;
% relErr_t = (sigt_num-sigt)./sigt;
% 
% assert(abs(mean(relErr_r(2:end-1))) < 1e-4); % ignore first and last points
% assert(abs(mean(relErr_t(2:end-1))) < 1e-4); % ignore first and last points