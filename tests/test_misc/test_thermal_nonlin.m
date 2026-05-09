clear all; close all; clc
restoredefaultpath

addpath(genpath("../../"));

%%
srf(1) = nrb4surf([0,0], [1,0], [0,1], [1,1]);

%%
Region = IGA_RegionThermal([20,20], [5,5], 1);
Region.importSurface(srf);

Iron = MAT_Thermal(Region, 1, "FEMMname", "Steel, 1% Chrome");
Iron.FastRHSassembly = false;

IGA_BCdirichlet(Region, 2, "Value", 1000);
IGA_BCdirichlet(Region, 3, "Value", 200);


%%
Region.setEvaluationPoints([0; 1]);
% Region.plotGeometry();
% Region.plotEvaluationPoints("Color", "red");

%%
Region.solveStatic();
B_FEM = Region.Solution.EvaluationT;

%%
% Region.plotTemperature("Unit", "Kelvin");

Teval = Region.Solution.EvaluationT;
Tfemm = 529.6;

assert(abs(Teval-Tfemm)/Tfemm < 0.01);
