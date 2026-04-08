clear all; close all; clc

restoredefaultpath
addpath(genpath("../../"));

%% 
r1 = 1;
r2 = 2;
srf1(1) = nrbruled(nrbcirc(r1, [0,0], 0, pi), nrbcirc(r2, [0,0], 0, pi));
srf1(2) = nrbruled(nrbcirc(r1, [0,0], pi, 2*pi), nrbcirc(r2, [0,0], pi, 2*pi));

%%
Region1 = IGA_RegionThermal([3,3], [2,2], 0.5);
Region1.importSurface(srf1);
Region1.calculatePlotPoints([10, 10]);

Region1.setEvaluationPoints([1;0])

%%
Region1.resetMaterials();
Air = MAT_Thermal(Region1, [1,2], "Conductivity", 0.1, "HeatCapacity", 1);

%% BC
Region1.resetBoundaryConditions()
fixedTemperature = 300;
gamma = 0.6;
% outside: 300 Kelvin with transmission of gamma
Rob = IGA_Robin(Region1, [1,3], fixedTemperature, 0, gamma);
% inside: normal flux
flux = 120;
Rob2 = IGA_Robin(Region1, [2,4], 0, flux, 0);

%%
Sim = EQS_System();
Sim.addElement(Region1);
Sim.addElement(Rob);
Sim.addElement(Rob2);

Sim.solveStatic(0, rand(Sim.NumberDOF, 1));

%%
Region1.plotScalar("Temperature")

%% Automatic Testing
dTana = 2*flux/gamma;
dTsim = Region1.Solution.EvaluationT - fixedTemperature;

assert(abs(dTsim-dTana) < 1e-10)

