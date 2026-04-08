clear all; close all; clc

restoredefaultpath
addpath(genpath("../../"));

%% 
r1 = 1;
r2 = 2;
srf1(1) = nrbruled(nrbcirc(r1, [0,0], 0, pi), nrbcirc(r2, [0,0], 0, pi));
srf1(2) = nrbruled(nrbcirc(r1, [0,0], pi, 2*pi), nrbcirc(r2, [0,0], pi, 2*pi));

%%
Region = IGA_RegionThermal([3,3], [2,2], 0.5);
regions.Air = [1,2];
boundaries.inside.patches = [1,2]; 
boundaries.inside.sides = [3,3]; 
boundaries.outside.patches = [1,2]; 
boundaries.outside.sides = [4,4]; 

Region.importSurface(srf1, regions, boundaries);
Region.calculatePlotPoints([10, 10]);

Region.setEvaluationPoints([1; 0])

%%
Region.resetMaterials();
Air = MAT_Thermal(Region, 1, "Conductivity", 0.1, "HeatCapacity", 1);

%% BC
Region.resetBoundaryConditions()
fixedTemperature = 300;
gamma = 0.5;
% inside: cooling with fixed Temperature and convection coefficient gamma
Rob = IGA_Robin(Region, 1, "ReferenceValue", fixedTemperature, "ConvectionCoefficient", gamma);
% outside: incoming flux
flux = 10;
Rob2 = IGA_Robin(Region, 2, "Flux", flux);

%%
Sim = EQS_System();
Sim.addElement(Region);
Sim.addElement(Rob);
Sim.addElement(Rob2);

Sim.solveStatic(0, rand(Sim.NumberDOF, 1));

%%
Region.plotScalar("Temperature")

%% Automatic Testing
dTana = 2*flux/gamma;
dTsim = Region.Solution.EvaluationT - fixedTemperature;

assert(abs(dTsim-dTana) < 1e-10)

