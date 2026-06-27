clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../"))

%% Mechanical 
% Geometry
[srfRotor, regionsRotor, boundariesRotor, paramsRotor] = GEO_SyRMrotor_2(preview=false, BN=4, WOB=1e-3, CW=2.5e-3, BW=3e-3, R1=4e-4, R2=5e-4);
% Discretization
RotorMech = IGA_RegionMechanical([5,5], [2,2], 0.1);
RotorMech.importSurface(srfRotor, regionsRotor, boundariesRotor);
% Materials
RotorMech.resetMaterials();
IronCore = MAT_Mechanical(RotorMech, 1, "PlotColor", [0.7,0.7,0.7], "ElasticityModulus", 210e9, "PoissonRatio", 0.278);
IronCore.setDensity(7800);
Air = MAT_Mechanical(RotorMech, 2, "PlotColor", TUDa_getColor("1a"), "ElasticityModulus", 100e6, "PoissonRatio", 0);
Air.setDensity(1e-9);
% Boundary Conditions
RotorMech.resetBoundaryConditions();
BCperiodicNormal = IGA_BCperiodicNormal(RotorMech, 4, 3);
BCdirichlet = IGA_BCnormal(RotorMech, 1);
% Excitations
IronCore.resetExcitations();
Air.resetExcitations();
n = 15000;
omega = 2*pi*n/60;
EXC_CentrifugalForce(IronCore, 1, omega);
EXC_CentrifugalForce(Air, 2, omega);

%% Solving 
RotorMech.solveStatic();

%% Postprocessing
RotorMech.plotStressVonMises("DisplacementScaling", 20);

