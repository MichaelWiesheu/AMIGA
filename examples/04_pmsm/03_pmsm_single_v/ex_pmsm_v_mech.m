clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../../"))

%% linear elasticiy example
% rotational forces with rotational boundary conditions 
% and normal constrainted conditions at the inner radius

%% geometry
[srfRotor, regionsRotor, boundariesRotor, paramsRotor, mag] = GEO_IPMrotor_V_1("preview", false, "DSLIT5", 2e-3, "DSLIT6", 4e-3, "RF", 7e-4);

%%
srfMech = srfRotor([regionsRotor.Iron, regionsRotor.Magnet1down, regionsRotor.Magnet1up]);
[geometry, boundaries, interfaces] = mp_geo_load(srfMech);
% fix connectivity for magnet -> add two more boundaries instead of common interface
% upper magnet
boundaries(43).nsides = 1;
boundaries(43).patches = 17;
boundaries(43).faces = 4;
boundaries(44).nsides = 1;
boundaries(44).patches = 26;
boundaries(44).faces = 4;
% lower magnet
boundaries(45).nsides = 1;
boundaries(45).patches = 7;
boundaries(45).faces = 4;
boundaries(46).nsides = 1;
boundaries(46).patches = 23;
boundaries(46).faces = 4;

interfaces([11, 25]) = [];
subdomains = [];
save("srfMech.mat", "geometry", "boundaries", "interfaces", "subdomains");

%%
RotorMech = IGA_RegionMechanical([5,5], [3,3], 0.1);
regions.Iron = 1:20;
regions.Magnet = 21:26;
RotorMech.importSurface('srfMech.mat', regions)

%%
RotorMech.resetMaterials();
IronCore = MAT_Mechanical(RotorMech, 1, "PlotColor", [0.7,0.7,0.7], "ElasticityModulus", 210e9, "PoissonRatio", 0.278, "Density", 7800);
Magnet = MAT_Mechanical(RotorMech, 2, "PlotColor", TUDa_getColor("3d"), "ElasticityModulus", 100e9, "PoissonRatio", 0.23, "Density", 7600);

%%
RotorMech.resetBoundaryConditions();
BCnormal = IGA_BCnormal(RotorMech, [12,15,27,30]);
BCperiodicNormal = IGA_BCrotationMech(RotorMech, [26,24], [11,9]);

%%
IronCore.resetExcitations();
Magnet.resetExcitations();
n = 15000;
omega = 2*pi*n/60;
EXC_CentrifugalForce(IronCore, 1, omega);
EXC_CentrifugalForce(Magnet, 2, omega);

%% solving
RotorMech.solveStatic("NewtonTolerance", 1e-6);

%% postprocessing
RotorMech.plotGeometry("DisplacementScaling", 100);
RotorMech.plotStressVonMises("DisplacementScaling", 100);

