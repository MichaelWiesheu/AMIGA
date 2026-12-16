clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../../"))

%% linear elasticiy example
% rotational forces with rotational boundary conditions 
% and fixed conditions at the inner radius

%% geometry
[srfRotor, regionsRotor, boundariesRotor, paramsRotor, mag] = GEO_IPMrotor_I_1(preview=false);

%% remove air and update connectivity at the inner magnet boundary
srfMech = srfRotor([regionsRotor.Iron, regionsRotor.Magnet1]);
[geometry, boundaries, interfaces] = mp_geo_load(srfMech);
% fix connectivity for magnet -> add two more boundaries instead of common interface
boundaries(21).nsides = 1;
boundaries(21).patches = 9;
boundaries(21).faces = 2;
boundaries(22).nsides = 1;
boundaries(22).patches = 11;
boundaries(22).faces = 1;
interfaces(11) = [];
subdomains = [];
save("srfMech.mat", "geometry", "boundaries", "interfaces", "subdomains");

%%
Rotor = IGA_RegionMechanical([5,5], [3,3], 0.1);
regions.Iron = 1:10;
regions.Magnet = 11;
Rotor.importSurface('srfMech.mat', regions)

%%
Rotor.resetMaterials();
IronCore = MAT_Mechanical(Rotor, 1, "PlotColor", [0.7,0.7,0.7], "ElasticityModulus", 210e9, "PoissonRatio", 0.278, "Density", 7800);
Magnet = MAT_Mechanical(Rotor, 2, "PlotColor", TUDa_getColor("3d"), "ElasticityModulus", 100e9, "PoissonRatio", 0.23, "Density", 7600);

%%
Rotor.resetBoundaryConditions();
BCdirichlet = IGA_BCdirichlet(Rotor, 16);
BCperiodicNormal = IGA_BCrotationMech(Rotor, [17,12], [14,1]);

%%
IronCore.resetExcitations();
Magnet.resetExcitations();

n = 15000;
omega = 2*pi*n/60;
EXC_CentrifugalForce(IronCore, 1, omega);
EXC_CentrifugalForce(Magnet, 2, omega);

%% solving
Rotor.solveStatic();

%% postprocessing 
Rotor.plotScalar("Displacement", 0, "DisplacementScaling", 1e2);
Rotor.plotStressVonMises("cLimits", [0, 200], "DisplacementScaling", 1e2);

