clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../"))

%%
[srfRotor, regionsRotor, boundariesRotor, paramsRotor, mag] = GEO_IPMrotor_I_1(preview=false);

%%
% srfRotor = srfRotor([regionsRotor.Iron, regionsRotor.Magnet1, regionsRotor.Magnet2, regionsRotor.Magnet3, regionsRotor.Magnet4, regionsRotor.Magnet5, regionsRotor.Magnet6]);
srfRotor = srfRotor([regionsRotor.Iron, regionsRotor.Magnet1]);

%%
Rotor = IGA_RegionMechanical([2,2], [2,2], 0.1);
% TBD right now, only hard coded internally working to moveInterfacesToBoundary
regions.Iron = 1:10;
regions.Magnet = 11;
Rotor.importSurface(srfRotor, regions)
% Rotor.moveInterfaceToBoundary(11)
% Rotor.generateMeshes();
% Rotor.generateSpaces();

%%
Rotor.resetMaterials();
IronCore = MAT_Mechanical(Rotor, 1, "PlotColor", [0.7,0.7,0.7], "ElasticityModulus", 210e9, "PoissonRatio", 0.278, "Density", 7800);
Magnet = MAT_Mechanical(Rotor, 2, "PlotColor", TUDa_getColor("3d"), "ElasticityModulus", 100e9, "PoissonRatio", 0.23, "Density", 7600);
% Magnet = MAT_Mechanical(Rotor, 2, "PlotColor", TUDa_getColor("3d"), "ElasticityModulus", 210e9, "PoissonRatio", 0.278);

%%
Rotor.resetBoundaryConditions();
BCdirichlet = IGA_BCdirichlet(Rotor, 16);
BCperiodicNormal = IGA_BCperiodicNormal(Rotor, [17,12], [14,1], [-cosd(30); sind(30)], [0; -1]);

% BCdirichlet = IGA_BCdirichlet(Rotor, [13,27,41,55,69,83]);

%%
IronCore.resetExcitations();
Magnet.resetExcitations();

EXC_CentrifugalForce(IronCore, 1, 15000);
EXC_CentrifugalForce(Magnet, 2, 15000);

%%
Rotor.solveStatic();

%%
Rotor.plotScalar("Displacement", 0, "DisplacementScaling", 1)
% Rotor.plotScalar("Displacement", 0, "FigureName", "Displacement", "ValueName", "Test");

