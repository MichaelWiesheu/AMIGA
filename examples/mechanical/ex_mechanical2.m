clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../"))

%%
[srfRotor, regionsRotor, boundariesRotor, paramsRotor] = GEO_SyRMrotor_2(preview=false, BN=4, WOB=1e-3);

%%
Rotor = IGA_RegionMechanical([2,2], [2,2], 0.1);
Rotor.importSurface(srfRotor, regionsRotor, boundariesRotor);

%%
Rotor.resetMaterials();
IronCore = MAT_Mechanical(Rotor, 1, "PlotColor", [0.7,0.7,0.7], "ElasticityModulus", 210e9, "PoissonRatio", 0.278);
IronCore.setDensity(7800);
Air = MAT_Mechanical(Rotor, 2, "PlotColor", TUDa_getColor("1a"), "ElasticityModulus", 100e6, "PoissonRatio", 0);
% Magnet = MAT_Mechanical(Rotor, 2, "PlotColor", TUDa_getColor("3d"), "ElasticityModulus", 210e9, "PoissonRatio", 0.278);
Air.setDensity(1e-9);

%%
Rotor.resetBoundaryConditions();
BCdirichlet = IGA_BCdirichlet(Rotor, 1);
BCperiodicNormal = IGA_BCperiodicNormal(Rotor, 4, 3, [-1, 0], [0, -1]);
% BCdirichlet = IGA_BCnormal(Rotor, 1);

%%
IronCore.resetExcitations();
Air.resetExcitations();

EXC_CentrifugalForce(IronCore, 1, 1500);
EXC_CentrifugalForce(Air, 2, 1500);

%%
Rotor.solveStatic();

%%
% Rotor.plotScalar("Displacement", 0, "DisplacementScaling", 50, "FlattenPlot", true)
% Rotor.plotBoundary(0, "FigureName", "Displacement", "DisplacementScaling", 50);

%%
Rotor.plotVonMisesStress("DisplacementScaling", 40)

%%
% Rotor.plotScalar("StressVonMises", 0, "DisplacementScaling", 40, "FlattenPlot", true);
% Rotor.plotBoundary(0, "FigureName", "StressVonMises", "DisplacementScaling", 40);
% clim([0, 4e8])
% 
% axis equal
% axis off
% exportgraphics(gcf, "Mechanics.pdf", "ContentType", "vector");
% exportgraphics(gcf, "Mechanics150.png", "ContentType", "image", "Resolution", 150);
% exportgraphics(gcf, "Mechanics300.png", "ContentType", "image", "Resolution", 300);
% exportgraphics(gcf, "Mechanics600.png", "ContentType", "image", "Resolution", 600);