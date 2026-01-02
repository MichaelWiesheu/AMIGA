clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../../"))

%%
MagnetSim = FEM_RegionMagnetic(0.1);
MagnetSim.importFEMM_ans('GEO_HorseshoeMagnet.ans');

%% Material Definition
MagnetSim.resetMaterials();
Air = MAT_Magnetic(MagnetSim, 1, "FEMMname", "Air", "PlotColor", "#009CDA");
Iron = MAT_Magnetic(MagnetSim, [2,3], "FEMMname", "M-27");
Magnet1 = MAT_Magnet(MagnetSim, 4, 0, "Remanence", 1.4);
Magnet2 = MAT_Magnet(MagnetSim, 5, pi, "Remanence", 1.4);
% Magnet2 = MAT_Magnet(MagnetSim, 5, pi, "FEMMname", "Cast Alnico 5 (LNG44)");

%% Boundary Conditions
MagnetSim.resetBoundaryConditions();
FEM_BCdirichlet(MagnetSim, [1,2,3,4]);

%% Geometry plot 
MagnetSim.plotGeometry("EdgeColor", [0.4,0.4,0.4])
% MagnetSim.plotRegionNumbers()
% MagnetSim.plotBoundaryNumbers()

%% System solver
MagnetSim.solveStatic();

%% Postprocessing
MagnetSim.plotMagneticPotentialLines([], "nLevels", 20);

MagnetSim.plotScalar('MagneticVectorPotential');
MagnetSim.plotMagneticFluxDensity("Scaling", 1);
