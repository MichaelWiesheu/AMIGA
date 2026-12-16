clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../../"))

%% Geometry
MagnetSim = FEM_RegionMagnetic(0.1);
MagnetSim.importSurface("GEO_HorseshoeMagnet.ans", "Order", 2);

%% Material Definition
MagnetSim.resetMaterials();
Air = MAT_Magnetic(MagnetSim, 1, "FEMMname", "Air", "PlotColor", "#009CDA");
Iron = MAT_Magnetic(MagnetSim, [2,3], "FEMMname", "M-27 Steel");
Magnet1 = MAT_Magnetic(MagnetSim, 4, "FEMMname", "N55", "MagnetizationDirection", 0, "PlotColor", TUDa_getColor("3d"));
Magnet2 = MAT_Magnetic(MagnetSim, 5, "FEMMname", "N55", "MagnetizationDirection", pi, "PlotColor", TUDa_getColor("3d"));

%% Boundary Conditions
MagnetSim.resetBoundaryConditions();
a = FEM_BCdirichlet(MagnetSim, [1,2,3,4]);

%% Geometry plot 
MagnetSim.plotGeometry("EdgeColor", [0.4,0.4,0.4])
MagnetSim.plotRegionNumbers("Color", "red", "FontSize", 16)
MagnetSim.plotBoundaryNumbers("Color", "blue")

%% System solver
MagnetSim.solveStatic();

%% Postprocessing
MagnetSim.plotMagneticPotentialLines("nLevels", 20);
MagnetSim.plotScalar("MagneticVectorPotential");
MagnetSim.plotMagneticFluxDensity();
