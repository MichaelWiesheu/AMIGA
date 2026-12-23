clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../../"))

%% Geometry
[srf, regions, boundaries, params] = GEO_HorseshoeMagnet_1(preview=false);

%% Discretization
MagnetSim = IGA_RegionMagnetic([12, 12], [3, 3], 0.1, "PlotResolution", [10, 10]);
MagnetSim.importSurface(srf, regions, boundaries);

%% Materials
MagnetSim.resetMaterials()
Air = MAT_Magnetic(MagnetSim, 1, "FEMMname", "Air", "PlotColor", "#009CDA");
Iron = MAT_Magnetic(MagnetSim, 2, "FEMMname", "M-27 Steel");

Magnet1 = MAT_Magnetic(MagnetSim, 3, "FEMMname", "N55", "MagnetizationDirection", 0, "PlotColor", TUDa_getColor("3d"));
Magnet2 = MAT_Magnetic(MagnetSim, 4, "FEMMname", "N55", "MagnetizationDirection", pi, "PlotColor", TUDa_getColor("3d"));

%% Boundary Conditions
MagnetSim.resetBoundaryConditions()
bd = IGA_BCdirichlet(MagnetSim, 1);

%% Geometry plot 
MagnetSim.plotGeometry();
MagnetSim.plotRegionNumbers("Color", "red");
MagnetSim.plotBoundaryNumbers("Color", "blue");

%% Solving
MagnetSim.solveStatic();

%% Postprocessing
MagnetSim.plotMagneticFluxDensity(0, "cLimits", [0,2]);
MagnetSim.plotMagneticPotentialLines("nLevels", 30)
MagnetSim.plotScalar("MagneticVectorPotential", 0, "EdgeColor", [0.5,0.5,0.5])