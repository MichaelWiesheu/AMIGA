clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../../"))

%% Geometry
[srf, regions, boundaries, params] = GEO_HorseshoeMagnet_1(preview=true);

%% Discretization
MagnetSim = IGA_RegionMagnetic([12, 12], [3, 3], 0.1);
MagnetSim.importSurface(srf, regions, boundaries);
MagnetSim.calculatePlotPoints([10, 10]);

%%
MagnetSim.plotGeometry();
MagnetSim.plotRegionNumbers("Color", "red");
MagnetSim.plotBoundaryNumbers("Color", "blue");
 
%% Materials
MagnetSim.resetMaterials()
Air = MAT_Magnetic(MagnetSim, 1, "FEMMname", "Air", "PlotColor", "#009CDA");
Iron = MAT_Magnetic(MagnetSim, 2, "FEMMname", "M-27");
Iron.setLinear(true);
Iron.setRelativePermeability(1000);

Magnet1 = MAT_Magnetic(MagnetSim, 3, "MagnetizationDirection", 0, "Remanence", 1.4, "RelativePermeability", 1.05, "PlotColor", TUDa_getColor("3d"));
Magnet2 = MAT_Magnetic(MagnetSim, 4, "MagnetizationDirection", pi, "Remanence", 1.4, "RelativePermeability", 1.05, "PlotColor", TUDa_getColor("3d"));

%% Boundary Conditions
MagnetSim.resetBoundaryConditions()
bd = IGA_BCdirichlet(MagnetSim, 1);

%%
MagnetSim.plotGeometry();

%% Solving
MagnetSim.solveStatic();

%% Postprocessing
MagnetSim.plotMagneticFluxDensity(0, "cLimits", [0,2]);
MagnetSim.plotMagneticPotentialLines("nLevels", 30)
%%
MagnetSim.plotScalar("MagneticVectorPotential", 0, "EdgeColor", [0.5,0.5,0.5])