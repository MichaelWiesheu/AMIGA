clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../../"));

%% Geometry
[srf, regions, boundaries, params] = GEO_HorseshoeMagnet_2(preview=false, HeightAirGap=5e-3, Type="Magnet");

%% Discretization
MagnetSimulation = IGA_RegionMagnetic([8, 8], [2, 2], "PlotResolution", [10, 10]);
MagnetSimulation.importSurface(srf, regions, boundaries);

%% Materials
MagnetSimulation.resetMaterials()
Iron = MAT_Magnetic(MagnetSimulation, 1, "RelativePermeability", 2000);
Air = MAT_Air(MagnetSimulation, 2);
Magnet = MAT_Magnetic(MagnetSimulation, 3, "RelativePermeability", 1, "Remanence", 1.4, "MagnetizationDirection", 0, "PlotColor", TUDa_getColor("3d"));

%% Boundary Conditions
MagnetSimulation.resetBoundaryConditions()
bd = IGA_BCdirichlet(MagnetSimulation, 1);

%%
MagnetSimulation.plotGeometry(); 

%% Solving
MagnetSimulation.solveStatic();

%% Postprocessing
MagnetSimulation.plotMagneticFluxDensity();
MagnetSimulation.plotMagneticPotentialLines("nLevels", 20)
MagnetSimulation.plotScalar("MagneticVectorPotential", "EdgeColor", "black");

%% Analytical comparison:
nu_magnet = Magnet.getReluctivity();
nu_air = Air.getReluctivity();
nu_iron = Iron.getReluctivity();

l_magnet = params.WidthMagnet;
l_iron = params.WidthMagnet + 2*params.HeightCoil + 2*params.HeightIronBar2 + params.HeightIronBar1 + 2*params.WidthIronBar + params.HeightMagnet;
l_air = params.HeightAirGap*2;
Br = Magnet.Remanence;

R_air = nu_air * l_air;
R_iron = nu_iron * l_iron;
R_magnet = nu_magnet *  l_magnet;

R = R_air + R_iron + R_magnet;
V = Br *nu_magnet * l_magnet;

FluxAnalytic = V/R
