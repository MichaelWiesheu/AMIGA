clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../../"));

%% Geometry 
[srf, regions, boundaries, params] = GEO_HorseshoeMagnet_2(preview=true, Type="Coil", CreateAirGap=false);

%% Discretization
CoilSimulation = IGA_RegionMagnetic([8, 8], [2, 2], "PlotResolution", [10,10]);
CoilSimulation.importSurface(srf, regions, boundaries);

%% Materials
CoilSimulation.resetMaterials()
Iron = MAT_Magnetic(CoilSimulation, 1, "RelativePermeability", 2000);
Air = MAT_Air(CoilSimulation, 2);
Coil = MAT_Copper(CoilSimulation, [3,4]);

%% Boundary Conditions
CoilSimulation.resetBoundaryConditions()
bd = IGA_BCdirichlet(CoilSimulation, 1);

%% Geometry check
CoilSimulation.plotGeometry(); 

%% Excitations
A_coil = params.HeightCoil*params.WidthMagnet;
nu_iron = Iron.getReluctivity();
% length center line
l_iron = 2*params.WidthMagnet + 2*params.HeightCoil + 2*params.HeightIronBar2 + 2*params.HeightAirGap + ... 
        + params.HeightIronBar1 + 2*params.WidthIronBar + params.HeightMagnet;

Bwanted = 1.3;
J = Bwanted*(nu_iron*l_iron)/A_coil;

Coil.resetExcitations();

EXC_CurrentDensity(Coil, 3, -J);
EXC_CurrentDensity(Coil, 4, J);

%% Solving
CoilSimulation.solveStatic();

%% Postprocessing
CoilSimulation.plotMagneticFluxDensity("cLimits", [0, 2]);

CoilSimulation.plotMagneticPotentialLines("nLevels", 50)

CoilSimulation.plotScalar("CurrentDensity")
