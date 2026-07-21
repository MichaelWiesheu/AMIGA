clear all; close all; clc;
restoredefaultpath;

addpath(genpath("C:\Users\pagnozzi\Documents\matlab_AMIGA"));

%% Rotor
[srf, regions, boundaries, params] = GEO_AFMrotor("preview", false);

Rotor = IGA_RegionMagnetic([10, 10], [3,3], 51e-3);
Rotor.importSurface(srf, regions, boundaries);
Rotor.plotGeometry();
Rotor.plotPatchNumbers("Color", "red");
%Rotor.plotPatchBoundaryNumbers("Color","green");

%% Materials
Rotor.resetMaterials();
RotorAir = MAT_Air(Rotor, 1);
RotorCore = MAT_M27(Rotor, 2, "LaminationThickness", 0.5e-3);
MagnetUp = MAT_Magnetic(Rotor, 3:2:12, "MagnetizationDirection", pi/2, "Remanence", 1, "RelativePermeability", 1.05, "PlotColor", TUDa_getColor("3d"));
MagnetDown = MAT_Magnetic(Rotor, 4:2:12, "MagnetizationDirection", -pi/2, "Remanence", 1, "RelativePermeability", 1.05, "PlotColor", TUDa_getColor("3d"));

%% Boundary Conditions
Rotor.resetBoundaryConditions()
IGA_BCdirichlet(Rotor, 1);
IGA_BCperiodic(Rotor, 3, 4);

%% 
Rotor.solveStatic();
%%
Rotor.plotMagneticPotentialLines();