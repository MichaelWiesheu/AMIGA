clear all; close all; clc;
restoredefaultpath;

addpath(genpath("C:\Users\pagnozzi\Documents\matlab_AMIGA"));

%% Rotor
afm_rt();
Rotor = FEM_RegionMagnetic(51e-3);
Rotor.importGMSH_m(msh);
% Materials
Rotor.resetMaterials();
RotorCore = MAT_M27(Rotor, 3, "LaminationThickness", 0.5e-3);
Magnet1 = MAT_Magnetic(Rotor, 1, "MagnetizationDirection", pi/2, "Remanence", 1.27, "RelativePermeability", 1.05, "PlotColor", TUDa_getColor("3d"));
Magnet2 = MAT_Magnetic(Rotor, 2, "MagnetizationDirection", -pi/2, "Remanence", 1.27, "RelativePermeability", 1.05, "PlotColor", TUDa_getColor("3d"));
RotorAir = MAT_Air(Rotor, 4);
% Boundary Conditions
Rotor.resetBoundaryConditions()
FEM_BCdirichlet(Rotor, 1);
FEM_BCperiodic(Rotor, 2, 3);

%% Stator
afm_st();
Stator = FEM_RegionMagnetic(51e-3);
Stator.importGMSH_m(msh);
% Materials
Stator.resetMaterials();
StatorCore = MAT_M27(Stator, 1, "LaminationThickness", 0.5e-3);
Air = MAT_Air(Stator, 8);
StatorWindings = MAT_Magnetic(Stator, 2:7, "FEMMname", "Copper", "PlotColor", "red");
% Boundary Conditions
Stator.resetBoundaryConditions()
FEM_BCdirichlet(Stator, 1);
FEM_BCperiodic(Stator, 2, 3);
% Excitations
phaseDefA(1).Regions = 2;       phaseDefA(1).Direction = 1;
phaseDefA(2).Regions = 3;       phaseDefA(2).Direction = -1;
phaseDefB(1).Regions = 4;       phaseDefB(1).Direction = 1;
phaseDefB(2).Regions = 5;       phaseDefB(2).Direction = -1;
phaseDefC(1).Regions = 6;       phaseDefC(1).Direction = 1;
phaseDefC(2).Regions = 7;       phaseDefC(2).Direction = -1;

NumberWindings = 60 / 6;
phase0 = 0;
I0 = 10;
f = 50;
omega = 2*pi*f;
pp = 6;

StatorWindings.resetExcitations();
PhaseA = EXC_CurrentSine(StatorWindings, phaseDefA, I0, omega, 0, phase0, "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("9c"));
PhaseB = EXC_CurrentSine(StatorWindings, phaseDefB, I0, omega, deg2rad(-120), phase0, "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("4d"));
PhaseC = EXC_CurrentSine(StatorWindings, phaseDefC, I0, omega, deg2rad(120), phase0, "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("1c"));

%%
Coupling = CPL_HarmonicMortaring_LIN(Rotor, 4, Stator, 4);
Coupling.setHarmonics("automatic", "SymmetryType", "periodic");

%% Solving
Motor = PMSM_MotorClass(Rotor,Stator,Coupling);
Coupling.setTranslation(0.002);
t = 0.01;
Motor.solveStatic(t);

%% Postprocessing
Motor.plotMagneticFluxDensity();
Motor.plotMagneticPotentialLines();

Stator.plotScalar("CurrentDensity")