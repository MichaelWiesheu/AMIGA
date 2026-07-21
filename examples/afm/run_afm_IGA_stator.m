clear all; close all; clc;
restoredefaultpath;

addpath(genpath("C:\Users\pagnozzi\Documents\matlab_AMIGA"));

%% Stator
[srfStator, regionsStator, boundariesStator, paramsStator] = GEO_AFMstator("preview", false);

Stator= IGA_RegionMagnetic([10, 10], [3,3], 51e-3);
Stator.importSurface(srfStator, regionsStator, boundariesStator);
Stator.plotGeometry();
Stator.plotPatchNumbers("Color", "green");
Stator.plotPatchBoundaryNumbers("Color","red");

%% Materials
Stator.resetMaterials();
StatorAir = MAT_Air(Stator, 1);
StatorCore = MAT_M27(Stator, 2, "LaminationThickness", 0.5e-3);
StatorWindings = MAT_Copper(Stator, 3:38);
StatorWindings.setConductivity(0);

%% Boundary Conditions
Stator.resetBoundaryConditions()
IGA_BCdirichlet(Stator, 1);
IGA_BCperiodic(Stator, 3, 4);
%% %% Excitation
phaseDefU(1).Regions = 4;       phaseDefU(1).Direction = 1;
phaseDefU(2).Regions = 5;       phaseDefU(2).Direction = -1;
phaseDefU(3).Regions = 8;       phaseDefU(3).Direction = -1;
phaseDefU(4).Regions = 9;       phaseDefU(4).Direction = 1;
phaseDefU(4).Regions = 12;       phaseDefU(4).Direction = 1;
phaseDefU(4).Regions = 13;       phaseDefU(4).Direction = -1;
phaseDefU(4).Regions = 22;       phaseDefU(4).Direction = -1;
phaseDefU(4).Regions = 23;       phaseDefU(4).Direction = 1;
phaseDefU(4).Regions = 26;       phaseDefU(4).Direction = 1;
phaseDefU(4).Regions = 27;       phaseDefU(4).Direction = -1;
phaseDefU(4).Regions = 30;       phaseDefU(4).Direction = -1;
phaseDefU(4).Regions = 31;       phaseDefU(4).Direction = 1;

phaseDefV(1).Regions = 10;       phaseDefV(1).Direction = -1;
phaseDefV(2).Regions = 11;      phaseDefV(2).Direction = 1;
phaseDefV(3).Regions = 14;      phaseDefV(3).Direction = 1;
phaseDefV(4).Regions = 15;      phaseDefV(4).Direction = -1;
phaseDefV(4).Regions = 18;      phaseDefV(4).Direction = -1;
phaseDefV(4).Regions = 19;      phaseDefV(4).Direction = 1;
phaseDefV(4).Regions = 28;      phaseDefV(4).Direction = 1;
phaseDefV(4).Regions = 29;      phaseDefV(4).Direction = -1;
phaseDefV(4).Regions = 32;      phaseDefV(4).Direction = -1;
phaseDefV(4).Regions = 33;      phaseDefV(4).Direction = 1;
phaseDefV(4).Regions = 36;      phaseDefV(4).Direction = 1;
phaseDefV(4).Regions = 37;      phaseDefV(4).Direction = -1;


phaseDefW(2).Regions = 6;       phaseDefW(2).Direction = -1;
phaseDefW(1).Regions = 3;       phaseDefW(1).Direction = -1;
phaseDefW(3).Regions = 7;       phaseDefW(3).Direction = 1;
phaseDefW(4).Regions = 16;      phaseDefW(4).Direction = 1;
phaseDefW(4).Regions = 17;      phaseDefW(4).Direction = -1;
phaseDefW(4).Regions = 20;      phaseDefW(4).Direction = -1;
phaseDefW(4).Regions = 21;      phaseDefW(4).Direction = 1;
phaseDefW(4).Regions = 24;      phaseDefW(4).Direction = 1;
phaseDefW(4).Regions = 25;      phaseDefW(4).Direction = -1;
phaseDefW(4).Regions = 34;      phaseDefW(4).Direction = -1;
phaseDefW(4).Regions = 35;      phaseDefW(4).Direction = 1;
phaseDefW(4).Regions = 38;      phaseDefW(4).Direction = 1;

NumberWindings = 228;
phase0 = 0;
I0 = 20;
f = 50;
omega = 2*pi*f;

StatorWindings.resetExcitations();
PhaseU = EXC_CurrentSine(StatorWindings, phaseDefU, I0, omega, 0, phase0, "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("9c"));
PhaseV = EXC_CurrentSine(StatorWindings, phaseDefV, I0, omega,-2/3*pi, phase0, "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("4d"));
PhaseW = EXC_CurrentSine(StatorWindings, phaseDefW, I0, omega, 2/3*pi, phase0, "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("1c"));
%% 
Stator.solveStatic();
%%
Stator.plotMagneticPotentialLines();