clear all; close all; clc;
restoredefaultpath;

addpath(genpath("../../"))

%% Rotor
[srfRotor, regionsRotor, boundariesRotor, paramsRotor] = GEO_AFMrotor("preview", false);
Rotor = IGA_RegionMagnetic([4, 4], [2,2], 51e-3);
Rotor.importSurface(srfRotor, regionsRotor, boundariesRotor);
% Materials
Rotor.resetMaterials();
RotorAir = MAT_Air(Rotor, 1);
RotorCore = MAT_M27(Rotor, 2, "LaminationThickness", 0.5e-3);
MagnetUp = MAT_Magnetic(Rotor, 3:2:12, "MagnetizationDirection", pi/2, "Remanence", 1.27, "RelativePermeability", 1.05, "PlotColor", TUDa_getColor("3d"));
MagnetDown = MAT_Magnetic(Rotor, 4:2:12, "MagnetizationDirection", -pi/2, "Remanence", 1.27, "RelativePermeability", 1.05, "PlotColor", TUDa_getColor("3d"));
% Boundary Conditions
Rotor.resetBoundaryConditions()
IGA_BCdirichlet(Rotor, 1);
IGA_BCperiodic(Rotor, 3, 4);

%% Stator
[srfStator, regionsStator, boundariesStator, paramsStator] = GEO_AFMstator("preview", false);
Stator= IGA_RegionMagnetic([6, 6], [2,2], 51e-3);
Stator.importSurface(srfStator, regionsStator, boundariesStator);
% Materials
Stator.resetMaterials();
StatorAir = MAT_Air(Stator, 1);
StatorCore = MAT_M27(Stator, 2, "LaminationThickness", 0.5e-3);
StatorWindings = MAT_Copper(Stator, 3:38);
StatorWindings.setConductivity(0);
% Boundary Conditions
Stator.resetBoundaryConditions()
IGA_BCdirichlet(Stator, 1);
IGA_BCperiodic(Stator, 3, 4);
% Excitation
phaseDefU(1).Regions = 4;       phaseDefU(1).Direction = 1;
phaseDefU(2).Regions = 5;       phaseDefU(2).Direction = -1;
phaseDefU(3).Regions = 8;       phaseDefU(3).Direction = -1;
phaseDefU(4).Regions = 9;       phaseDefU(4).Direction = 1;
phaseDefU(5).Regions = 12;      phaseDefU(5).Direction = 1;
phaseDefU(6).Regions = 13;      phaseDefU(6).Direction = -1;
phaseDefU(7).Regions = 22;      phaseDefU(7).Direction = -1;
phaseDefU(8).Regions = 23;      phaseDefU(8).Direction = 1;
phaseDefU(9).Regions = 26;      phaseDefU(9).Direction = 1;
phaseDefU(10).Regions = 27;     phaseDefU(10).Direction = -1;
phaseDefU(11).Regions = 30;     phaseDefU(11).Direction = -1;
phaseDefU(12).Regions = 31;     phaseDefU(12).Direction = 1;

phaseDefV(1).Regions = 10;      phaseDefV(1).Direction = -1;
phaseDefV(2).Regions = 11;      phaseDefV(2).Direction = 1;
phaseDefV(3).Regions = 14;      phaseDefV(3).Direction = 1;
phaseDefV(4).Regions = 15;      phaseDefV(4).Direction = -1;
phaseDefV(5).Regions = 18;      phaseDefV(5).Direction = -1;
phaseDefV(6).Regions = 19;      phaseDefV(6).Direction = 1;
phaseDefV(7).Regions = 28;      phaseDefV(7).Direction = 1;
phaseDefV(8).Regions = 29;      phaseDefV(8).Direction = -1;
phaseDefV(9).Regions = 32;      phaseDefV(9).Direction = -1;
phaseDefV(10).Regions = 33;     phaseDefV(10).Direction = 1;
phaseDefV(11).Regions = 36;     phaseDefV(11).Direction = 1;
phaseDefV(12).Regions = 37;     phaseDefV(12).Direction = -1;

phaseDefW(1).Regions = 3;       phaseDefW(1).Direction = -1;
phaseDefW(2).Regions = 6;       phaseDefW(2).Direction = -1;
phaseDefW(3).Regions = 7;       phaseDefW(3).Direction = 1;
phaseDefW(4).Regions = 16;      phaseDefW(4).Direction = 1;
phaseDefW(5).Regions = 17;      phaseDefW(5).Direction = -1;
phaseDefW(6).Regions = 20;      phaseDefW(6).Direction = -1;
phaseDefW(7).Regions = 21;      phaseDefW(7).Direction = 1;
phaseDefW(8).Regions = 24;      phaseDefW(8).Direction = 1;
phaseDefW(9).Regions = 25;      phaseDefW(9).Direction = -1;
phaseDefW(10).Regions = 34;     phaseDefW(10).Direction = -1;
phaseDefW(11).Regions = 35;     phaseDefW(11).Direction = 1;
phaseDefW(12).Regions = 38;     phaseDefW(12).Direction = 1;

NumberWindings = 38;
phase0 = 0;
I0 = 20;
f = 50;
omega = 2*pi*f;

StatorWindings.resetExcitations();
PhaseU = EXC_CurrentSine(StatorWindings, phaseDefU, I0, omega, 0, phase0, "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("9c"));
PhaseV = EXC_CurrentSine(StatorWindings, phaseDefV, I0, omega,-2/3*pi, phase0, "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("4d"));
PhaseW = EXC_CurrentSine(StatorWindings, phaseDefW, I0, omega, 2/3*pi, phase0, "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("1c"));

%% Coupling
Coupling = CPL_HarmonicMortaring_LIN(Rotor, 2, Stator, 2);
Coupling.setHarmonics("automatic", "SymmetryType", "periodic", "DofRatio", 0.8, "IncludeOffset", 1);

%%
Motor = PMSM_MotorClass(Rotor, Stator, Coupling);
Motor.NewtonTolerance = 1e-16;

%%
Coupling.setTranslation(2e-3);
y0 = Motor.solveStatic();

%%
Motor.plotMagneticPotentialLines();

%%
trans = linspace(0, Coupling.CouplingInterface1.InterfaceLength/18/10, 20);

for ti = 1:numel(trans)
    Coupling.setTranslation(trans(ti));
    y0 = Motor.solveStatic(0, y0);
    F1(ti) = Coupling.Solution.Force;
    F2(ti) = Coupling.CouplingInterface1.calcForceMaxwellStress();
    F3(ti) = Coupling.CouplingInterface2.calcForceMaxwellStress();
end
%%
figure
hold on
plot(trans, F1)
plot(trans, F2)
plot(trans, F3)
