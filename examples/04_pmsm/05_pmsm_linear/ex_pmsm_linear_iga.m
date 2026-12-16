clear all; close all; clc;
restoredefaultpath;

addpath(genpath("../../../"))

%% Simulation of a linear motor (or equivalent axial flux machine in 2D)
%% Rotor
[srfRotor, regionsRotor, boundariesRotor, paramsRotor] = GEO_LINrotor_1("preview", false, "POLES", 10, "Symmetry", 2);
Rotor = IGA_RegionMagnetic([3, 3], [2,2], 51e-3, "Symmetry", 2);
Rotor.importSurface(srfRotor, regionsRotor, boundariesRotor);
% Materials
Rotor.resetMaterials();
RotorAir = MAT_Air(Rotor, 1);
RotorCore = MAT_M27(Rotor, 2, "LaminationThickness", 0.5e-3);
MagnetUp = MAT_Magnetic(Rotor, 3:2:7, "MagnetizationDirection", pi/2, "Remanence", 1.27, "RelativePermeability", 1.05, "PlotColor", TUDa_getColor("3d"));
MagnetDown = MAT_Magnetic(Rotor, 4:2:7, "MagnetizationDirection", -pi/2, "Remanence", 1.27, "RelativePermeability", 1.05, "PlotColor", TUDa_getColor("3d"));
% Boundary Conditions
Rotor.resetBoundaryConditions()
IGA_BCdirichlet(Rotor, 1);
IGA_BCantiPeriodic(Rotor, 3, 4);

%% Stator
[srfStator, regionsStator, boundariesStator, paramsStator] = GEO_LINstator_1("preview", false, "SLOTS", 18, "Symmetry", 2);
Stator= IGA_RegionMagnetic([3, 3], [2,2], 51e-3, "Symmetry", 2);
Stator.importSurface(srfStator, regionsStator, boundariesStator);
% Materials
Stator.resetMaterials();
StatorAir = MAT_Air(Stator, 1);
StatorCore = MAT_M27(Stator, 2, "LaminationThickness", 0.5e-3);
StatorWindings = MAT_Copper(Stator, 3:20);
StatorWindings.setConductivity(0);
% Boundary Conditions
Stator.resetBoundaryConditions()
IGA_BCdirichlet(Stator, 1);
IGA_BCantiPeriodic(Stator, 3, 4);
% Excitation
phaseDefU(1).Regions = 4;       phaseDefU(1).Direction = 1;
phaseDefU(2).Regions = 5;       phaseDefU(2).Direction = -1;
phaseDefU(3).Regions = 8;       phaseDefU(3).Direction = -1;
phaseDefU(4).Regions = 9;       phaseDefU(4).Direction = 1;
phaseDefU(5).Regions = 12;      phaseDefU(5).Direction = 1;
phaseDefU(6).Regions = 13;      phaseDefU(6).Direction = -1;

phaseDefV(1).Regions = 10;      phaseDefV(1).Direction = -1;
phaseDefV(2).Regions = 11;      phaseDefV(2).Direction = 1;
phaseDefV(3).Regions = 14;      phaseDefV(3).Direction = 1;
phaseDefV(4).Regions = 15;      phaseDefV(4).Direction = -1;
phaseDefV(5).Regions = 18;      phaseDefV(5).Direction = -1;
phaseDefV(6).Regions = 19;      phaseDefV(6).Direction = 1;

phaseDefW(1).Regions = 3;       phaseDefW(1).Direction = -1;
phaseDefW(2).Regions = 6;       phaseDefW(2).Direction = -1;
phaseDefW(3).Regions = 7;       phaseDefW(3).Direction = 1;
phaseDefW(4).Regions = 16;      phaseDefW(4).Direction = 1;
phaseDefW(5).Regions = 17;      phaseDefW(5).Direction = -1;
phaseDefW(6).Regions = 20;      phaseDefW(6).Direction = -1;

NumberWindings = 38;
I0 = 20;
f = 50;
omega = 2*pi*f;
phase0 = deg2rad(30);

StatorWindings.resetExcitations();
PhaseU = EXC_Current(StatorWindings, phaseDefU, @(t) I0*cos(omega*t + phase0) , "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("9c"));
PhaseV = EXC_Current(StatorWindings, phaseDefV, @(t) I0*cos(omega*t - 2/3*pi + phase0), "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("4d"));
PhaseW = EXC_Current(StatorWindings, phaseDefW, @(t) I0*cos(omega*t + 2/3*pi + phase0), "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("1c"));

%% Coupling
Coupling = CPL_HarmonicMortaring_LIN(Rotor, 2, Stator, 2);
Coupling.setHarmonics("automatic", "SymmetryType", "antiperiodic");

%% Complete System
Motor = PMSM_MotorClass(Rotor, Stator, Coupling);

Motor.plotGeometry();
PhaseU.CircuitInterface.plotWindingCurrent("RadialPlot", false);
PhaseV.CircuitInterface.plotWindingCurrent("RadialPlot", false);
PhaseW.CircuitInterface.plotWindingCurrent("RadialPlot", false);

%% static solution with offset
Coupling.setTranslation(2e-3);
y0 = Motor.solveStatic();

Motor.plotMagneticPotentialLines();

%%
L = Coupling.CouplingInterface1.InterfaceLength; % length for full machine
T = 1/f;
pp = 5;
time = linspace(0, T, 181);
Force = zeros(3, numel(time));

progressbar("Displacement sweep: ")
for it = 1:numel(time)
    t = time(it);
    theta = omega*t/pp;
    x_translation = theta/(2*pi)* L;
    
    Coupling.setTranslation(x_translation);
    y0 = Motor.solveStatic(t, y0, "Verbose", false);

    Force(1, it) = Coupling.Solution.Force;
    Force(2, it) = Coupling.CouplingInterface1.calcForceMaxwellStress();
    Force(3, it) = Coupling.CouplingInterface2.calcForceMaxwellStress();
    progressbar(it/numel(time));
end
progressbar("Finished");

%% plotting
figure(15);
hold on
grid on
% translation = omega*time/pp/(2*pi)*L;
plot(time, Force(1, :))
plot(time, Force(2, :))
plot(time, Force(3, :))
legend(["Mortaring", "Maxwell rotor", "Maxwell stator"]);
xlabel("Time (s)");
ylabel("Force (N)");
ylim([0, 420]);

Motor.plotMagneticFluxDensity();

%% automatic testing
assertError(Force(1, :), Force(2, :), "ErrRel", 0.01);
assertError(Force(1, :), Force(3, :), "ErrRel", 0.01);