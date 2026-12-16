clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../../"));

%% Comparison of static and transient torque curves
% using the air gap element this time
% the transient torque is a bit lower because of eddy current losses

%% Rotor
% Geometry with a gap -> use air gap element
DAG = 4e-4;
RAG = 44.5e-3;
[srfRotor, regionsRotor, boundariesRotor, paramsRotor, mag] = GEO_IPMrotor_I_1("RAG", RAG-DAG/2, preview=false);

% Discretization 
Rotor = IGA_RegionMagnetic([3,3], [2,2], 0.1, "Symmetry", 6);
Rotor.importSurface(srfRotor, regionsRotor, boundariesRotor);

% Materials
Rotor.resetMaterials();
RotorCore = MAT_Magnetic(Rotor, 1, "FEMMname", "M-27 Steel", "LaminationThickness", 0.5e-3, "FillFactor", 0.95);
RotorCore.FastRHSassembly = false;
MAT_Air(Rotor, 2);
Magnet1 = MAT_Magnetic(Rotor, 3, "MagnetizationDirection", mag(1), "Remanence", 1.4, ...
    "RelativePermeability", 1.05, "Conductivity", 1/(1.4e-6), "PlotColor", TUDa_getColor("3d"));

% Boundary Conditions
Rotor.resetBoundaryConditions()
IGA_BCdirichlet(Rotor, 1);
IGA_BCantiPeriodic(Rotor, 3, 4);

%% Stator
% Geometry 
[srfStator, regionsStator, boundariesStator, paramsStator] = GEO_DISstator_1("preview", false, ...
    "Symmetry", 6, "SLOTS", 36, ...
    "HSO", 0.64e-3, "HY", 8.25e-3, ...
    "RAG", RAG+DAG/2, "SRI", 45e-3, "SRO", 67.5e-3, ...
    "SR1", 1.2e-3, "WSO", 2.3e-3, "WT", 4e-3, "LumpWindings", false);

% Discretization
Stator = IGA_RegionMagnetic([2, 2], [2,2], 0.1, "Symmetry", 6);
Stator.importSurface(srfStator, regionsStator, boundariesStator);

% Materials
Stator.resetMaterials();
StatorCore = MAT_Magnetic(Stator, 1, "FEMMname", "M-27 Steel", "LaminationThickness", 0.5e-3, "FillFactor", 0.95);
MAT_Air(Stator, 2);
StatorWindings = MAT_Copper(Stator, 3:14);
StatorWindings.setConductivity(0);

% Boundary Conditions
Stator.resetBoundaryConditions()
IGA_BCdirichlet(Stator, 1);
IGA_BCantiPeriodic(Stator, 3, 4);

%% Excitation
phaseDefU(1).Regions = 3;       phaseDefU(1).Direction = 1;
phaseDefU(2).Regions = 4;       phaseDefU(2).Direction = 1;
phaseDefU(3).Regions = 6;       phaseDefU(3).Direction = 1;
phaseDefU(4).Regions = 13;      phaseDefU(4).Direction = -1;

phaseDefV(1).Regions = 9;       phaseDefV(1).Direction = 1;
phaseDefV(2).Regions = 11;      phaseDefV(2).Direction = 1;
phaseDefV(3).Regions = 12;      phaseDefV(3).Direction = 1;
phaseDefV(4).Regions = 14;      phaseDefV(4).Direction = 1;

phaseDefW(1).Regions = 5;       phaseDefW(1).Direction = -1;
phaseDefW(2).Regions = 7;       phaseDefW(2).Direction = -1;
phaseDefW(3).Regions = 8;       phaseDefW(3).Direction = -1;
phaseDefW(4).Regions = 10;      phaseDefW(4).Direction = -1;

NumberWindings = 12;
phase0 = 0;

I0 = 10;
pp = 3;
f = 50;
omega = 2*pi*f;

StatorWindings.resetExcitations();
PhaseU = EXC_CurrentSine(StatorWindings, phaseDefU, I0, omega, 0, phase0, "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("9c"));
PhaseV = EXC_CurrentSine(StatorWindings, phaseDefV, I0, omega,-2/3*pi, phase0, "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("4d"));
PhaseW = EXC_CurrentSine(StatorWindings, phaseDefW, I0, omega, 2/3*pi, phase0, "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("1c"));

%% Coupling: Air Gap Element
% Coupling = CPL_AirGapElement(Rotor, 2, Stator, 2);
Coupling = CPL_AirGapElementRed(Rotor, 2, Stator, 2);
Coupling.setHarmonics("automatic", "SymmetryType", "antiperiodic", "DofRatio", 0.8);

%% Coupled System
Motor = PMSM_MotorClass(Rotor, Stator, Coupling);

%% Geometry Plot
Rotor.plotGeometry();
Stator.plotGeometry();
PhaseU.CircuitInterface.plotWindingCurrent();
PhaseV.CircuitInterface.plotWindingCurrent();
PhaseW.CircuitInterface.plotWindingCurrent();

%% Magnetic Flux Density
Motor.setRotationAngle(15, "deg");
Motor.solveStatic();
Motor.plotMagneticFluxDensity();

%% Magnetic Vector Potential Plot
Rotor.plotScalar("MagneticVectorPotential", 0, "EdgeColor", "green");
Stator.plotScalar("MagneticVectorPotential", 0, "EdgeColor", "blue");
Coupling.plotSolution([0, pi/3]);
legend(["Rotor", "Stator", "Air Gap Element"])

%% Static simulation
tic
y0 = zeros(Motor.NumberDOF, 1);
angles = 0:0.5:20;
Torques = zeros(size(angles));
for iAngle = 1:numel(angles)
    angle = deg2rad(angles(iAngle));
    t = pp*angle/omega;
    Motor.setRotationAngle(angle, "rad");
    y0 = Motor.solveStatic(t, y0);
    Torques(iAngle) = Coupling.Solution.Torque;
end
toc
TorqueComparison(:,1) = angles;
TorqueComparison(:,2) = Torques;

%% Transient simulation
nSteps = 40;
Motor.setRotationAngle(0);
y0 = Motor.solveStatic();
T = pp*deg2rad(20)/omega;
Coupling.RotationFunction = @(t_) omega*t_/pp;

opts.Step = T/nSteps;

% Implicit Euler
Motor.solveTransient([0, T], y0, @odeIE_sys, opts);
TorqueComparison(:,3) = Coupling.Solution.Torque;
% Trapezodial Rule
Motor.solveTransient([0, T], y0, @odeTR_sys, opts);
TorqueComparison(:,4) = Coupling.Solution.Torque;

%% Torque Comparison
set(groot, 'defaultAxesTickLabelInterpreter','latex'); 
set(groot, 'defaultLegendInterpreter','latex');
figure(Name="Torque Comparison")
hold on
plot(TorqueComparison(:,1), TorqueComparison(:,2), Marker="^")
plot(TorqueComparison(:,1), TorqueComparison(:,3), Marker="square")
plot(TorqueComparison(:,1), TorqueComparison(:,4), Marker="o")
legend("Static", "Transient IE", "Transient TR")
grid on
xlabel("Rotation angle")
ylabel("Torque (Nm/m)")
set(gca, "FontSize", 16)

%% Automatic Testing:
assert(sum((TorqueComparison(:,3) - TorqueComparison(:,4)).^2) < 5e-3);
assert(sum((TorqueComparison(:,2) - TorqueComparison(:,4)).^2) < 1e-1);