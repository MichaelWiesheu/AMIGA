clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../../"));

%% Rotor
% Geometry
[srfRotor, regionsRotor, boundariesRotor, paramsRotor] = GEO_SPMrotor_2(preview=false, Symmetry=2);%, RAG=42.75e-3);
% Discretization
Rotor = IGA_RegionMagnetic([8, 4], [2, 2], 1.3*60e-3);
Rotor.importSurface(srfRotor, regionsRotor, boundariesRotor);
% Materials
Rotor.resetMaterials();
RotorCore = MAT_Isovac_800_50A(Rotor, 1);
RotorCore.setConductivity(0);
RotorAir = MAT_Air(Rotor, 2);
Magnet1 = MAT_Magnetic(Rotor, [3,5,7], "MagnetizationDirection", @(x,y) atan2(y,x), "RelativePermeability", 1.05, "Remanence", 0.4, "PlotColor", TUDa_getColor("3d"));
Magnet2 = MAT_Magnetic(Rotor, [4,6], "MagnetizationDirection", @(x,y) atan2(y,x)+pi, "RelativePermeability", 1.05, "Remanence", 0.4, "PlotColor", TUDa_getColor("3d"));
Magnet1.setConductivity(0); Magnet2.setConductivity(0);
% Boundary Conditions
Rotor.resetBoundaryConditions()
IGA_BCdirichlet(Rotor, 2);
IGA_BCantiPeriodic(Rotor, 3, 4);

%% Stator
% Geometry
[srfStator, regionsStator, boundariesStator, paramsStator] = GEO_CONstator_2(preview=false, LumpWindings=false, Symmetry=2);%, RAG=42.25e-3);
% Discretization
Stator = IGA_RegionMagnetic([4, 4], [2, 2], 60e-3);
Stator.importSurface(srfStator, regionsStator, boundariesStator);
% Materials
Stator.resetMaterials();
StatorCore = MAT_Isovac_800_50A(Stator, 1);
StatorCore.setConductivity(0);
StatorAir = MAT_Air(Stator, 2);
StatorWindings = MAT_Copper(Stator, 3:14);
StatorWindings.setConductivity(0);
% Boundary Conditions
Stator.resetBoundaryConditions()
IGA_BCdirichlet(Stator, 1);
IGA_BCantiPeriodic(Stator, 3, 4);

%% Phase definitions
phaseDefU(1).Regions = 3;        phaseDefU(1).Direction = -1;
phaseDefU(2).Regions = 4;        phaseDefU(2).Direction = 1;
phaseDefU(3).Regions = 5;        phaseDefU(3).Direction = 1;
phaseDefU(4).Regions = 6;        phaseDefU(4).Direction = -1;

phaseDefV(1).Regions = 7;        phaseDefV(1).Direction = 1;
phaseDefV(2).Regions = 8;        phaseDefV(2).Direction = -1;
phaseDefV(3).Regions = 9;        phaseDefV(3).Direction = -1;
phaseDefV(4).Regions = 10;       phaseDefV(4).Direction = 1;

phaseDefW(1).Regions = 11;       phaseDefW(1).Direction = -1;
phaseDefW(2).Regions = 12;       phaseDefW(2).Direction = 1;
phaseDefW(3).Regions = 13;       phaseDefW(3).Direction = 1;
phaseDefW(4).Regions = 14;       phaseDefW(4).Direction = -1;

NumberWindings = 70;

phase0 = deg2rad(15); % deg2rad(30);
I0 = 3.43; % I0 = 0;

rpm = 3000;
omegaMech = 2*pi*rpm/60;
pp = 5;
omegaSyn = omegaMech*pp;
% synchronous speed: omega*t = theta*pp
StatorWindings.resetExcitations();
PhaseU = EXC_CurrentSine(StatorWindings, phaseDefU, I0, omegaSyn, 0, phase0, "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("9c"));
PhaseV = EXC_CurrentSine(StatorWindings, phaseDefV, I0, omegaSyn, -2/3*pi, phase0, "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("4c"));
PhaseW = EXC_CurrentSine(StatorWindings, phaseDefW, I0, omegaSyn, 2/3*pi, phase0, "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("1c"));

%% Coupling
Coupling = CPL_HarmonicMortaring(Rotor, 1, Stator, 2);
Coupling.setHarmonics("automatic", "SymmetryType", "antiperiodic");
% nharm = 100;
% mult = 2;
% CosValues = 1:mult:nharm;
% SinValues = 1:mult:nharm;
% Coupling.setHarmonics("manual", "CosValues", CosValues, "SinValues", SinValues);

Coupling.RotationFunction = @(t_) omegaMech*t_;

%%
Motor = PMSM_MotorClass(Rotor, Stator, Coupling);

%%
Motor.plotGeometry();
PhaseU.CircuitInterface.plotWindingCurrent();
PhaseV.CircuitInterface.plotWindingCurrent();
PhaseW.CircuitInterface.plotWindingCurrent();

%%
Motor.setRotationAngle(0, "deg");
y0 = Motor.solveStatic();

%%
% Motor.plotMagneticPotentialLines();
% Motor.plotMagneticFluxDensity();

%%
% Rotor.plotScalar("MagneticVectorPotential", 0, "EdgeColor", "green");
% Stator.plotScalar("MagneticVectorPotential", 0, "EdgeColor", "blue");
%%
% angles = 0:1:71;
angles = 0:1:12;
time = deg2rad(angles)/omegaMech;
Torques = zeros(size(angles));
Sol = zeros(Motor.NumberDOF, numel(angles));
progressbar("Angles start")
for iAngle = 1:numel(angles)
    angle = angles(iAngle);
    Motor.setRotationAngle(angle, "deg");
    y0 = Motor.solveStatic(time(iAngle), y0, "Verbose", false);
    Torques(iAngle) = Coupling.Solution.Torque;
    Sol(:,iAngle) = Motor.Solution.Values;
    progressbar(iAngle/numel(angles))
end
progressbar("done")

%% find MTPA
% phases = deg2rad(0:90);
% Motor.setRotationAngle(0, "deg");
% Torques = zeros(size(phases));
% progressbar("Phases start")
% for iPhase = 1:numel(phases)
%     phase = phases(iPhase);
%     PhaseU.Phase0 = phases(iPhase);
%     PhaseV.Phase0 = phases(iPhase);
%     PhaseW.Phase0 = phases(iPhase);
%     y0 = Motor.solveStatic(0, y0, "Verbose", false);
%     Torques(iPhase) = Coupling.Solution.Torque;
%     progressbar(iPhase/numel(phases))
% end
% progressbar("done")

%% Simulation vs Measurement
figure(7)
%clf
hold on
symm = 2;
angleShift = 180/12;    % rotor is shifted in comparison to reference
plot(angles+angleShift, symm*Torques);

% a = readtable("loadless2.dat");
a = readtable("load2.dat");
plot(a.phi, a.M);

xlabel("Angle");
ylabel("Torque (Nm)");
ylim([0, 4]);
title("Torque");
legend(["Matlab", "FEMAG"])

assert (abs(mean(symm*Torques) - mean(a.M)) < 0.01);

%% Transient simulation
% nSteps = 40;
% Motor.setRotationAngle(0);
% y0 = Motor.solveStatic();
% T = deg2rad(72)/omegaMech;
% 
% opts.Step = T/nSteps;
% 
% % Implicit Euler
% Motor.solveTransient([0, T], y0, @odeIE_sys, opts);

%%
% for t = linspace(0, T, nSteps)
%     Rotor.plotScalar("CurrentDensity", t);
%     Stator.plotScalar("CurrentDensity", t);
%     title(t);
%     drawnow();
% end

%%
% figure
% hold on
% plot(rad2deg(omegaMech*Coupling.Solution.Time), symm*Coupling.Solution.Torque)
