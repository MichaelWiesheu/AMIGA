clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../../"));

%% Rotor
[srfRotor, regionsRotor, boundariesRotor, paramsRotor, magRotor] = GEO_IPMrotor_V_1(preview=false);
% Discretization
Rotor = IGA_RegionMagnetic([3, 3], [2,2], 0.035, "Symmetry", 4);
Rotor.importSurface(srfRotor, regionsRotor, boundariesRotor);
Rotor.calculatePlotPoints([5, 5]);
% Materials
Rotor.resetMaterials();
RotorCore = MAT_Magnetic(Rotor, 1, "FEMMname", "M-27 Steel");
MAT_Air(Rotor, 2);
MAT_Magnetic(Rotor, 3, "MagnetizationDirection", magRotor(1), "Remanence", 1, "RelativePermeability", 1.05, "PlotColor", TUDa_getColor("3d"));
MAT_Magnetic(Rotor, 4, "MagnetizationDirection", magRotor(2), "Remanence", 1, "RelativePermeability", 1.05, "PlotColor", TUDa_getColor("3d"));
% Boundary Conditions
Rotor.resetBoundaryConditions()
IGA_BCdirichlet(Rotor, 1);
IGA_BCantiPeriodic(Rotor, 3, 4);

%%
[srfStator, regionsStator, boundariesStator, paramsStator] = GEO_DISstator_2(preview=false, LumpWindings=false);
% Discretization
Stator = IGA_RegionMagnetic([2, 2], [2,2], 0.035, "Symmetry", 4);
Stator.importSurface(srfStator, regionsStator, boundariesStator);
Stator.calculatePlotPoints([5,5]);
% Materials
Stator.resetMaterials();
StatorCore = MAT_Magnetic(Stator, 1, "FEMMname", "M-27 Steel");
StatorAir = MAT_Air(Stator, 2);
StatorWindings = MAT_Copper(Stator, 3:14);

% Boundary Conditions
Stator.resetBoundaryConditions()
IGA_BCdirichlet(Stator, 1);
IGA_BCantiPeriodic(Stator, 3, 4);

%% Excitations
phaseDefU(1).Regions = 3;         phaseDefU(1).Direction = 1;
phaseDefU(2).Regions = 4;         phaseDefU(2).Direction = 1;
phaseDefU(3).Regions = 5;         phaseDefU(3).Direction = 1;
phaseDefU(4).Regions = 6;         phaseDefU(4).Direction = 1;

phaseDefV(1).Regions = 11;        phaseDefV(1).Direction = 1;
phaseDefV(2).Regions = 12;        phaseDefV(2).Direction = 1;
phaseDefV(3).Regions = 13;        phaseDefV(3).Direction = 1;
phaseDefV(4).Regions = 14;        phaseDefV(4).Direction = 1;

phaseDefW(1).Regions = 7;         phaseDefW(1).Direction = -1;
phaseDefW(2).Regions = 8;         phaseDefW(2).Direction = -1;
phaseDefW(3).Regions = 9;         phaseDefW(3).Direction = -1;
phaseDefW(4).Regions = 10;        phaseDefW(4).Direction = -1;

nWind = 35;
phase0 = 0;
I0 = 3;
pp = 2;

StatorWindings.resetExcitations();
PhaseU = EXC_Current(StatorWindings, phaseDefU, @(theta) I0*sin(pp*theta + phase0), "NumberWindings", nWind, "PlotColor", TUDa_getColor("9c"));
PhaseV = EXC_Current(StatorWindings, phaseDefV, @(theta) I0*sin(pp*theta - 2/3*pi + phase0), "NumberWindings", nWind, "PlotColor", TUDa_getColor("4d"));
PhaseW = EXC_Current(StatorWindings, phaseDefW, @(theta) I0*sin(pp*theta + 2/3*pi + phase0), "NumberWindings", nWind, "PlotColor", TUDa_getColor("1c"));

% Area = Stator.Geometry(7).Area + Stator.Geometry(11).Area;
% PhaseU = EXC_CurrentDensity(StatorWindings, [3,4,5,6], @(theta) I0/Area*nWind*sin(pp*theta + phase0));
% PhaseV = EXC_CurrentDensity(StatorWindings, [11,12,13,14], @(theta) I0/Area*nWind*sin(pp*theta - 2/3*pi + phase0));
% PhaseW = EXC_CurrentDensity(StatorWindings, [7,8,9,10], @(theta) -I0/Area*nWind*sin(pp*theta + 2/3*pi + phase0));

%% Coupling
Coupling = CPL_HarmonicMortaring(Rotor, 2, Stator, 2);
Coupling.setHarmonics("automatic", "SymmetryType", "antiperiodic", "DofRatio", 0.4);

%% Matrix System
Motor = PMSM_MotorClass(Rotor, Stator, Coupling);

% Rotor.plotGeometry();
% Stator.plotGeometry();
% PhaseU.CircuitInterface.plotWindingCurrent();
% PhaseV.CircuitInterface.plotWindingCurrent();
% PhaseW.CircuitInterface.plotWindingCurrent();
% axis off
% exportgraphics(gcf, "Motor2.pdf")

Motor.solveStatic();

Motor.plotMagneticFluxDensity();
Motor.plotMagneticPotentialLines(0, "nLevels", 30)

%% Static simulation
y0 = zeros(Motor.NumberDOF, 1);
angles = 0:0.5:30;
Torques = zeros(size(angles));
Torques1 = zeros(size(angles));
Torques2 = zeros(size(angles));
for iAngle = 1:numel(angles)
    angle = angles(iAngle);
    Motor.setRotationAngle(angle, "deg");
    y0 = Motor.solveStatic(deg2rad(angle), y0);
    Torques(iAngle) = Coupling.Solution.Torque;
    Torques1(iAngle) = Coupling.CouplingInterface1.calcTorqueMaxwellStress();
    Torques2(iAngle) = Coupling.CouplingInterface2.calcTorqueMaxwellStress();
end
%% Postprocessing
figure(32)
hold on
plot(angles, Torques, "Color", TUDa_getColor("8d"), LineWidth=2);
plot(angles, Torques1, "Color", TUDa_getColor("4d"), LineWidth=1);
plot(angles, Torques2, "Color", TUDa_getColor("6d"), LineWidth=1);
grid on
xlabel("Rotation angle (deg)")
ylabel("Torque (Nm)")
set(gca, "FontSize",12)
xlim([0,30])
ylim([0,3]);
% 
lw=2;
JMAG_torque05 = cell2mat(table2cell(readtable("referenceJMAG.txt")));
plot(JMAG_torque05(:, 1), JMAG_torque05(:, 2), LineWidth=lw, Color="black");

legend(["Matlab Coupling", "Matlab Maxwell Rotor", "Matlab Maxwell Stator", "JMAG"]);

%% Automated Testing
% Mean relative differences < 1%
Jmag2Matlab = interp1(JMAG_torque05(:, 1), JMAG_torque05(:, 2), angles);
assert(mean(abs((Jmag2Matlab-Torques(1,:)))./Jmag2Matlab) < 1e-2)
