clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../../"));

%% Discretization
Rotor = FEM_RegionMagnetic(0.035, "Symmetry", 4);
Rotor_mesh_order2();
% test reordering
% msh.TRIANGLES6 = msh.TRIANGLES6(:, [2,3,1,5,6,4,7]);
% msh.TRIANGLES6 = msh.TRIANGLES6(:, [3,1,2,6,4,5,7]);

% msh.TRIANGLES6(1:end/2,:) = msh.TRIANGLES6(1:end/2, [3,1,2,6,4,5,7]);
Rotor_mesh();
% msh.TRIANGLES = msh.TRIANGLES(:, [1,3,2,4]);
% test1();
Rotor.importGMSH_m(msh, "Scaling", 1e-3);
% Materials
params.MA = 150;
params.POLES = 4;
MA1 = pi/2-(deg2rad(params.MA/2) - pi/params.POLES);
MA2 = MA1 -pi + deg2rad(params.MA);

Rotor.resetMaterials();
RotorCore = MAT_Magnetic(Rotor, 1, "FEMMname", "M-27 Steel");
RotorAir = MAT_Air(Rotor, 2);
Magnet1 = MAT_Magnetic(Rotor, 3, "MagnetizationDirection", MA1, "Remanence", 1, "RelativePermeability", 1.05, "PlotColor", TUDa_getColor("3d"));
Magnet2 = MAT_Magnetic(Rotor, 4, "MagnetizationDirection", MA2, "Remanence", 1, "RelativePermeability", 1.05, "PlotColor", TUDa_getColor("3d"));

% Boundary Conditions
Rotor.resetBoundaryConditions()
FEM_BCdirichlet(Rotor, 1);
FEM_BCantiPeriodic(Rotor, 3, 4);

%%
Stator = FEM_RegionMagnetic(0.035, "Symmetry", 4);
Stator_mesh();   % call msh file
Stator.importGMSH_m(msh, "Scaling", 1e-3);
% Materials
Stator.resetMaterials();
StatorCore = MAT_Magnetic(Stator, 1, "FEMMname", "M-27 Steel");
StatorAir = MAT_Air(Stator, 2);
StatorWindings = MAT_Copper(Stator, 3:14);
% Boundary Conditions
Stator.resetBoundaryConditions()
FEM_BCdirichlet(Stator, 1);
FEM_BCantiPeriodic(Stator, 3, 4);

%% Excitations
phaseDefU(1).Regions = 3;         phaseDefU(1).Direction = 1;
phaseDefU(2).Regions = 4;         phaseDefU(2).Direction = 1;
phaseDefU(3).Regions = 5;         phaseDefU(3).Direction = 1;
phaseDefU(4).Regions = 6;         phaseDefU(4).Direction = 1;

phaseDefW(1).Regions = 7;         phaseDefW(1).Direction = -1;
phaseDefW(2).Regions = 8;         phaseDefW(2).Direction = -1;
phaseDefW(3).Regions = 9;         phaseDefW(3).Direction = -1;
phaseDefW(4).Regions = 10;         phaseDefW(4).Direction = -1;

phaseDefV(1).Regions = 11;         phaseDefV(1).Direction = 1;
phaseDefV(2).Regions = 12;         phaseDefV(2).Direction = 1;
phaseDefV(3).Regions = 13;         phaseDefV(3).Direction = 1;
phaseDefV(4).Regions = 14;         phaseDefV(4).Direction = 1;
% 
NumberWindings = 35;
phase0 = 0;
I0 = 3;
pp = 2;

StatorWindings.resetExcitations();
PhaseU = EXC_Current(StatorWindings, phaseDefU, @(theta) I0*sin(pp*theta + phase0), "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("9c"));
PhaseV = EXC_Current(StatorWindings, phaseDefV, @(theta) I0*sin(pp*theta - 2/3*pi + phase0), "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("4c"));
PhaseW = EXC_Current(StatorWindings, phaseDefW, @(theta) I0*sin(pp*theta + 2/3*pi + phase0), "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("1c"));

%% Coupling
Coupling = CPL_HarmonicMortaring(Rotor, 2, Stator, 2, "tolerance", 1e-8);
Coupling.setHarmonics("automatic", "SymmetryType", "antiperiodic", "DofRatio", 0.4);

%% Matrix System
Motor = PMSM_MotorClass(Rotor, Stator, Coupling);
Motor.solveStatic();

%%
Rotor.plotGeometry("EdgeColor", [0.4,0.4,0.4])
Stator.plotGeometry("EdgeColor", [0.4,0.4,0.4])
PhaseU.CircuitInterface.plotWindingCurrent();
PhaseV.CircuitInterface.plotWindingCurrent();
PhaseW.CircuitInterface.plotWindingCurrent();

%%
Motor.plotMagneticPotentialLines("nLevels", 30);

%% Static simulation
y0 = zeros(Motor.NumberDOF, 1);
angles = 0:0.5:30;
Torques = zeros(1, numel(angles));

for iAngle = 1:numel(angles)
    angle = angles(iAngle);
    Coupling.setRotationAngle(deg2rad(angle));
    y0 = Motor.solveStatic(deg2rad(angle), y0);
    Torques(iAngle) = Coupling.Solution.Torque;
end

%%
Rotor.plotScalar("MagneticVectorPotential");
Stator.plotScalar("MagneticVectorPotential", "EdgeColor","none");

%% Postprocessing
figure(32)
hold on
plot(angles, Torques, "Color", TUDa_getColor("8d"), LineWidth=2);
grid on
xlabel("Rotation angle")
ylabel("Torque (Nm/m)")
set(gca, "FontSize",12)
xlim([0,30])
ylim([0,3]);

%%
lw=2;
JMAG_torque05 = cell2mat(table2cell(readtable("referenceJMAG.txt")));
Jmag2Matlab = interp1(JMAG_torque05(:, 1), JMAG_torque05(:, 2), angles);
plot(angles, Jmag2Matlab, LineWidth=lw, Color="black");
legend(["Matlab", "JMAG"]);

%% Automated Testing
% Mean relative differences < 1%
assert(mean(abs((Jmag2Matlab-Torques))./Jmag2Matlab) < 1e-2)