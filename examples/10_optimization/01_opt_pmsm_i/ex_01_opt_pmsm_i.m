clc; clear all; close all;
restoredefaultpath;

addpath(genpath("../../../"));

%% Rotor
% Geometry
[srfRotor, regionsRotor, boundariesRotor, paramsRotor, mag] = GEO_IPMrotor_I_1(preview=false, RAG=44.5e-3);
% Discretization
Rotor = IGA_RegionMagnetic_OPT([3, 3], [2,2], 0.1, "Symmetry", 6);
Rotor.importSurface(srfRotor, regionsRotor, boundariesRotor);
% Materials
Rotor.resetMaterials();
RotorCore = MAT_Magnetic_OPT(Rotor, 1, "FEMMname", "M-27 Steel", "CostPerKG", 2, "Density", 7800);
RotorAir = MAT_Magnetic_OPT(Rotor, 2, "FEMMname", "Air", "PlotColor", TUDa_getColor("2a"));
RotorMagnet = MAT_Magnetic_OPT(Rotor, 3, "MagnetizationDirection", mag, "Remanence", 1.4, "CostPerKG", 50, "Density", 7650, "PlotColor", TUDa_getColor("3d"));
% Boundary Conditions
Rotor.resetBoundaryConditions()
RotorBCdirichlet = IGA_BCdirichlet(Rotor, 1);
RotorBCap = IGA_BCantiPeriodic(Rotor, 3, 4);

%% Stator
% Geometry
[srfStator, regionsStator, boundariesStator, paramsStator] = GEO_DISstator_1("preview", false, ...
    "Symmetry", 6, "SLOTS", 36, ...
    "HSO", 0.64e-3, "HY", 8.25e-3, ...
    "RAG", 44.5e-3, "SRI", 45e-3, "SRO", 67.5e-3, ...
    "SR1", 1.2e-3, "WSO", 2.3e-3, "WT", 4e-3, "LumpWindings", false);
% Discretization
Stator = IGA_RegionMagnetic_OPT([3, 3], [2,2], 0.1, "Symmetry", 6);
Stator.importSurface(srfStator, regionsStator, boundariesStator);
% Materials
StatorCore = MAT_Magnetic_OPT(Stator, 1, "FEMMname", "M-27 Steel", "CostPerKG", 2, "Density", 7800);
StatorAir = MAT_Magnetic_OPT(Stator, 2, "FEMMname", "Air", "PlotColor", TUDa_getColor("2a"));
StatorWindings = MAT_Magnetic_OPT(Stator, 3:14, "FEMMname", "Copper", "PlotColor", TUDa_getColor("8a"));
% Boundary Conditions
Stator.resetBoundaryConditions()
IGA_BCdirichlet(Stator,1);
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

StatorWindings.resetExcitations();
PhaseU = EXC_CurrentSine_OPT(StatorWindings, phaseDefU, I0, pp,  0, phase0, "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("9c"));
PhaseV = EXC_CurrentSine_OPT(StatorWindings, phaseDefV, I0, pp, -2/3*pi, phase0, "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("4d"));
PhaseW = EXC_CurrentSine_OPT(StatorWindings, phaseDefW, I0, pp,  2/3*pi, phase0, "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("1c"));

%% Coupling
Coupling = CPL_HarmonicMortaring_OPT(Rotor, 2, Stator, 2);
Coupling.setHarmonics("automatic", "SymmetryType", "antiperiodic");

%% Rotor optimization responses and parameters
Rotor.resetOptimizationResponses();
Rotor.addOptimizationResponse("Torque");
RotorCore.addOptimizationResponse("Cost");
RotorMagnet.addOptimizationResponse("Cost");

Rotor.setGeometryFunction(@GEO_IPMrotor_I_1);

Rotor.resetOptimizationParameters();
Rotor.addOptimizationParameter("MW", 19e-3, 7e-3, 23e-3);
Rotor.addOptimizationParameter("MH", 7e-3, 3e-3, 10e-3);
Rotor.addOptimizationParameter("MAG", 7e-3, 6e-3, 15e-3);

Rotor.addOptimizationControlPointOffset("CP1", [146, 94], "r", 0, -1e-3, 0);
Rotor.addOptimizationControlPointOffset("CP2", [147, 95], "r", 0, -1e-3, 0);
Rotor.addOptimizationControlPointOffset("CP3", [148, 96], "r", 0, -1e-3, 0);
Rotor.addOptimizationControlPointOffset("CP4", [140,142,130,90,100,98], "r", 0, -1e-3, 0);
Rotor.addOptimizationControlPointOffset("CP5", [135, 107], "r", 0, -1e-3, 0);
Rotor.addOptimizationControlPointOffset("CP6", [136, 108], "r", 0, -1e-3, 0);
Rotor.addOptimizationControlPointOffset("CP7", [137, 109], "r", 0, -1e-3, 0);
Rotor.addOptimizationControlPointOffset("CP8", [138, 110], "r", 0, -1e-3, 0);
Rotor.addOptimizationControlPointOffset("CP9", [112, 102], "r", 0, -1e-3, 0);
Rotor.addOptimizationControlPointOffset("CP10", [128, 121], "r", 0, -1e-3, 0);
Rotor.addOptimizationControlPointOffset("CP11", [127, 122], "r", 0, -1e-3, 0);
Rotor.addOptimizationControlPointOffset("CP12", [126, 123], "r", 0, -1e-3, 0);
Rotor.addOptimizationControlPointOffset("CP13", [125, 124], "r", 0, -1e-3, 0);
% Rotor.addOptimizationControlPointOffsetRadius("CP", paramsRotor.RRO, 0, -1e-3, 0, "symmetric", true, "tol", 1e-4)

%% Stator optimization responses and parameter
Stator.resetOptimizationResponses();
Stator.addOptimizationResponse("Torque");

Stator.setGeometryFunction(@GEO_DISstator_1, paramsStator);

Stator.resetOptimizationParameters();
Stator.addOptimizationParameter("Phase0", 0, -deg2rad(20), deg2rad(20));
Stator.addOptimizationParameter("IApp", 10, 8, 11);

%% Coupling optimization responses
Coupling.resetOptimizationResponses();
Coupling.addOptimizationResponse("Torque");
Coupling.addOptimizationResponse("TorqueSTD");
Coupling.addOptimizationResponse("TorqueMEAN");

%% Coupled optimization system
Motor = PMSM_MotorClass_OPT(Rotor, Stator, Coupling);
Motor.OptimizationAngles = deg2rad(0:2.5:17.5);

%% Initial evaluation
y0 = zeros(Motor.NumberDOF, 1);
angles = 0:0.5:20;
torquesInitial = zeros(size(angles));
for iAngle = 1:numel(angles)
    angle = angles(iAngle);
    Motor.setRotationAngle(angle, "deg");
    y0 = Motor.solveStatic(deg2rad(angle), y0);
    torquesInitial(iAngle) = Coupling.Solution.Torque;
end

%% Motor constraints and objectives
Motor.resetOptimizationObjectives();
Motor.addOptimizationObjective("Cost", 0.01);
Motor.addOptimizationObjective("TorqueSTD", 1);

Motor.resetOptimizationConstraints();
Motor.addOptimizationConstraint("TorqueMEAN", ">", 10, 20);

%% Run the optimization for some iterations
x_0 = vertcat(Motor.OptimizationParameters.Init);
% remove or increase iterations if you want to run the full optimization
options.MaxIterations = 5;
x_opt = Motor.optimize(x_0, options);

%% optimized evaluation
y0 = zeros(Motor.NumberDOF, 1);
angles = 0:0.5:20;
torquesOptimized = zeros(size(angles));
for iAngle = 1:numel(angles)
    angle = angles(iAngle);
    Motor.setRotationAngle(angle, "deg");
    y0 = Motor.solveStatic(deg2rad(angle), y0);
    torquesOptimized(iAngle) = Coupling.Solution.Torque;
end

%%
figure(42)
hold on
plot(angles, torquesInitial, "Color", TUDa_getColor("3d"), LineWidth=2);
plot(angles, torquesOptimized, "Color", TUDa_getColor("8d"), LineWidth=2);
scatter(rad2deg(Motor.OptimizationAngles), Motor.OptimizationHistory(end).Responses(end).Value)
ylim([0, 12])
legend(["Initial", "Optimized", "Used in optimizer"]);
grid on
xlabel("Rotation angle")
ylabel("Torque (Nm)")
set(gca, "FontSize",12)
