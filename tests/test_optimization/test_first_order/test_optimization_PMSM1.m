clc; clear all; close all;
restoredefaultpath;

addpath(genpath("../../../"));

%% Rotor
mytimer("all", "start");
% Geometry
[srfRotor, regionsRotor, boundariesRotor, paramsRotor, mag] = GEO_IPMrotor_I_1(preview=false, RAG=44.5e-3);
% Discretization
Rotor = IGA_RegionMagnetic_OPT([3, 3], [2,2], 0.1);
Rotor.importSurface(srfRotor, regionsRotor, boundariesRotor);
% Materials
Rotor.resetMaterials();
RotorCore = MAT_Magnetic_OPT(Rotor, 1, "FEMMname", "M-27 Steel", "PlotColor", [0.9,0.9,0.9], "CostPerKG", 2, "Density", 7800);
RotorAir = MAT_Magnetic_OPT(Rotor, 2, "FEMMname", "Air", "PlotColor", TUDa_getColor("2a"));
RotorMagnet = MAT_Magnetic_OPT(Rotor, 3, "MagnetizationDirection", mag, "Remanence", 1.4, "CostPerKG", 50, "Density", 7650);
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
Stator = IGA_RegionMagnetic_OPT([3, 3], [2,2], 0.1);
Stator.importSurface(srfStator, regionsStator, boundariesStator);
% Materials
StatorCore = MAT_Magnetic_OPT(Stator, 1, "FEMMname", "M-27 Steel", "PlotColor", [0.9,0.9,0.9], "CostPerKG", 2, "Density", 7800);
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
Coupling.setHarmonics("automatic", "SymmetryType", "antiperiodic", "DofRatio", 0.3)

%%
Rotor.resetOptimizationResponses();
Rotor.resetOptimizationParameters();
Rotor.addOptimizationResponse("Torque");
RotorCore.addOptimizationResponse("Cost");
RotorMagnet.addOptimizationResponse("Cost");

Rotor.addOptimizationParameter("MW", 19e-3, 7e-3, 23e-3);
Rotor.addOptimizationParameter("MH", 7e-3, 3e-3, 10e-3);
Rotor.addOptimizationParameter("MAG", 7e-3, 6e-3, 15e-3);
Rotor.addOptimizationParameter("RAG", 44.5e-3, 44.25e-3, 44.75e-3);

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

Rotor.setGeometryFunction(@GEO_IPMrotor_I_1);

Stator.resetOptimizationResponses();
Stator.resetOptimizationParameters();
% Stator.addOptimizationResponse("Cost");
Stator.addOptimizationResponse("Torque");

Stator.addOptimizationParameter("Phase0", 0, -deg2rad(20), deg2rad(20));
Stator.addOptimizationParameter("IApp", 10, 8, 11);
Stator.addOptimizationParameter("RAG", 44.5e-3, 44.25e-3, 44.75e-3);

Stator.setGeometryFunction(@GEO_DISstator_1, paramsStator);

Coupling.resetOptimizationResponses();
Coupling.addOptimizationResponse("Torque");
Coupling.addOptimizationResponse("TorqueSTD");
Coupling.addOptimizationResponse("TorqueMEAN");

Coupling.resetOptimizationParameters();
Coupling.addOptimizationRadius("RAG", 44.5e-3, 44.25e-3, 44.75e-3);

%%
Motor = PMSM_MotorClass_OPT(Rotor, Stator, Coupling);
Motor.NewtonTolerance = 1e-12;

% Motor.OptimizationAngles = deg2rad([0, 10]);
Motor.OptimizationAngles = deg2rad([0:2.5:17.5]);

%%
Motor.resetOptimizationConstraints();
Motor.resetOptimizationObjectives();

Motor.addOptimizationObjective("Cost", 0.1);
Motor.addOptimizationObjective("TorqueSTD", 20);

Motor.addOptimizationConstraint("TorqueMEAN", ">", 1.5, 100);

%%
x0opt = vertcat(Motor.OptimizationParameters.Init);
x0opt(1) = 0.019;
x0opt(2) = 0.007;
x0opt(3) = 0.007;
x0opt(4) = 0.0445;
Motor.optimizationUpdate(x0opt)
%%
mytimer("reset");
tic
[a,b] = Motor.response_function(x0opt);
toc

%%
x0opt = vertcat(Motor.OptimizationParameters.Init);
options.MaxIterations = 3;
x0opt = Motor.optimize(x0opt, options);

% Motor.solveStatic();
% Motor.plotMagneticPotentialLines();
% Motor.plotMagneticFluxDensity();

%%
% RotorCore.responses()
% Rotor.responses(0, x0opt(1:10), zeros(Rotor.NumberDOF, 1));
% r = Motor.responses(0, x0opt, zeros(Motor.NumberDOF, 1));
Motor.response_function(x0opt);
% Motor.response_function(x0opt);

%%
tic
y0 = zeros(Motor.NumberDOF, 1);
angles = 0:0.5:20;
Torques = [];
for iAngle = 1:numel(angles)
    angle = angles(iAngle);
    Motor.setRotationAngle(angle, "deg");
    y0 = Motor.solveStatic(deg2rad(angle), y0);
    T1 = Coupling.Solution.Torque;
    Torques = [Torques, T1];
end
toc
%%
set(groot, 'defaultAxesTickLabelInterpreter','latex'); 
set(groot, 'defaultLegendInterpreter','latex');
figure(32)
% clf
hold on
plot(angles, Torques, "Color", TUDa_getColor("8d"), LineWidth=2);
ylim([0,1.9])
% legend("Coupling Rt", "BrBt Rotor", "BrBt Stator")
grid on
xlabel("Rotation angle")
ylabel("Torque (Nm/m)")
set(gca, "FontSize",12)

%% Numerical tests for derivatives: responses
x0 = x0opt;
[r0, gradrAna] = Motor.response_function(x0);

gradrAna = full(gradrAna);
%%
steps = (Motor.UpperBounds - Motor.LowerBounds)*1e-6;
gradrNum = zeros(size(gradrAna));

for iParam = 1:numel(x0)
    Step = steps(iParam);
    x1 = x0;
    x1(iParam) = x1(iParam) + Step;

    r1 = Motor.response_function(x1);
    gradrNum(:, iParam) = (r1-r0)/Step;
    iParam
end
%%
e_rel = 1e-3;
e_abs = 1e-3;

err_responses = abs(gradrNum-gradrAna)./(max(abs(gradrAna*e_rel), e_abs*ones(size(gradrAna))));

maxErr = max(err_responses, [], 'all')

indicesFail = find(err_responses>1);
valuesAana = gradrAna(indicesFail);
valuesAnum = gradrNum(indicesFail);

assert(maxErr<1, "Error norm must be smaller than one")


%% Numerical tests for derivatives: scaled objectives
x0norm = (x0opt-Motor.LowerBounds)./(Motor.UpperBounds-Motor.LowerBounds);

[f0, gradfAna] = Motor.objective_function(x0norm);

gradfAna = full(gradfAna);

Step = 1e-4;
gradfNum = zeros(size(gradfAna));

for iParam = 1:numel(x0)
    x1norm = x0norm;
    x1norm(iParam) = x1norm(iParam) + Step;

    f1 = Motor.objective_function(x1norm);
    gradfNum(iParam) = (f1-f0)/Step;
    iParam
end
%%
e_rel = 1e-2;
e_abs = 1e-3;

err_objectives = abs(gradfNum-gradfAna)./(max(abs(gradfAna*e_rel), e_abs*ones(size(gradfAna))));

maxErr = max(err_objectives, [], 'all')

indicesFail = find(err_objectives>1);
valuesAana = gradfAna(indicesFail);
valuesAnum = gradfNum(indicesFail);

assert(maxErr<1, "Error norm must be smaller than one")



%% Numerical tests for derivatives: scaled constraints
x0norm = (x0opt-Motor.LowerBounds)./(Motor.UpperBounds-Motor.LowerBounds);

[c0, ceq, gradcAna, gradceq] = Motor.constraint_function(x0norm);

gradcAna = full(gradcAna);

Step = 1e-4;
gradcNum = zeros(size(gradcAna));

for iParam = 1:numel(x0)
    x1norm = x0norm;
    x1norm(iParam) = x1norm(iParam) + Step;

    c1 = Motor.constraint_function(x1norm);
    gradcNum(iParam, :) = (c1-c0)/Step;
    iParam
end
%%
e_rel = 1e-2;
e_abs = 1e-2;

err_constraints = abs(gradcNum-gradcAna)./(max(abs(gradcAna*e_rel), e_abs*ones(size(gradcAna))));

maxErr = max(err_constraints, [], 'all')

indicesFail = find(err_constraints>1);
valuesAana = gradcAna(indicesFail);
valuesAnum = gradcNum(indicesFail);

assert(maxErr<1, "Error norm must be smaller than one")



% %% More delicate tests
% rng(42);
% x0 = x0opt;
% y0 = rand(Motor.NumberDOF, 1);
% Motor.optimizationUpdate(x0);
% [Knonlin, Klin] = Motor.StiffnessMatrix(0, y0);
% [Fnonlin, Flin] = Motor.ForceVector(0, y0);
% e0 = (Knonlin + Klin)*y0 + Fnonlin + Flin;
% 
% dedx_ana = Motor.partial_e_partial_x(0, x0, y0);
% dedx_num = zeros(size(dedx_ana));
% 
% steps = (Motor.UpperBounds - Motor.LowerBounds)*1e-5;
% 
% for iParam = 1:5%numel(x0)
%     Step = steps(iParam);
%     x1 = x0;
%     x1(iParam) = x1(iParam) + Step;
%     Motor.optimizationUpdate(x1);
%     [Knonlin, Klin] = Motor.StiffnessMatrix(0, y0);
%     [Fnonlin, Flin] = Motor.ForceVector(0, y0);
%     e1 = (Knonlin + Klin)*y0 + Fnonlin + Flin;
% 
%     dedx_num(:, iParam) = (e1-e0)/Step;
% end
