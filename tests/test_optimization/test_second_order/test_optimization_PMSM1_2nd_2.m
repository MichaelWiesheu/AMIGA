clc; clear all; close all;
restoredefaultpath;

warning('off', 'nrbderiv:SecondDerivative');
warning('off', 'geopdes:nrbmultipatch');

addpath(genpath("../../../../GeoPDEs"))
addpath(genpath("../../../../MatlabIGA"))

%% Rotor
% Geometry
[srfRotor, regionsRotor, boundariesRotor, paramsRotor, mag] = GEO_IPMrotor_I_1(preview=false);
% Discretization
Rotor = IGA_RegionMagnetic_OPT_2nd([3, 3], [2,2], 0.1);
Rotor.importSurface(srfRotor, regionsRotor, boundariesRotor);
% Materials
Rotor.resetMaterials();
RotorCore = MAT_M27_2nd(Rotor, 1); %MAT_Magnetic_OPT(Rotor, 1, "FEMMname", "M-27", PlotColor=[0.9,0.9,0.9]);
% RotorCore = MAT_Magnetic_OPT_2nd(Rotor, 1, "FEMMname", "M-27");
RotorAir = MAT_Air_2nd(Rotor, 2);
RotorMagnet = MAT_Magnet_OPT_2nd(Rotor, 3, mag, "Remanence", 1.4);
% RotorMagnet = MAT_Air_2nd(Rotor,3);
% Boundary Conditions
Rotor.resetBoundaryConditions()
RotorBCdirichlet = IGA_BCdirichlet(Rotor, 1);
RotorBCap = IGA_BCantiPeriodic(Rotor, 3, 4);

%% Stator
% Geometry
[srfStator, regionsStator, boundariesStator, paramsStator] = GEO_DISstator_3("preview", false, ...
    "Symmetry", 6, "SLOTS", 36, ...
    "HSO", 0.64e-3, "HY", 8.25e-3, ...
    "RAG", 44.5e-3, "SRI", 45e-3, "SRO", 67.5e-3, ...
    "SR1", 1.2e-3, "WSO", 2.3e-3, "WT", 4e-3, "LumpWindings", false);
% Discretization
Stator = IGA_RegionMagnetic_OPT_2nd([3, 3], [2,2], 0.1);
Stator.importSurface(srfStator, regionsStator, boundariesStator);
% Materials
StatorCore = MAT_M27_2nd(Stator, 1);
StatorAir = MAT_Air_2nd(Stator, 2);
StatorWindings = MAT_Copper_2nd(Stator, 3:14);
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
PhaseU = IGA_EXCcurrentSine_OPT_2nd(StatorWindings, phaseDefU, I0, pp,  0, phase0, "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("9c"));
PhaseV = IGA_EXCcurrentSine_OPT_2nd(StatorWindings, phaseDefV, I0, pp, -2/3*pi, phase0, "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("4d"));
PhaseW = IGA_EXCcurrentSine_OPT_2nd(StatorWindings, phaseDefW, I0, pp,  2/3*pi, phase0, "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("1c"));

%% Coupling
Coupling = IGA_HarmonicMortaring_OPT_2nd(Rotor, 2, Stator, 2);
nharm = 15;
mult = 6;
CosValues = 3:mult:mult*nharm/2;
SinValues = 3:mult:mult*nharm/2;
Coupling.setHarmonics(SinValues, CosValues);

%%
Rotor.resetOptimizationResponses();
Rotor.resetOptimizationParameters();
Rotor.addOptimizationResponse("Torque");
RotorCore.addOptimizationResponse("Cost");
RotorMagnet.addOptimizationResponse("Cost");
Rotor.addOptimizationResponse("SurfaceSmoothness");

Rotor.addOptimizationParameter("MH", 7e-3, 3e-3, 10e-3);
Rotor.addOptimizationParameter("MAG", 7e-3, 6e-3, 15e-3);
Rotor.addOptimizationParameter("MW", 19e-3, 7e-3, 23e-3);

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

Stator.resetOptimizationResponses();
Stator.resetOptimizationParameters();
% Stator.addOptimizationResponse("Cost");
Stator.addOptimizationResponse("Torque");

Stator.addOptimizationParameter("Phase0", 0, -deg2rad(20), deg2rad(20));
Stator.addOptimizationParameter("IApp", 10, 8, 11);

Rotor.setGeometryFunction(@GEO_IPMrotor_I_1);

Coupling.resetOptimizationResponses();
Coupling.addOptimizationResponse("Torque");
Coupling.addOptimizationResponse("TorqueSTD");
Coupling.addOptimizationResponse("TorqueMEAN");

%%
Motor = IGA_MotorClass_OPT_2nd(Rotor, Stator, Coupling);
Motor.OptimizationAngles = deg2rad([0:5:15]);

Motor.NewtonTolerance = 1e-16;

%%
Motor.resetOptimizationConstraints();
Motor.resetOptimizationObjectives();

Motor.addOptimizationObjective("Cost", 1);
Motor.addOptimizationObjective("SurfaceSmoothness", 1);

Motor.addOptimizationObjective("TorqueSTD", 20);
Motor.addOptimizationConstraint("TorqueMEAN", ">", 1.5, 100);

%%
x0 = vertcat(Motor.OptimizationParameters.Init);

xnorm = (x0 - Motor.LowerBounds)./(Motor.UpperBounds - Motor.LowerBounds);

a = Motor.response_function(x0);
% v = Motor.objective_function(xnorm);

%%
options.MaxIterations = 3;
x0opt = Motor.optimize([], options);
x0 = x0opt;

%% Checking responses
Coupling.setRotationAngle(deg2rad(10));
H_ana = Motor.hessian_responses(x0);
[r0, gradr0] = Motor.response_function(x0);
gradr0 = full(gradr0);

%%
steps = (Motor.UpperBounds - Motor.LowerBounds)*1e-4;

H_num = zeros(size(H_ana));

for iParam = 1:numel(x0)
    Step = steps(iParam);
    x1 = x0;
    x1(iParam) = x1(iParam) + Step;

    [~, gradr1] = Motor.response_function(x1);
    H_num(:, iParam, :) = (gradr1-gradr0)/Step;
    iParam
end
%%
test_ind = 4;
Hana = full(squeeze(H_ana(test_ind,:,:)));
Hnum = full(squeeze(H_num(test_ind,:,:)));

%%
e_rel = 0.01;
e_abs = 1e2;

err_responses = abs(Hnum-Hana)./(max(abs(Hana*e_rel), e_abs*ones(size(Hana))));

maxErr = max(err_responses, [], 'all')

indicesFail = find(err_responses>1);
valuesAana = Hana(indicesFail);
valuesAnum = Hnum(indicesFail);

assert(maxErr<1, "Error norm must be smaller than one")


%% Checking scaled objective function
x0norm = (vertcat(Motor.OptimizationParameters.Init)-Motor.LowerBounds)./(Motor.UpperBounds-Motor.LowerBounds);

[f0, gradf0] = Motor.objective_function(x0norm);

lambda.ineqnonlin = zeros(Motor.NumberOptimizationConstraints, 1);
tic
H_ana = Motor.hessian_objectives(x0norm, lambda);
toc
%%
H_num = zeros(size(H_ana));
Step = 1e-7;

for iParam = 1:numel(x0norm)
    Step = steps(iParam);
    x1norm = x0norm;
    x1norm(iParam) = x1norm(iParam) + Step;
    
    [~, gradf1] = Motor.objective_function(x1norm);
    H_num(:, iParam) = (gradf1-gradf0)'/Step;
    iParam
end

%%
e_rel = 1e-4;
e_abs = 1e-2;

err_responses = abs(H_num-H_ana)./(max(abs(H_ana*e_rel), e_abs*ones(size(H_ana))));

maxErr = max(err_responses, [], 'all')

indicesFail = find(err_responses>1);
valuesAana = H_ana(indicesFail);
valuesAnum = H_num(indicesFail);

assert(maxErr<1, "Error norm must be smaller than one")
