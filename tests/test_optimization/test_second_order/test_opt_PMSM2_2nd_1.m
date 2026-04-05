clc; clear all; close all;
restoredefaultpath

addpath(genpath("../../../"));

%%
[srfRotor, regionsRotor, boundariesRotor, paramsRotor, magRotor] = GEO_IPMrotor_V_1(MA=150, POLES=4, preview=false);
% Discretization
Rotor = IGA_RegionMagnetic_OPT_2nd([4, 4], [2, 2], 1, "Symmetry", 4);
Rotor.importSurface(srfRotor, regionsRotor, boundariesRotor);
% Materials
Rotor.resetMaterials();
RotorCore = MAT_M27(Rotor, 1);
RotorAir = MAT_Air(Rotor, 2);
RotorMagnet1 = MAT_Magnetic_OPT_2nd(Rotor, 3, "MagnetizationDirection", magRotor(1), "Remanence", 1, "MagnetizationFunction", @(x)(pi/2-deg2rad(x/2)+pi/4), "MagnetizationParameter", "MA");
RotorMagnet2 = MAT_Magnetic_OPT_2nd(Rotor, 4, "MagnetizationDirection", magRotor(2), "Remanence", 1, "MagnetizationFunction", @(x)(-pi/2+deg2rad(x/2)+pi/4), "MagnetizationParameter", "MA");

% Boundary Conditions
Rotor.resetBoundaryConditions()
IGA_BCdirichlet(Rotor, 1);
IGA_BCantiPeriodic(Rotor, 3, 4);

%% Stator
[srfStator, regionsStator, boundariesStator, paramsStator] = GEO_DISstator_2(preview=false);
% Discretization
Stator = IGA_RegionMagnetic_OPT_2nd([3, 3], [2,2], 1, "Symmetry", 4);
Stator.importSurface(srfStator, regionsStator, boundariesStator);
% Materials
Stator.resetMaterials();
StatorCore = MAT_M27(Stator, 1);
StatorAir = MAT_Air(Stator, 2);
StatorWindings = MAT_Copper(Stator, 3:14);

Stator.resetBoundaryConditions()
IGA_BCdirichlet(Stator, 1);
IGA_BCantiPeriodic(Stator, 3, 4);

%%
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
PhaseU = EXC_CurrentSine_OPT_2nd(StatorWindings, phaseDefU, I0, pp, 0, phase0, "NumberWindings", nWind);
PhaseV = EXC_CurrentSine_OPT_2nd(StatorWindings, phaseDefV, I0, pp, -2/3*pi, phase0, "NumberWindings", nWind);
PhaseW = EXC_CurrentSine_OPT_2nd(StatorWindings, phaseDefW, I0, pp, 2/3*pi, phase0, "NumberWindings", nWind);

%% Coupling
Coupling = CPL_HarmonicMortaring_OPT_2nd(Rotor, 2, Stator, 2);
Coupling.setHarmonics("automatic", "SymmetryType", "antiperiodic")

%%
Rotor.resetOptimizationResponses();
Rotor.resetOptimizationParameters();
Rotor.addOptimizationResponse("Torque");

Rotor.addOptimizationResponse("Cost");

% Rotor.addGeometryConstraintFunction("RotorConstraints", @GEO_IPMrotor_V_1_constr);

Rotor.addOptimizationParameter("MW", 22e-3, 10e-3, 27e-3);
Rotor.addOptimizationParameter("MA", 150, 100, 160);
Rotor.addOptimizationParameter("RA1", 144, 130, 170);


%%
Stator.resetOptimizationResponses();
Stator.resetOptimizationParameters();

Stator.addOptimizationParameter("Phase0", 0, -deg2rad(20), deg2rad(20));
% Stator.addOptimizationParameter("IApp", 3, 2.8, 3.2);

Stator.addOptimizationResponse("Torque");

Rotor.setGeometryFunction(@GEO_IPMrotor_V_1);

Coupling.resetOptimizationResponses();
Coupling.addOptimizationResponse("Torque");
Coupling.addOptimizationResponse("TorqueSTD");
Coupling.addOptimizationResponse("TorqueMEAN");

%%
Motor = OPT_System_2nd();
Motor.addElement(Rotor);
Motor.addElement(Stator);
Motor.addElement(Coupling);

Motor.NewtonTolerance = 1e-16;

%%
Motor.resetOptimizationConstraints();
Motor.resetOptimizationObjectives();

Motor.addOptimizationObjective("TorqueMEAN", -1);

%%
% xopt = Motor.optimize();
% x0 = xopt;
x0 = vertcat(Motor.OptimizationParameters.Init);
% x0 = [0.020; 140; 150; 0.2];

%% Checking responses
[r0, gradrAna] = Motor.response_function(x0);

gradrAna = full(gradrAna);
%%
gradrNum = zeros(size(gradrAna));

steps = (Motor.UpperBounds - Motor.LowerBounds)*1e-5;
for iParam = 1:numel(x0)
    Step = steps(iParam);
    x1 = x0;
    x1(iParam) = x1(iParam) + Step;

    r1 = Motor.response_function(x1);
    gradrNum(:, iParam) = (r1-r0)/Step;
    iParam
end
%%
e_rel = 1e-4;
e_abs = 1e-3;

err_responses = abs(gradrNum-gradrAna)./(max(abs(gradrAna*e_rel), e_abs*ones(size(gradrAna))));

maxErr = max(err_responses, [], 'all')

indicesFail = find(err_responses>1);
valuesAana = gradrAna(indicesFail);
valuesAnum = gradrNum(indicesFail);

assert(maxErr<1, "Error norm must be smaller than one")

%% Checking responses second order
H_ana = Motor.hessian_responses(x0);
[r0, gradr0] = Motor.response_function(x0);
gradr0 = full(gradr0);

%%
steps = (Motor.UpperBounds - Motor.LowerBounds)*1e-5;

H_num = zeros(size(H_ana));

for iParam = 1:numel(x0)
    Step = steps(iParam);
    x1 = x0;
    x1(iParam) = x1(iParam) + Step;

    [asdf, gradr1] = Motor.response_function(x1);
    H_num(:, iParam, :) = (gradr1-gradr0)/Step;
    iParam
end
%%
test_ind = 1;
Hana = full(squeeze(H_ana(test_ind,:,:)));
Hnum = full(squeeze(H_num(test_ind,:,:)));

% %%
e_rel = 1e-2;
e_abs = 1e-2;

err_responses = abs(Hnum-Hana)./(max(abs(Hana*e_rel), e_abs*ones(size(Hana))));
err_responsesTr = abs(Hnum'-Hana)./(max(abs(Hana*e_rel), e_abs*ones(size(Hana))));
err_responses = min(err_responses, err_responsesTr);

maxErr = max(err_responses, [], 'all')

indicesFail = find(err_responses>1);
valuesAana = Hana(indicesFail);
valuesAnum = Hnum(indicesFail);

assert(maxErr<1, "Error norm must be smaller than one")