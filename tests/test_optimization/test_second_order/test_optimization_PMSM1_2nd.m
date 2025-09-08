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


Rotor.addOptimizationParameter("MH", 7e-3, 3e-3, 10e-3);
Rotor.addOptimizationParameter("MAG", 7e-3, 6e-3, 15e-3);
Rotor.addOptimizationParameter("MW", 19e-3, 7e-3, 23e-3);

Rotor.addOptimizationControlPointOffset("CP1", [146, 94], "r", 0, -1e-3, 0);
Rotor.addOptimizationControlPointOffset("CP2", [147, 95], "r", 0, -1e-3, 0);
% Rotor.addOptimizationControlPointOffset("CP3", [148, 96], "r", 0, -1e-3, 0);
% Rotor.addOptimizationControlPointOffset("CP4", [140,142,130,90,100,98], "r", 0, -1e-3, 0);
% Rotor.addOptimizationControlPointOffset("CP5", [135, 107], "r", 0, -1e-3, 0);
% Rotor.addOptimizationControlPointOffset("CP6", [136, 108], "r", 0, -1e-3, 0);
% Rotor.addOptimizationControlPointOffset("CP7", [137, 109], "r", 0, -1e-3, 0);
% Rotor.addOptimizationControlPointOffset("CP8", [138, 110], "r", 0, -1e-3, 0);
% Rotor.addOptimizationControlPointOffset("CP9", [112, 102], "r", 0, -1e-3, 0);
% Rotor.addOptimizationControlPointOffset("CP10", [128, 121], "r", 0, -1e-3, 0);
% Rotor.addOptimizationControlPointOffset("CP11", [127, 122], "r", 0, -1e-3, 0);
% Rotor.addOptimizationControlPointOffset("CP12", [126, 123], "r", 0, -1e-3, 0);
% Rotor.addOptimizationControlPointOffset("CP13", [125, 124], "r", 0, -1e-3, 0);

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
Motor = OPT_System_2nd();
Motor.addElement(Rotor);
Motor.addElement(Stator);
Motor.addElement(Coupling);

Motor.NewtonTolerance = 1e-16;

% Motor = IGA_MotorClass_OPT_2nd(Rotor, Stator);
% Motor.setCoupling(Coupling);
% Motor.OptimizationAngles = deg2rad([0,5]);

%%
Motor.resetOptimizationConstraints();
Motor.resetOptimizationObjectives();

Motor.addOptimizationObjective("Cost", 0.1);
Motor.addOptimizationObjective("TorqueSTD", 20);

Motor.addOptimizationConstraint("TorqueMEAN", ">", 1.5, 100);

%%
x0 = vertcat(Motor.OptimizationParameters.Init);
x0(1) = x0(1) /2;
x0(2) = 0.008;
x0(3) = 0.021;
x0(4) = -1e-3;
x0(6) = 20;
x0(7) = 0.1;

%% Checking responses
Coupling.setRotationAngle(deg2rad(10));
H_ana = Motor.hessian_responses(x0);
[r0, gradr0] = Motor.response_function(x0);
gradr0 = full(gradr0);
% test_ind = 3;
% Hana = full(squeeze(H_ana(test_ind,:,:)));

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
e_rel = 0.1;
e_abs = 1e2;

err_responses = abs(H_num-H_ana)./(max(abs(H_ana*e_rel), e_abs*ones(size(H_ana))));

maxErr = max(err_responses, [], 'all')

indicesFail = find(err_responses>1);
valuesAana = H_ana(indicesFail);
valuesAnum = H_num(indicesFail);

assert(maxErr<1, "Error norm must be smaller than one")


%%
% test_ind = 1;
% Hana = full(squeeze(H_ana(test_ind,:,:)));
% Hnum = full(squeeze(H_num(test_ind,:,:)));

%%

% e_rel = 0.1;
% e_abs = 1e2;
% 
% err_responses = abs(Hnum-Hana)./(max(abs(Hana*e_rel), e_abs*ones(size(Hana))));
% 
% maxErr = max(err_responses, [], 'all')
% 
% indicesFail = find(err_responses>1);
% valuesAana = Hana(indicesFail);
% valuesAnum = Hnum(indicesFail);
% 
% assert(maxErr<1, "Error norm must be smaller than one")

%% test Lyy
rng(42)
y0 = rand(Motor.NumberDOF, 1);
z = rand(Motor.NumberDOF, Motor.NumberOptimizationResponses);
t = 0;
x0 = vertcat(Motor.OptimizationParameters.Init);
[Knonlin, Klin] = Motor.StiffnessMatrix(t, y0);
J = Klin + Knonlin + Motor.JacobianMatrix(t, y0);
Ly0 = Motor.partial_r_partial_y(t, x0, y0) + z'*J;

Lyy_ana = double(Motor.function_Lyy(t, x0, y0, z));
Lyy_num = zeros(size(Lyy_ana));
%%
Step = 1e-6;
progressbar("Lyy start");
for iDof = 1:Motor.NumberDOF
    y1 = y0;
    y1(iDof) = y1(iDof) + Step;
    Knonlin = Motor.StiffnessMatrix(t, y1);
    J = Klin + Knonlin + Motor.JacobianMatrix(t, y1);
    Ly1 = Motor.partial_r_partial_y(t, x0, y1) + z'*J;
    Lyy_num(:,iDof, :) = (Ly1 - Ly0)'/Step;
    progressbar(iDof/Motor.NumberDOF);
end
progressbar("Lyy done");

%%
test_ind = 1;
Lyyana = full(squeeze(Lyy_ana(:,:, test_ind)));
Lyynum = full(squeeze(Lyy_num(:,:, test_ind)));

e_rel = 0.07;
e_abs = 0.5;

err_responses = abs(Lyynum-Lyyana)./(max(abs(Lyyana*e_rel), e_abs*ones(size(Lyyana))));

maxErr = max(err_responses, [], 'all')

indicesFail = find(err_responses>1);
valuesAana = Lyyana(indicesFail);
valuesAnum = Lyynum(indicesFail);

assert(maxErr<1, "Error norm must be smaller than one")

%% Test Lxy
rng(42)
y0 = rand(Motor.NumberDOF, 1);
z = rand(Motor.NumberDOF, Motor.NumberOptimizationResponses);
t = 0;
x0 = vertcat(Motor.OptimizationParameters.Init);
x0(1) = x0(1)/2;
Motor.optimizationUpdate(x0);

[Knonlin, Klin] = Motor.StiffnessMatrix(t, y0);
J = Klin + Knonlin + Motor.JacobianMatrix(t, y0);

Ly0 = Motor.partial_r_partial_y(t, x0, y0) + z'*J;

Lxy_ana = double(Motor.function_Lxy(t, x0, y0, z));
Lxy_num = zeros(size(Lxy_ana));

%%
steps = (Motor.UpperBounds - Motor.LowerBounds)*1e-4;
progressbar("Lxy start");
for iParam = 1:Motor.NumberOptimizationParameters
    x1 = x0;
    Step = steps(iParam);
    x1(iParam) = x1(iParam) + Step;

    Motor.optimizationUpdate(x1);
    
    [Knonlin, Klin] = Motor.StiffnessMatrix(t, y0);
    J = Klin + Knonlin + Motor.JacobianMatrix(t, y0);
    Ly1 = Motor.partial_r_partial_y(t, x1, y0) + z'*J;
    Lxy_num(iParam,:, :) = (Ly1 - Ly0)'/Step;
    progressbar(iParam/Motor.NumberOptimizationParameters);
end
progressbar("Lxy done");

%%
test_ind = 1;
Lxyana = full(squeeze(Lxy_ana(:,:, test_ind)));
Lxynum = full(squeeze(Lxy_num(:,:, test_ind)));

e_rel = 1e-2;
e_abs = 2e4;

err_responses = abs(Lxynum-Lxyana)./(max(abs(Lxyana*e_rel), e_abs*ones(size(Lxyana))));

maxErr = max(err_responses, [], 'all')

indicesFail = find(err_responses>1);
valuesAana = Lxyana(indicesFail);
valuesAnum = Lxynum(indicesFail);

assert(maxErr<1, "Error norm must be smaller than one")


%% Test Lxx

rng(42)
y0 = rand(Motor.NumberDOF, 1);
z = rand(Motor.NumberDOF, Motor.NumberOptimizationResponses);
t = 0;
x0 = vertcat(Motor.OptimizationParameters.Init);
x0(4) = -0.001;
x0(end-1) = 0;
x0(end) = 5;
Motor.optimizationUpdate(x0);

Lx0 = Motor.partial_r_partial_x(t, x0, y0) + z'*Motor.partial_e_partial_x(t, x0, y0);

Lxx_ana = double(Motor.function_Lxx(t, x0, y0, z));
Lxx_num = zeros(size(Lxx_ana));

%%
steps = (Motor.UpperBounds - Motor.LowerBounds)*1e-4;
progressbar("Lxx start");
for iParam = 1:Motor.NumberOptimizationParameters
    x1 = x0;
    Step = steps(iParam);
    x1(iParam) = x1(iParam) + Step;

    Motor.optimizationUpdate(x1);
    
    Lx1 = Motor.partial_r_partial_x(t, x1, y0) + z'*Motor.partial_e_partial_x(t, x1, y0);

    Lxx_num(iParam, :, :) = (Lx1 - Lx0)'/Step;
    progressbar(iParam/Motor.NumberOptimizationParameters);
end
progressbar("Lxx done");
%%

test_ind = 1;
% condMatrix = vertcat(Motor.UpperBounds-Motor.LowerBounds).*vertcat(Motor.UpperBounds-Motor.LowerBounds)';
Lxxana = full(squeeze(Lxx_ana(:,:, test_ind)));% .*condMatrix;
Lxxnum = full(squeeze(Lxx_num(:,:, test_ind)));% .*condMatrix;

e_rel = 1e-2;
e_abs = 2e4;

err_responses = abs(Lxxnum-Lxxana)./(max(abs(Lxxana*e_rel), e_abs*ones(size(Lxxana))));

maxErr = max(err_responses, [], 'all')

indicesFail = find(err_responses>1);
valuesAana = Lxxana(indicesFail);
valuesAnum = Lxxnum(indicesFail);

assert(maxErr<1, "Error norm must be smaller than one")