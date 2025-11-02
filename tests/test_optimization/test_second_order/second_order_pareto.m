clc; clear all; close all;
restoredefaultpath

addpath(genpath("../../../"));

%%
[srfRotor, regionsRotor, boundariesRotor, paramsRotor, magRotor] = GEO_IPMrotor_V_1(MA=150, POLES=4, preview=false);
% Discretization
Rotor = IGA_RegionMagnetic_OPT_2nd([4, 4], [2,2], 0.035);
Rotor.importSurface(srfRotor, regionsRotor, boundariesRotor);
% Materials
Rotor.resetMaterials();
RotorCore = MAT_M27_2nd(Rotor, 1);
RotorAir = MAT_Air_2nd(Rotor, 2);
RotorMagnet1 = MAT_Magnet_OPT_2nd(Rotor, 3, magRotor(1), "Remanence", 1, "AngleFunction", @(x)(pi/2-deg2rad(x/2)+pi/4), "AngleParameter", "MA");
RotorMagnet2 = MAT_Magnet_OPT_2nd(Rotor, 4, magRotor(2), "Remanence", 1, "AngleFunction", @(x)(-pi/2+deg2rad(x/2)+pi/4), "AngleParameter", "MA");
% Boundary Conditions
Rotor.resetBoundaryConditions()
IGA_BCdirichlet(Rotor, 1);
IGA_BCantiPeriodic(Rotor, 3, 4);

%% Stator
[srfStator, regionsStator, boundariesStator, paramsStator] = GEO_DISstator_2(preview=false);
% Discretization
Stator = IGA_RegionMagnetic_OPT_2nd([3, 3], [2,2], 0.035);
Stator.importSurface(srfStator, regionsStator, boundariesStator);
% Materials
Stator.resetMaterials();
StatorCore = MAT_M27_2nd(Stator, 1);
StatorAir = MAT_Air_2nd(Stator, 2);
StatorWindings = MAT_Copper_2nd(Stator, 3:14);
%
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

nharm = 26;
mult = paramsRotor.POLES;
% Sinus and Cosinus values: 2, 6, 10, 14, ...
SinValues = mult/2:mult:mult*nharm;
CosValues = mult/2:mult:mult*nharm;
Coupling.setHarmonics("manual", "SinValues", SinValues,"CosValues", CosValues);

%%
Rotor.resetOptimizationResponses();
Rotor.resetOptimizationParameters();
Rotor.addOptimizationResponse("Torque");

% RotorCore.addOptimizationResponse("Cost");
% RotorMagnet1.addOptimizationResponse("Cost");
% RotorMagnet2.addOptimizationResponse("Cost");
RotorMagnet1.addOptimizationResponse("Area");
RotorMagnet2.addOptimizationResponse("Area");

Rotor.addOptimizationResponse("SurfaceSmoothness");
Rotor.addOptimizationResponse("Cost");
Rotor.addGeometryConstraintFunction("RotorConstraints", @GEO_IPMrotor_V_1_constr);

Rotor.addOptimizationParameter("DMAG", 30e-3, 20e-3, 40e-3);
Rotor.addOptimizationParameter("DSLIT5", 1e-3, 0.5e-3, 6e-3);
Rotor.addOptimizationParameter("DSLIT6", 2e-3, 1.5e-3, 8e-3);
Rotor.addOptimizationParameter("LSLIT1", 6.4e-3, 1e-3, 8e-3);
Rotor.addOptimizationParameter("LSLIT2", 4.3e-3, 1e-3, 8e-3);
Rotor.addOptimizationParameter("MH", 4e-3, 1.5e-3, 10e-3);
Rotor.addOptimizationParameter("MW", 22e-3, 10e-3, 27e-3);
Rotor.addOptimizationParameter("MA", 150, 100, 160);
Rotor.addOptimizationParameter("RA1", 144, 130, 170);
Rotor.addOptimizationParameter("RA2", 166, 150, 179);
Rotor.addOptimizationParameter("RS", 1e-3, 1e-3, 4e-3);

Rotor.addOptimizationParameter("RW2", 1e-3, 5e-4, 4e-3);
Rotor.addOptimizationParameter("RW3", 1e-3, 5e-4, 4e-3);
Rotor.addOptimizationParameter("RW4", 1e-3, 5e-4, 2e-3);
Rotor.addOptimizationParameter("RW5", 1e-3, 5e-4, 2e-3);
Rotor.addOptimizationParameter("WMAG", 4e-3, 3e-3, 8e-3);

optiPoints =    {367, 368, 369, 370, 371, 372, 373, 374, 375, 376, 354, 394, 395, 396, 397, 392, 403, 404, 405, 406, 407, 408, 409, 410, 411, 412, 413, 331, 334};
optiPointsSym = {246, 247, 248, 249, 250, 251, 252, 253, 254, 255, 233, 273, 274, 275, 276, 271, 284, 285, 286, 287, 288, 289, 290, 291, 292, 293, 294, 282, 333};

for iPoint = 1:numel(optiPoints)
    Rotor.addOptimizationControlPointOffset("CP"+num2str(iPoint), [optiPoints{iPoint}, optiPointsSym{iPoint}],"r", 0, -1.5e-3, 0)
end

% optiPoints =    cell2mat({388, 410:420, 398, 438:445, 436, 455:465, 375, 378});
% optiPointsSym = cell2mat({255, 277:287, 265, 305:312, 303, 324:334, 322, 377});
% 
% for iPoint = 1:numel(optiPoints)
%     Rotor.addOptimizationControlPointOffset("CP"+num2str(iPoint), [optiPoints(iPoint), optiPointsSym(iPoint)],"r", 0, -2e-3, 0)
% end
% lastPoint = numel(optiPoints)+1;
% Rotor.addOptimizationControlPointOffset("CP"+lastPoint, [392, 259], "r", 0, -1.5e-4, 0);

%%
Stator.resetOptimizationResponses();
Stator.resetOptimizationParameters();

Stator.addOptimizationResponse("Torque");

Stator.addOptimizationParameter("Phase0", 0, -deg2rad(20), deg2rad(20));

Rotor.setGeometryFunction(@GEO_IPMrotor_V_1);

Coupling.resetOptimizationResponses();
Coupling.addOptimizationResponse("Torque");
Coupling.addOptimizationResponse("TorqueSTD");
Coupling.addOptimizationResponse("TorqueMEAN");

%%
% Motor = PMSM_MotorClass_OPT(Rotor, Stator, Coupling);

OptimizationHistory = load("plots/SecondOrderMonotone/OptimizationHistory.mat").OptimizationHistory;
x_init = vertcat(OptimizationHistory(end).Parameters.Value);

% for meanTorque = 0.565:-0.01:0.45
for meanTorque = 0.585:0.01:0.7

    Motor = PMSM_MotorClass_OPT_2nd(Rotor, Stator, Coupling);
    Motor.OptimizationAngles = deg2rad([0:1:29]);
    Motor.NewtonTolerance = 1e-16;
    
    %%
    Motor.resetOptimizationConstraints();
    Motor.resetOptimizationObjectives();
    
    % Motor.addOptimizationObjective("Area", 10000);
    Motor.addOptimizationObjective("Cost", 1);
    Motor.addOptimizationObjective("TorqueSTD", 100);
    Motor.addOptimizationObjective("SurfaceSmoothness", 1e4); % theo
    % Motor.addOptimizationObjective("SurfaceSmoothness", 1e3);
    
    Motor.addOptimizationConstraint("TorqueMEAN", ">", meanTorque, 100);
    % Motor.addOptimizationConstraint("TorqueMEAN", ">", 2.3/4);
    
    Motor.addOptimizationConstraint("RotorConstraints1", "<", 0)
    Motor.addOptimizationConstraint("RotorConstraints2", "<", 0)
    Motor.addOptimizationConstraint("RotorConstraints3", "<", 0)
    Motor.addOptimizationConstraint("RotorConstraints4", "<", 0)
    Motor.addOptimizationConstraint("RotorConstraints5", "<", 0)
    Motor.addOptimizationConstraint("RotorConstraints6", "<", 0)
    Motor.addOptimizationConstraint("RotorConstraints7", "<", 0)
    Motor.addOptimizationConstraint("RotorConstraints8", "<", 0)
    Motor.addOptimizationConstraint("RotorConstraints9", "<", 0)
    
    %%
    opts.OptimalityTolerance = 1e-3;
    opts.StepTolerance = 1e-5;
    opts.ConstraintTolerance = 1e-6;
    opts.InitBarrierParam = 1e-5;
    opts.BarrierParamUpdate = 'monotone';
    
    x_init = Motor.optimize(x_init, opts);
end
