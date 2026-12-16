clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../"))

%% Mechanical 
% Geometry
[srfRotor, regionsRotor, boundariesRotor, paramsRotor] = GEO_SyRMrotor_2(preview=false, BN=5, WOB=1e-3, CW=2e-3, BW=2e-3);
% Discretization
RotorMech = IGA_RegionMechanical_OPT([4,4], [2,2], 0.1);
% RotorMech = IGA_RegionMechanical_OPT([2,2], [2,2], 0.1);
RotorMech.importSurface(srfRotor, regionsRotor, boundariesRotor);
% Materials
RotorMech.resetMaterials();
IronCore = MAT_Mechanical_OPT(RotorMech, 1, "PlotColor", [0.7,0.7,0.7], "ElasticityModulus", 210e9, "PoissonRatio", 0.278);
IronCore.setDensity(7800);
Air = MAT_Mechanical_OPT(RotorMech, 2, "PlotColor", TUDa_getColor("1a"), "ElasticityModulus", 100e6, "PoissonRatio", 0);
Air.setDensity(1e-9);
% Boundary Conditions
RotorMech.resetBoundaryConditions();
BCperiodicNormal = IGA_BCperiodicNormal(RotorMech, 4, 3);
BCdirichlet = IGA_BCnormal(RotorMech, 1);
% Excitations
IronCore.resetExcitations();
Air.resetExcitations();
n = 10000;
omega = 2*pi*n/60;
EXC_CentrifugalForce_OPT(IronCore, 1, omega);
EXC_CentrifugalForce_OPT(Air, 2, omega);
%%
RotorMech.resetOptimizationParameters();
RotorMech.addOptimizationParameter("WOB1", 1e-3, 1e-3, 3e-3, "NameMap", "WOB", "Index", 1);
RotorMech.addOptimizationParameter("WOB2", 1e-3, 1e-3, 3e-3, "NameMap", "WOB", "Index", 2);
RotorMech.addOptimizationParameter("WOB3", 1e-3, 1e-3, 3e-3, "NameMap", "WOB", "Index", 3);
RotorMech.addOptimizationParameter("WOB4", 1e-3, 1e-3, 3e-3, "NameMap", "WOB", "Index", 4);
RotorMech.addOptimizationParameter("WOB5", 1e-3, 1e-3, 3e-3, "NameMap", "WOB", "Index", 5);
RotorMech.addOptimizationParameter("CW1", 2e-3, 1e-3, 4e-3, "NameMap", "CW", "Index", 1);
RotorMech.addOptimizationParameter("CW2", 2e-3, 1e-3, 4e-3, "NameMap", "CW", "Index", 2);
RotorMech.addOptimizationParameter("CW3", 2e-3, 1e-3, 4e-3, "NameMap", "CW", "Index", 3);
RotorMech.addOptimizationParameter("CW4", 2e-3, 1e-3, 4e-3, "NameMap", "CW", "Index", 4);
RotorMech.addOptimizationParameter("CW5", 2e-3, 1e-3, 4e-3, "NameMap", "CW", "Index", 5);
RotorMech.addOptimizationParameter("BW1", 2e-3, 1e-3, 4e-3, "NameMap", "BW", "Index", 1);
RotorMech.addOptimizationParameter("BW2", 2e-3, 1e-3, 4e-3, "NameMap", "BW", "Index", 2);
RotorMech.addOptimizationParameter("BW3", 2e-3, 1e-3, 4e-3, "NameMap", "BW", "Index", 3);
RotorMech.addOptimizationParameter("BW4", 2e-3, 1e-3, 4e-3, "NameMap", "BW", "Index", 4);
RotorMech.addOptimizationParameter("BW5", 2e-3, 1e-3, 4e-3, "NameMap", "BW", "Index", 5);
RotorMech.addOptimizationParameter("R1_1", 5e-4, 3e-4, 1.5e-3, "NameMap", "R1", "Index", 1);
RotorMech.addOptimizationParameter("R1_2", 5e-4, 3e-4, 1.5e-3, "NameMap", "R1", "Index", 2);
RotorMech.addOptimizationParameter("R1_3", 5e-4, 3e-4, 1.5e-3, "NameMap", "R1", "Index", 3);
RotorMech.addOptimizationParameter("R1_4", 5e-4, 1e-4, 0.5e-3, "NameMap", "R1", "Index", 4);
RotorMech.addOptimizationParameter("R1_5", 5e-4, 1e-4, 0.5e-3, "NameMap", "R1", "Index", 5);
RotorMech.addOptimizationParameter("R2_1", 5e-4, 3e-4, 1.5e-3, "NameMap", "R2", "Index", 1);
RotorMech.addOptimizationParameter("R2_2", 5e-4, 3e-4, 1.5e-3, "NameMap", "R2", "Index", 2);
RotorMech.addOptimizationParameter("R2_3", 5e-4, 3e-4, 1.5e-3, "NameMap", "R2", "Index", 3);
RotorMech.addOptimizationParameter("R2_4", 5e-4, 1e-4, 0.5e-3, "NameMap", "R2", "Index", 4);
RotorMech.addOptimizationParameter("R2_5", 5e-4, 1e-4, 0.5e-3, "NameMap", "R2", "Index", 5);
RotorMech.addOptimizationParameter("AB1", 0.06, 0.055, 0.2, "NameMap", "AngleBarrier", "Index", 1);
RotorMech.addOptimizationParameter("AB2", 0.06, 0.055, 0.2, "NameMap", "AngleBarrier", "Index", 2);
RotorMech.addOptimizationParameter("AB3", 0.06, 0.055, 0.2, "NameMap", "AngleBarrier", "Index", 3);
RotorMech.addOptimizationParameter("AB4", 0.06, 0.055, 0.2, "NameMap", "AngleBarrier", "Index", 4);
RotorMech.addOptimizationParameter("AB5", 0.06, 0.055, 0.2, "NameMap", "AngleBarrier", "Index", 5);
RotorMech.addOptimizationParameter("AC1", 0.055, 0.03, 0.2, "NameMap", "AngleCarrier", "Index", 1);
RotorMech.addOptimizationParameter("AC2", 0.055, 0.03, 0.2, "NameMap", "AngleCarrier", "Index", 2);
RotorMech.addOptimizationParameter("AC3", 0.055, 0.03, 0.2, "NameMap", "AngleCarrier", "Index", 3);
RotorMech.addOptimizationParameter("AC4", 0.055, 0.03, 0.2, "NameMap", "AngleCarrier", "Index", 4);
RotorMech.addOptimizationParameter("AC5", 0.055, 0.03, 0.2, "NameMap", "AngleCarrier", "Index", 5);

RotorMech.addOptimizationControlPointOffsetRadius("CP", 0.05, 0, -4e-3, 0, "symmetric", true, "tol", 2e-4);

RotorMech.resetOptimizationResponses();
RotorMech.addOptimizationResponseStressNorm(200e6, 50);
RotorMech.addOptimizationResponse("Mass");

RotorMech.setGeometryFunction(@GEO_SyRMrotor_2, paramsRotor)

RotorMech.resetOptimizationObjectives();
RotorMech.resetOptimizationConstraints();
% RotorMech.addOptimizationConstraint("StressNorm", "<", 0.8);
RotorMech.addOptimizationObjective("StressNorm", 1);
RotorMech.addOptimizationObjective("Mass", 1);

%%
% x0 = vertcat(RotorMech.OptimizationParameters.Init);
% RotorMech.optimizationUpdate(x0);
%%
% x0 = x0+1e-5;
% opts.MaxIterations = 30;
% [f, gradf] = RotorMech.response_function(x0, 0);
% xopt = RotorMech.optimize([], opts);

%%
% RotorMech.optimizationUpdate(xopt);

%%
% [errAbs, errRel, r0, gradrAna, gradrNum] = RotorMech.checkResponses();

%% Magnetic
% Rotor
[srfRotor, regionsRotor, boundariesRotor, paramsRotor] = GEO_SyRMrotor_2("preview", false, "BN", 5, ...
    "WOB", 5e-4, "CW", 2e-3, "R1", 5e-4, "R2", 5e-4, ...
    "AngleBarrier", 0.06, "AngleCarrier", 0.055);
% Discretization
% Rotor = IGA_RegionMagnetic_OPT([3, 3], [2,2], 0.1);
Rotor = IGA_RegionMagnetic_OPT([4, 4], [2,2], 0.1);
Rotor.importSurface(srfRotor, regionsRotor, boundariesRotor);
% Materials
Rotor.resetMaterials();
RotorCore = MAT_Magnetic_OPT(Rotor, 1, "FEMMname", "M-27");
RotorAir = MAT_Air(Rotor, 2);
% Boundary Conditions
Rotor.resetBoundaryConditions()
RotorBCdirichlet = IGA_BCdirichlet(Rotor, 1);
RotorBCap = IGA_BCantiPeriodic(Rotor, 3, 4);
% Stator
[srfStator, regionsStator, boundariesStator, paramsStator] = GEO_CONstator_1("preview", false, "SLOTS", 24, "Symmetry", 4, ...
    "WT", 6e-3, "RAG", 50.5e-3, "SRI", 51e-3, "SRO", 85e-3, "HY", 12e-3);
% Discretization
% Stator = IGA_RegionMagnetic_OPT([2, 2], [2,2], 0.1);
Stator = IGA_RegionMagnetic_OPT([4, 4], [2,2], 0.1);
Stator.importSurface(srfStator, regionsStator, boundariesStator);
% Materials
StatorCore = MAT_Magnetic_OPT(Stator, 1, "FEMMname", "M-27");
StatorAir = MAT_Air(Stator, 2);
StatorWindings = MAT_Copper(Stator, 3:14);
% Boundary Conditions
Stator.resetBoundaryConditions()
IGA_BCdirichlet(Stator,1);
IGA_BCantiPeriodic(Stator, 3, 4);
% Excitations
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
I0 = 10;
pp = 2;

StatorWindings.resetExcitations();
PhaseU = EXC_CurrentSine_OPT(StatorWindings, phaseDefU, I0, pp,  0, phase0, "NumberWindings", nWind, "PlotColor", TUDa_getColor("9c"));
PhaseV = EXC_CurrentSine_OPT(StatorWindings, phaseDefV, I0, pp, -2/3*pi, phase0, "NumberWindings", nWind, "PlotColor", TUDa_getColor("4d"));
PhaseW = EXC_CurrentSine_OPT(StatorWindings, phaseDefW, I0, pp,  2/3*pi, phase0, "NumberWindings", nWind, "PlotColor", TUDa_getColor("1c"));
% Coupling
Coupling = CPL_HarmonicMortaring_OPT(Rotor, 2, Stator, 2);
Coupling.setHarmonics("automatic", "SymmetryType", "antiperiodic", "DofRatio", 0.4);

%% Optimization
Rotor.resetOptimizationParameters();
Rotor.addOptimizationParameter("WOB1", 1e-3, 1e-3, 3e-3, "NameMap", "WOB", "Index", 1);
Rotor.addOptimizationParameter("WOB2", 1e-3, 1e-3, 3e-3, "NameMap", "WOB", "Index", 2);
Rotor.addOptimizationParameter("WOB3", 1e-3, 1e-3, 3e-3, "NameMap", "WOB", "Index", 3);
Rotor.addOptimizationParameter("WOB4", 1e-3, 1e-3, 3e-3, "NameMap", "WOB", "Index", 4);
Rotor.addOptimizationParameter("WOB5", 1e-3, 1e-3, 3e-3, "NameMap", "WOB", "Index", 5);
Rotor.addOptimizationParameter("CW1", 2e-3, 1e-3, 4e-3, "NameMap", "CW", "Index", 1);
Rotor.addOptimizationParameter("CW2", 2e-3, 1e-3, 4e-3, "NameMap", "CW", "Index", 2);
Rotor.addOptimizationParameter("CW3", 2e-3, 1e-3, 4e-3, "NameMap", "CW", "Index", 3);
Rotor.addOptimizationParameter("CW4", 2e-3, 1e-3, 4e-3, "NameMap", "CW", "Index", 4);
Rotor.addOptimizationParameter("CW5", 2e-3, 1e-3, 4e-3, "NameMap", "CW", "Index", 5);
Rotor.addOptimizationParameter("BW1", 2e-3, 1e-3, 4e-3, "NameMap", "BW", "Index", 1);
Rotor.addOptimizationParameter("BW2", 2e-3, 1e-3, 4e-3, "NameMap", "BW", "Index", 2);
Rotor.addOptimizationParameter("BW3", 2e-3, 1e-3, 4e-3, "NameMap", "BW", "Index", 3);
Rotor.addOptimizationParameter("BW4", 2e-3, 1e-3, 4e-3, "NameMap", "BW", "Index", 4);
Rotor.addOptimizationParameter("BW5", 2e-3, 1e-3, 4e-3, "NameMap", "BW", "Index", 5);
Rotor.addOptimizationParameter("R1_1", 5e-4, 3e-4, 1.5e-3, "NameMap", "R1", "Index", 1);
Rotor.addOptimizationParameter("R1_2", 5e-4, 3e-4, 1.5e-3, "NameMap", "R1", "Index", 2);
Rotor.addOptimizationParameter("R1_3", 5e-4, 3e-4, 1.5e-3, "NameMap", "R1", "Index", 3);
Rotor.addOptimizationParameter("R1_4", 5e-4, 1e-4, 0.5e-3, "NameMap", "R1", "Index", 4);
Rotor.addOptimizationParameter("R1_5", 5e-4, 1e-4, 0.5e-3, "NameMap", "R1", "Index", 5);
Rotor.addOptimizationParameter("R2_1", 5e-4, 3e-4, 1.5e-3, "NameMap", "R2", "Index", 1);
Rotor.addOptimizationParameter("R2_2", 5e-4, 3e-4, 1.5e-3, "NameMap", "R2", "Index", 2);
Rotor.addOptimizationParameter("R2_3", 5e-4, 3e-4, 1.5e-3, "NameMap", "R2", "Index", 3);
Rotor.addOptimizationParameter("R2_4", 5e-4, 1e-4, 0.5e-3, "NameMap", "R2", "Index", 4);
Rotor.addOptimizationParameter("R2_5", 5e-4, 1e-4, 0.5e-3, "NameMap", "R2", "Index", 5);
Rotor.addOptimizationParameter("AB1", 0.06, 0.055, 0.2, "NameMap", "AngleBarrier", "Index", 1);
Rotor.addOptimizationParameter("AB2", 0.06, 0.055, 0.2, "NameMap", "AngleBarrier", "Index", 2);
Rotor.addOptimizationParameter("AB3", 0.06, 0.055, 0.2, "NameMap", "AngleBarrier", "Index", 3);
Rotor.addOptimizationParameter("AB4", 0.06, 0.055, 0.2, "NameMap", "AngleBarrier", "Index", 4);
Rotor.addOptimizationParameter("AB5", 0.06, 0.055, 0.2, "NameMap", "AngleBarrier", "Index", 5);
Rotor.addOptimizationParameter("AC1", 0.055, 0.03, 0.2, "NameMap", "AngleCarrier", "Index", 1);
Rotor.addOptimizationParameter("AC2", 0.055, 0.03, 0.2, "NameMap", "AngleCarrier", "Index", 2);
Rotor.addOptimizationParameter("AC3", 0.055, 0.03, 0.2, "NameMap", "AngleCarrier", "Index", 3);
Rotor.addOptimizationParameter("AC4", 0.055, 0.03, 0.2, "NameMap", "AngleCarrier", "Index", 4);
Rotor.addOptimizationParameter("AC5", 0.055, 0.03, 0.2, "NameMap", "AngleCarrier", "Index", 5);

% Rotor.addOptimizationControlPointOffset("CP1", [393, 555], "r", 0, -1e-3, 0);
Rotor.addOptimizationControlPointOffsetRadius("CP", 0.05, 0, -4e-3, 0, "symmetric", true, "tol", 2e-4);

Rotor.setGeometryFunction(@GEO_SyRMrotor_2, paramsRotor);


Coupling.resetOptimizationResponses();
Coupling.addOptimizationResponse("Torque");
Coupling.addOptimizationResponse("TorqueSTD");
Coupling.addOptimizationResponse("TorqueMEAN");

%%
Rotor.resetOptimizationResponses();
Rotor.addOptimizationResponse("Torque");
Rotor.addOptimizationResponse("SurfaceSmoothness");
Rotor.addGeometryConstraintFunction("GeometryConstraint", @GEO_SyRMrotor_2_constr);
%%

Stator.resetOptimizationResponses();
Stator.resetOptimizationParameters();
Stator.addOptimizationResponse("Torque");

Stator.addOptimizationParameter("Phase0", 0, -deg2rad(35), deg2rad(35));
Stator.addOptimizationParameter("IApp", 10, 8, 11);

%% Matrix System
Motor = PMSM_MotorClass_OPT(Rotor, Stator, Coupling);

% Motor.OptimizationAngles = deg2rad([0:3:27]);
Motor.OptimizationAngles = deg2rad([0:1:29]);

Motor.updateOptimizationParameters();
Motor.updateOptimizationResponses();

% Motor.addOptimizationObjective("TorqueSTD");

x0 = vertcat(Motor.OptimizationParameters.Init);

%%
% Torque0 = OPT_Scenario(Motor, "static", "time", 0, "DoPlotFunction", false);
% Torque0.addObjective("TorqueSTD", "Scaling", 5);
% Torque0.addObjective("SurfaceSmoothness", "Scaling", 2e4);
% Torque0.updateParameter("Phase0", "UpdateName", "P0");
% Torque0.updateParameter("IApp", "UpdateType", "fixed", "UpdateValue", 2.5);
% %
% Torque1 = OPT_Scenario(Motor, "static", "time", 0, "DoPlotFunction", false);
% Torque1.addObjective("TorqueSTD", "Scaling", 5);
% Torque1.addObjective("SurfaceSmoothness", "Scaling", 2e4);
% Torque1.updateParameter("Phase0", "UpdateName", "P1");
% Torque1.updateParameter("IApp", "UpdateType", "fixed", "UpdateValue", 5);
% Torque1.addObjective("TorqueMEAN", "Scaling", -5);

Torque2 = OPT_Scenario(Motor, "static", "time", 0, "DoPlotFunction", true);
Torque2.addObjective("TorqueSTD", "Scaling", 20);
Torque2.addObjective("SurfaceSmoothness", "Scaling", 2e4);
Torque2.updateParameter("Phase0", "UpdateName", "P2");
Torque2.updateParameter("IApp", "UpdateType", "fixed", "UpdateValue", 10);
% Torque2.addObjective("TorqueMEAN", "Scaling", -5);
Torque2.addConstraint("TorqueMEAN", ">", "RefValue", 2.8, "Scaling", 1e3);

Torque2.addConstraint("GeometryConstraint1", "<", "RefValue", 0, "Scaling", 1e3);
Torque2.addConstraint("GeometryConstraint2", "<", "RefValue", 0, "Scaling", 1e3);

%%
MechStability = OPT_Scenario(RotorMech, "static");
MechStability.addConstraint("StressNorm", "<", "RefValue", 1, "Scaling", 50);
MechStability.addObjective("Mass", "Scaling", 50);

%%
OptManager = OPT_Manager();
% OptManager.addScenario(Torque0);
% OptManager.addScenario(Torque1);
OptManager.addScenario(Torque2);
OptManager.addScenario(MechStability);

xopt = OptManager.optimize();

%%
angles = 0:30;
torques = zeros(size(angles));
y0 = zeros(Motor.NumberDOF, 1);
for iAngle = 1:numel(angles)
    angleRad = deg2rad(angles(iAngle));
    Motor.setRotationAngle(angleRad);
    y0 = Motor.solveStatic(angleRad, y0);
    torques(iAngle) = Coupling.Solution.Torque;
end
%%
% x0norm = (xopt - OptManager.Parameters.Min)./(OptManager.Parameters.Max - OptManager.Parameters.Min);
% [f, gradf] = OptManager.objective(x0norm);

% [errAbs, errRel, r0, gradrAna, gradrNum] = Motor.checkResponses();
% 
% %%
% x = vertcat(Motor.OptimizationParameters.Init);
% [r, gradr] = Motor.response_function(x, 0);
% 
% %%
% r = Motor.response_function(x)