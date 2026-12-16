clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../"))

% %% Mechanical 
% % Geometry
% [srfRotor, regionsRotor, boundariesRotor, paramsRotor] = GEO_SyRMrotor_2(preview=false, BN=4, WOB=1e-3);
% % Discretization
% RotorMech = IGA_RegionMechanical_OPT([2,2], [2,2], 0.1);
% RotorMech.importSurface(srfRotor, regionsRotor, boundariesRotor);
% % Materials
% RotorMech.resetMaterials();
% IronCore = MAT_Mechanical_OPT(RotorMech, 1, "PlotColor", [0.7,0.7,0.7], "ElasticityModulus", 210e9, "PoissonRatio", 0.278);
% IronCore.setDensity(7800);
% Air = MAT_Mechanical_OPT(RotorMech, 2, "PlotColor", TUDa_getColor("1a"), "ElasticityModulus", 100e6, "PoissonRatio", 0);
% Air.setDensity(1e-9);
% % Boundary Conditions
% RotorMech.resetBoundaryConditions();
% BCperiodicNormal = IGA_BCperiodicNormal(RotorMech, 4, 3, [-1, 0], [0, -1]);
% BCdirichlet = IGA_BCnormal(RotorMech, 1);
% % Excitations
% IronCore.resetExcitations();
% Air.resetExcitations();
% EXC_CentrifugalForce(IronCore, 1, 1500);
% EXC_CentrifugalForce(Air, 2, 1500);

%% Magnetic
% Rotor
[srfRotor, regionsRotor, boundariesRotor, paramsRotor] = GEO_SyRMrotor_2("preview", false, "BN", 3, R1=1e-3, R2=2e-3, ...
    BW=[3,2,3]*1e-3, CW=[4,3,2]*1e-3, WOB=[3,2,1]*5e-4);
% Discretization
Rotor = IGA_RegionMagnetic_OPT([3, 3], [2,2], 0.1);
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
Stator = IGA_RegionMagnetic_OPT([5, 5], [2,2], 0.1);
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
I0 = 3;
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
Rotor.addOptimizationParameter("WOB", 2e-3, 1e-3, 3e-3);
Rotor.addOptimizationParameter("CW", 2e-3, 1e-3, 3e-3);
Rotor.addOptimizationParameter("CB", 2e-3, 1e-3, 3e-3);

% Rotor.addOptimizationControlPointOffset("CP1", [393, 555], "r", 0, -1e-3, 0);
Rotor.addOptimizationControlPointOffsetRadius("CP", 0.05, 0, -1e-3, 0, "symmetric", true, "tol", 2e-4);

Rotor.setGeometryFunction(@GEO_SyRMrotor_2);

Coupling.resetOptimizationResponses();
Coupling.addOptimizationResponse("Torque");
Coupling.addOptimizationResponse("TorqueSTD");
Coupling.addOptimizationResponse("TorqueMEAN");

%%
Rotor.resetOptimizationResponses();
Rotor.addOptimizationResponse("Torque");
Rotor.addOptimizationResponse("SurfaceSmoothness");
%%

Stator.resetOptimizationResponses();
Stator.resetOptimizationParameters();
Stator.addOptimizationResponse("Torque");

Stator.addOptimizationParameter("Phase0", 0, -deg2rad(20), deg2rad(20));
Stator.addOptimizationParameter("IApp", 10, 8, 11);

%% Matrix System
Motor = PMSM_MotorClass_OPT(Rotor, Stator, Coupling);

Motor.OptimizationAngles = deg2rad([0:3:27]);

Motor.updateOptimizationParameters();
Motor.updateOptimizationResponses();

%%
% Motor.addOptimizationObjective("TorqueSTD", 10);
% Motor.addOptimizationObjective("TorqueMEAN", -10);

MaxTorque = OPT_Scenario(Motor, "static", "time", 0, "DoPlotFunction", true);
MaxTorque.addObjective("TorqueSTD", "Scaling", 20);
MaxTorque.addObjective("SurfaceSmoothness", "Scaling", 1e4);
MaxTorque.addObjective("TorqueMEAN", "Scaling", -20);
% MaxTorque.updateParameter("Phase0", "UpdateName", "P1");
MaxTorque.updateParameter("IApp", "UpdateType", "fixed", "UpdateValue", 3);
% MaxTorque.addConstraint("TorqueMEAN", ">", "RefValue", 1.5, "Scaling", 100);

%%
OptManager = OPT_Manager();
OptManager.addScenario(MaxTorque);

OptManager.optimize();