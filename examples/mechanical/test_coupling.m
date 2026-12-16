clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../"))
%%
[srfRotor, regionsRotor, boundariesRotor, paramsRotor] = GEO_SyRMrotor_2(preview=false, BN=4, WOB=5e-4, CW=2.5e-3, BW=3e-3, R1=4e-4, R2=5e-4);
% Discretization
Rotor = IGA_RegionMagnetic([5, 5], [2,2], 0.1);
Rotor.importSurface(srfRotor, regionsRotor, boundariesRotor);
% Materials
Rotor.resetMaterials();
RotorCore = MAT_Magnetic(Rotor, 1, "FEMMname", "M-27");
RotorAir = MAT_Air(Rotor, 2);
% Boundary Conditions
Rotor.resetBoundaryConditions()
RotorBCdirichlet = IGA_BCdirichlet(Rotor, 1);
RotorBCap = IGA_BCantiPeriodic(Rotor, 3, 4);
% Stator
[srfStator, regionsStator, boundariesStator, paramsStator] = GEO_CONstator_1("preview", false, "SLOTS", 24, "Symmetry", 4, ...
    "WT", 6e-3, "RAG", 50.5e-3, "SRI", 51e-3, "SRO", 85e-3, "HY", 12e-3);
% Discretization
Stator = IGA_RegionMagnetic([8, 8], [2,2], 0.1);
Stator.importSurface(srfStator, regionsStator, boundariesStator);
% Materials
StatorCore = MAT_Magnetic(Stator, 1, "FEMMname", "M-27");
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
PhaseU = EXC_CurrentSine(StatorWindings, phaseDefU, I0, pp,  0, phase0, "NumberWindings", nWind, "PlotColor", TUDa_getColor("9c"));
PhaseV = EXC_CurrentSine(StatorWindings, phaseDefV, I0, pp, -2/3*pi, phase0, "NumberWindings", nWind, "PlotColor", TUDa_getColor("4d"));
PhaseW = EXC_CurrentSine(StatorWindings, phaseDefW, I0, pp,  2/3*pi, phase0, "NumberWindings", nWind, "PlotColor", TUDa_getColor("1c"));
% Coupling
Coupling = CPL_HarmonicMortaring(Rotor, 2, Stator, 2);
Coupling.setHarmonics("automatic", "SymmetryType", "antiperiodic", "DofRatio", 0.4);
%%
Motor = PMSM_MotorClass(Rotor, Stator, Coupling);
Motor.solveStatic();

%% Mechanical 
% Geometry
[srfRotor, regionsRotor, boundariesRotor, paramsRotor] = GEO_SyRMrotor_2(preview=false, BN=4, WOB=1e-3, CW=2.5e-3, BW=3e-3, R1=4e-4, R2=5e-4);
% Discretization
RotorMech = IGA_RegionMechanical([5,5], [2,2], 0.1);
RotorMech.importSurface(srfRotor, regionsRotor, boundariesRotor);
% Materials
RotorMech.resetMaterials();
IronCoreMech = MAT_Mechanical(RotorMech, 1, "PlotColor", [0.7,0.7,0.7], "ElasticityModulus", 210e9, "PoissonRatio", 0.278);
IronCoreMech.setDensity(7800);
AirMech = MAT_Mechanical(RotorMech, 2, "PlotColor", TUDa_getColor("1a"), "ElasticityModulus", 100e6, "PoissonRatio", 0);
AirMech.setDensity(1e-9);
% Boundary Conditions
RotorMech.resetBoundaryConditions();
BCperiodicNormal = IGA_BCperiodicNormal(RotorMech, 4, 3);
BCdirichlet = IGA_BCnormal(RotorMech, 1);
% Excitations
IronCoreMech.resetExcitations();
AirMech.resetExcitations();
n = 15000;
omega = 2*pi*n/60;
EXC_MagneticForce(IronCoreMech, 1, RotorCore);
EXC_MagneticForce(AirMech, 2, RotorAir);

%% Solving 
RotorMech.solveStatic();

%% Postprocessing
RotorMech.plotStressVonMises("DisplacementScaling", 20, "cLimits", [0,2]);

