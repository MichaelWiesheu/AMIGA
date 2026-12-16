clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../../"));

%% Rotor
% Geometry
[srfRotor, regionsRotor, boundariesRotor, paramsRotor, magRotor] = GEO_IPMrotor_V_3("MA", 132, ...
    "MW", 21e-3, "MH", 5.2e-3, "DMAG", 15e-3, "RAG", 80.5e-3, "RRO", 80e-3, ...
    "RS", 3.2e-3, "DSLIT1", 2.5e-3, "DSLIT2", 2.8e-3, "LSLIT1", 1e-3, "LSLIT2", 3e-3, "RRI", 25e-3, "preview", false);
% Discretization
Rotor = IGA_RegionMagnetic([5, 5], [2,2], 0.12);
Rotor.importSurface(srfRotor, regionsRotor, boundariesRotor);
% Rotor.importSurface(srfRotor, regionsRotor);
% Materials
Rotor.resetMaterials();
RotorCore = MAT_Magnetic(Rotor, 1, "FEMMname", "M-27 Steel");
RotroAir = MAT_Air(Rotor, 2);
RotorMagnet1 = MAT_Magnet(Rotor, 3, magRotor(1), "Remanence", 1.4, "RelativePermeability", 1.045);
RotorMagnet2 = MAT_Magnet(Rotor, 4, magRotor(2), "Remanence", 1.4, "RelativePermeability", 1.045);
% Boundary Conditions
Rotor.resetBoundaryConditions()
IGA_BCdirichlet(Rotor, 1);
IGA_BCantiPeriodic(Rotor, 3, 4);

%% Stator
% Parameters
paramsStator.SLOTS = 48;
paramsStator.preview = false;
paramsStator.Symmetry = 8;
paramsStator.PN = 8;
paramsStator.SRI = 81e-3;
paramsStator.RAG = 80.5e-3;
paramsStator.SRO = 113.4e-3;
paramsStator.PH = 1.6e-3;
paramsStator.PW = 4.2e-3;
paramsStator.PR = 0.55e-3;
paramsStator.SR1 = 0.5e-3;
paramsStator.HSO = 1e-3;
paramsStator.WSO = 1e-3;
paramsStator.PP1 = (16.43e-3 - paramsStator.PH*paramsStator.PN)/(paramsStator.PN+1);
paramsStator.PP2 = (5.18e-3 - paramsStator.PW)/2;
paramsStator.EA = 1.9e-3;
paramsStator.EB = 0.96e-3;
tempOpts = namedargs2cell(paramsStator);
% Geometry
[srfStator, regionsStator, boundariesStator, paramsStator] = GEO_HPNstator_2(tempOpts{:});
% Discretization
Stator = IGA_RegionMagnetic([2, 2], [2,2], 0.12);
Stator.importSurface(srfStator, regionsStator, boundariesStator);
% manually reduce plot points due to many patches
Stator.calculatePlotPoints([2,2]);  
% Materials
Stator.resetMaterials();
StatorCore = MAT_Magnetic(Stator, 1, "FEMMname", "M-27 Steel");
StatorAir = MAT_Air(Stator, 2);
StatorWindings = MAT_Copper(Stator, 3:50);
% Boundary Conditions
Stator.resetBoundaryConditions()
IGA_BCdirichlet(Stator, 1);
IGA_BCantiPeriodic(Stator, 3, 4);

%% PHASES
for iPin = 1:16
    phaseDefU(iPin).Regions = iPin+2;          phaseDefU(iPin).Direction = 1;
    phaseDefW(iPin).Regions = iPin+18;         phaseDefW(iPin).Direction = -1;
    phaseDefV(iPin).Regions = iPin+34;         phaseDefV(iPin).Direction = 1;
end

%%
NumberWindings = 1;
phase0 = 0;
I0 = 75;
pp = 4;

StatorWindings.resetExcitations();
PhaseU = EXC_CurrentSine(StatorWindings, phaseDefU, I0, pp,  0, phase0, "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("9c"));
PhaseV = EXC_CurrentSine(StatorWindings, phaseDefV, I0, pp, -2/3*pi, phase0, "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("4d"));
PhaseW = EXC_CurrentSine(StatorWindings, phaseDefW, I0, pp,  2/3*pi, phase0, "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("1c"));

%% Coupling
Coupling = CPL_HarmonicMortaring(Rotor, 2, Stator, 2);
Coupling.setHarmonics("automatic", "SymmetryType","antiperiodic");

%% Motor
Motor = PMSM_MotorClass(Rotor, Stator, Coupling);

Motor.plotGeometry();
PhaseU.CircuitInterface.plotWindingCurrent();
PhaseV.CircuitInterface.plotWindingCurrent();
PhaseW.CircuitInterface.plotWindingCurrent();

%% Solving
y0 = Motor.solveStatic();
Motor.plotMagneticFluxDensity();

%%
angles = 0:1:30;
torques = zeros(size(angles));
for iAngle = 1:numel(angles)
    angle = angles(iAngle);
    Motor.setRotationAngle(angle, "deg");
    y0 = Motor.solveStatic(deg2rad(angle), y0);
    torques(iAngle) = Coupling.Solution.Torque;
    
end
%%
figure
plot(angles, torques*8);
