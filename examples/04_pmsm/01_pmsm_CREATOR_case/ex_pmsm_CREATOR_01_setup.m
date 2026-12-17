addpath(genpath("../../../"))

%% CREATOR CASE: Permanent Magnet Synchronous Machine
% This example analyzes the PMSM published at
% https://repository.tugraz.at/records/sns1d-77m43

%% Rotor
% Geometry
[srfRotor, regionsRotor, boundariesRotor, paramsRotor] = GEO_SPMrotor_1(preview=false);
% Discretization
Rotor = IGA_RegionMagnetic([7, 7], [2, 2], 30.1e-3, "Symmetry", 2);
Rotor.importSurface(srfRotor, regionsRotor, boundariesRotor);
% Materials
Rotor.resetMaterials();
RotorCore = MAT_Isovac_250_35A(Rotor, 1);
RotorCore.setConductivity(0);
MAT_Air(Rotor, 2);
Magnet1 = MAT_Magnetic(Rotor, 3, "MagnetizationDirection", @(x,y) atan2(y,x), "Remanence", 0.41, "RelativePermeability", 1.1, "PlotColor", TUDa_getColor("3d"));
Magnet2 = MAT_Magnetic(Rotor, 4, "MagnetizationDirection", @(x,y) atan2(y,x)+pi, "Remanence", 0.41, "RelativePermeability", 1.1, "PlotColor", TUDa_getColor("3d"));
% Boundary Conditions
Rotor.resetBoundaryConditions()
IGA_BCdirichlet(Rotor, 1);
IGA_BCperiodic(Rotor, 3, 4);

%% Stator
[srfStator, regionsStator, boundariesStator, paramsStator] = GEO_CONstator_1(preview=false, LumpWindings=false);
% Discretization
Stator = IGA_RegionMagnetic([4, 4], [2, 2], 30.1e-3, "Symmetry", 2);
Stator.importSurface(srfStator, regionsStator, boundariesStator);
% Materials
Stator.resetMaterials();
StatorCore = MAT_Isovac_250_35A(Stator, 1);
StatorCore.setConductivity(0);
MAT_Air(Stator, 2);
StatorWindings = MAT_Copper(Stator, 3:8);
% Boundary Conditions
Stator.resetBoundaryConditions()
IGA_BCdirichlet(Stator, 1);
IGA_BCperiodic(Stator, 3, 4);

%% Circuit connection
phase0 = deg2rad(70);
NumberWindings = 328;
I0 = 0.3;
pp = 2;
Rst = 4.48;

CircuitSt = MNA();
CircuitSt.addNodes(0:3);
Iu = MNA_CurrentSource(@(t) I0 * cos(pp*t + phase0));
Iv = MNA_CurrentSource(@(t) I0 * cos(pp*t + phase0 - 2/3*pi));
Iw = MNA_CurrentSource(@(t) I0 * cos(pp*t + phase0 + 2/3*pi));
CircuitSt.addElement(Iu, [0, 1]);
CircuitSt.addElement(Iv, [0, 2]);
CircuitSt.addElement(Iw, [0, 3]);

%%
phaseDefU(1).Regions = 3;        phaseDefU(1).Direction = -1;
phaseDefU(2).Regions = 6;        phaseDefU(2).Direction = 1;
phaseDefV(1).Regions = 5;        phaseDefV(1).Direction = -1;
phaseDefV(2).Regions = 8;        phaseDefV(2).Direction = 1;
phaseDefW(1).Regions = 7;        phaseDefW(1).Direction = -1;
phaseDefW(2).Regions = 4;        phaseDefW(2).Direction = 1;

PhaseU = MNA_StrandedConductor(StatorWindings, phaseDefU, CircuitSt, [1, 0], "NumberWindings", NumberWindings, "Resistance", Rst, "PlotColor", TUDa_getColor("9c"));
PhaseV = MNA_StrandedConductor(StatorWindings, phaseDefV, CircuitSt, [2, 0], "NumberWindings", NumberWindings, "Resistance", Rst, "PlotColor", TUDa_getColor("4c"));
PhaseW = MNA_StrandedConductor(StatorWindings, phaseDefW, CircuitSt, [3, 0], "NumberWindings", NumberWindings, "Resistance", Rst, "PlotColor", TUDa_getColor("1c"));

%% Coupling
Coupling = CPL_HarmonicMortaring(Rotor, 2, Stator, 2);
Coupling.setHarmonics("automatic", "SymmetryType", "periodic", "DofRatio", 0.7, "IncludeOffset", true);

%%
Motor = PMSM_MotorClass(Rotor, Stator, Coupling);
Motor.addElement(CircuitSt);
Motor.addElement(PhaseU);
Motor.addElement(PhaseV);
Motor.addElement(PhaseW);