clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../../"));

%% Thermal simulation of the CREATOR induction motor with a cooling jacket 
% and short circuited windings
measurementData = load('measurements_performance.mat');

%% Rotor
% Geometry
[srfRotor, regionsRotor, boundariesRotor, paramsRotor] = GEO_IMrotor_C_1("preview", false);
% Discretization
Rotor = IGA_RegionThermal([3, 3], [2,2], 0.1, "Symmetry", 4);
Rotor.importSurface(srfRotor, regionsRotor, boundariesRotor);
% Materials
Rotor.resetMaterials();
RotorCore = MAT_Thermal(Rotor, 1, "HeatCapacity", 3.5e6, "Conductivity", 14, "PlotColor", [0.5,0.5,0.5]);
RotorAir = MAT_Thermal(Rotor, 2,  "FEMMname", "Air", "PlotColor", TUDa_getColor("2a"));
RotorAir.setLinear(true);
RotorAlu = MAT_Thermal(Rotor, 3:9, "HeatCapacity", 2.45e6, "Conductivity", 385, "PlotColor", "#BCC6CC");
% Boundary Conditions
Rotor.resetBoundaryConditions();
TambientSplineRotor = pchip(measurementData.timeC, measurementData.WEM + 273.15);
TambientSplineRotorDer = fnder(TambientSplineRotor);
TambientRotor = @(t) ppval(TambientSplineRotor, t);
TambientRotorDer = @(t) ppval(TambientSplineRotorDer, t);
% dirichlet here replaced with robin
IGA_BCperiodic(Rotor, 3, 4);

% Evaluation Points
Rotor.setEvaluationPointsParam([0; 0.5], 2);

%% Stator
% Geometry
[srfStator, regionsStator, boundariesStator, paramsStator] = GEO_DISstator_1("preview", false);
% Discretization
Stator = IGA_RegionThermal([3, 3], [2,2], 0.1, "Symmetry", 4);
Stator.importSurface(srfStator, regionsStator, boundariesStator);
% Materials
Stator.resetMaterials();
StatorCore = MAT_Thermal(Stator, 1, "HeatCapacity", 3.5e6, "Conductivity", 14, "PlotColor", [0.5,0.5,0.5]);
StatorAir =  MAT_Thermal(Stator, 2,  "FEMMname", "Air", "PlotColor", TUDa_getColor("2a"));
StatorAir.setLinear(true);
StatorWindings = MAT_Thermal(Stator, 3:20, "HeatCapacity", 1e6, "Conductivity", 0.4, "PlotColor", TUDa_getColor("8a"));

% Boundary Conditions
TambientSpline = pchip(measurementData.timeAmb, measurementData.TAmb + 273.15);
TambientSplineRotorDer = fnder(TambientSpline);
Tambient = @(t) ppval(TambientSpline, t);
TambientDer = @(t) ppval(TambientSplineRotorDer, t);

Stator.resetBoundaryConditions();
IGA_BCdirichlet(Stator, 1, "Value", Tambient, "DerValue", TambientDer);
IGA_BCperiodic(Stator, 3, 4);

% Excitations
PowerSpline = pchip(measurementData.timeN(2:end), measurementData.PN(2:end));
PowerDensity = @(t) ppval(PowerSpline, t) / StatorWindings.getVolume();
ExcPower = EXC(StatorWindings);
ExcPower.setValue(PowerDensity);

StatorWindings.resetExcitations();
StatorWindings.addExcitation(ExcPower);
% Evaluation Points
Stator.setEvaluationPointsParam([0.25, 0.25; 0.5, 0.5], [11, 13]);

%% Rotor Stator Coupling
Coupling = CPL_HarmonicMortaring(Rotor, 2, Stator, 2, "MaterialParameter", RotorAir.getConductivity());
Coupling.setHarmonics("automatic", "IncludeOffset", true, "SymmetryType", "periodic");
%%
Rotor.plotGeometry();
Stator.plotGeometry();
Rotor.plotEvaluationPoints("plotNumbers", true);
Stator.plotEvaluationPoints("plotNumbers", true);

%% Robin contribution
RobinBC = IGA_Robin(Rotor, 1, "ReferenceValue", 300, "ConvectionCoefficient", 80);

%%
Sim = EQS_System();
Sim.addElement(Rotor);
Sim.addElement(RobinBC);
Sim.addElement(Stator);
Sim.addElement(Coupling);

Sim.solveStatic();
%%
params.InitialStep = 1;
params.RelTol = 1e-3;
params.Step = 50;
tSpan = [0, 3.5e4];

y0 = [ones(Rotor.NumberDOF, 1)* TambientRotor(0); ones(Stator.NumberDOF, 1)* Tambient(0); zeros(Coupling.NumberDOF, 1)];

Sim.solveTransient(tSpan, y0, @odeIE_sys, params);

%%
Rotor.plotTemperature(2e4);
Stator.plotTemperature(2e4);

%% plot performance data
time = tSpan(1):60:tSpan(2);

maxTind = find(measurementData.time<tSpan(2), 1, "last");
figure(10)
clf
hold on
% Simulation
plot(Rotor.Solution.Time, Rotor.Solution.EvaluationT - 273.15, "Color", TUDa_getColor("1d"));
plot(Stator.Solution.Time, Stator.Solution.EvaluationT(1,:) - 273.15, "Color", TUDa_getColor("3d"));
plot(Stator.Solution.Time, Stator.Solution.EvaluationT(2,:) - 273.15, "Color", TUDa_getColor("5d"));
% Measurement
plot(time, interp1(measurementData.timeC, measurementData.WEM, time), "Color", TUDa_getColor("1d"), "LineStyle", "--");
plot(measurementData.time(1:maxTind), measurementData.TMean_ob(1:maxTind), "color", TUDa_getColor("3d"), "LineStyle", "--");
plot(measurementData.time(1:maxTind), measurementData.TMean_un(1:maxTind), "color", TUDa_getColor("5d"), "LineStyle", "--");
% ambient
plot(time, interp1(measurementData.timeAmb, measurementData.TAmb, time), "Color", TUDa_getColor("7d"));

legend(["Rotor Sim", "Stator Sim 1", "Stator Sim 2", "Rotor Measurement", "Stator Measurement 1", "Stator Measurement 2", "Ambient"])

xlabel('t in s')
ylabel('T in °C')


%% power over time
figure
plot(measurementData.timeN, measurementData.PN)
title("Power Input")
xlabel('t in s')
ylabel('Power in W')

