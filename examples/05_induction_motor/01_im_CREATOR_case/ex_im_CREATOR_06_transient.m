clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../../"));

%% Comparison of transient numerical versus Steinmetz startup
% the rotor and stator fields are again created, this time with less refinement
% the coupling now includes the rotational degrees of freedom (position and speed)

%% Rotor Field
[srfRotor, regionsRotor, boundariesRotor, paramsRotor] = GEO_IMrotor_C_1(preview=false);
% Discretization
RotorField = IGA_RegionMagnetic([3,3], [2,2], 0.1, "Symmetry", 4);
RotorField.importSurface(srfRotor, regionsRotor, boundariesRotor);
% Materials
RotorField.resetMaterials();
RotorCore = MAT_Isovac_800_50A(RotorField, 1);
RotorCore.setLinear(true);
MAT_Air(RotorField, 2);
RotorBars = MAT_Aluminum(RotorField, 3:9);
RotorBars.setConductivity(30e6);
% Boundary conditions
RotorField.resetBoundaryConditions()
IGA_BCdirichlet(RotorField, 1);
IGA_BCantiPeriodic(RotorField, 3, 4);

%% Rotor Circuit
% estimated end ring values
Rring = 0.6e-6;
Rbar = 4e-6;
Lring = 2.5e-8;

RotorCircuit = MNA();
RotorCircuit.addNodes(1:35);
for iBar = 1:6
    RotorCircuit.addElement(MNA_Resistor(Rring), [5*(iBar-1)+1, 5*(iBar-1)+4]);    % Upper ring
    RotorCircuit.addElement(MNA_Inductor(Lring), [5*(iBar-1)+4, 5*(iBar-1)+6]);    % Upper ring
    RotorCircuit.addElement(MNA_Resistor(Rring), [5*(iBar-1)+3, 5*(iBar-1)+5]);    % Lower ring
    RotorCircuit.addElement(MNA_Inductor(Lring), [5*(iBar-1)+5, 5*(iBar-1)+8]);    % Upper ring
    RotorCircuit.addElement(MNA_Resistor(Rbar),  [5*(iBar-1)+2, 5*(iBar-1)+3]);    % Additional resistance
end
% close ring
RotorCircuit.addElement(MNA_Resistor(Rring), [31, 34]);
RotorCircuit.addElement(MNA_Inductor(Lring), [34, 3]);
RotorCircuit.addElement(MNA_Resistor(Rring), [33, 35]);
RotorCircuit.addElement(MNA_Inductor(Lring), [35, 1]);
RotorCircuit.addElement(MNA_Resistor(Rbar),  [32, 33]);

BarPatches = [4:8,11,14,17];
for iBar = 1:7
    phases.Regions = iBar+2;
    phases.Direction = 1;
    Bar(iBar) = MNA_SolidConductor(RotorBars, phases, RotorCircuit, [5*(iBar-1)+1, 5*(iBar-1)+2]);
end

%% Rotor System
Rotor = EQS_System();
Rotor.addElement(RotorField);
Rotor.addElement(RotorCircuit);
for iBar = 1:7
    Rotor.addElement(Bar(iBar));
end 

%% Stator Field
[srfStator, regionsStator, boundariesStator, paramsStator] = GEO_DISstator_1(preview=false);
% Discretization
StatorField = IGA_RegionMagnetic([2, 2], [2, 2], 0.1, "Symmetry", 4);
StatorField.importSurface(srfStator, regionsStator, boundariesStator);
% Materials
StatorField.resetMaterials(); 
StatorCore = MAT_Isovac_800_50A(StatorField, 1);
StatorCore.setLinear(true);
MAT_Air(StatorField, 2);
StatorWindings = MAT_Copper(StatorField, 3:20);
StatorWindings.setConductivity(0);
% Boundary Conditions
StatorField.resetBoundaryConditions()
IGA_BCdirichlet(StatorField, 1);
IGA_BCantiPeriodic(StatorField, 3, 4);

%% Stator Circuit
f_stator = 50;                     % frequency
pp = 2;                            % pole pairs
poles = pp*2;
sineWave = @(Vpeak, omega, phi) @(t) Vpeak* sin(omega*t + phi);

Vmax = 325/poles;     % fundamental is 325 V, adjusted for quarter model
Rst = 2.329852/poles;
Lst = 0.1e-3;
omega = 2*pi*f_stator;

StatorCircuit = MNA();
StatorCircuit.addNodes(0:10);

VoltageSourceU = MNA_VoltageSource(sineWave(Vmax, omega, 0));
VoltageSourceV = MNA_VoltageSource(sineWave(Vmax, omega, -2/3*pi));
VoltageSourceW = MNA_VoltageSource(sineWave(Vmax, omega, 2/3*pi));

StatorCircuit.addElement(VoltageSourceU, [1, 0]);
StatorCircuit.addElement(VoltageSourceV, [4, 0]);
StatorCircuit.addElement(VoltageSourceW, [7, 0]);
StatorCircuit.addElement(MNA_Resistor(Rst), [1, 2]);
StatorCircuit.addElement(MNA_Resistor(Rst), [4, 5]);
StatorCircuit.addElement(MNA_Resistor(Rst), [7, 8]);
StatorCircuit.addElement(MNA_Inductor(Lst), [2, 3]);
StatorCircuit.addElement(MNA_Inductor(Lst), [5, 6]);
StatorCircuit.addElement(MNA_Inductor(Lst), [8, 9]);
% BC_Dirichlet(CircuitSt, CircuitSt.Nodes.getNodeIndices(10), 0);

% Phase Definitions
phaseDefU(1).Regions = 3;       phaseDefU(1).Direction = 1;
phaseDefU(2).Regions = 4;       phaseDefU(2).Direction = 1;
phaseDefU(3).Regions = 6;       phaseDefU(3).Direction = 1;
phaseDefU(4).Regions = 8;       phaseDefU(4).Direction = 1;
phaseDefU(5).Regions = 17;      phaseDefU(5).Direction = -1;
phaseDefU(6).Regions = 19;      phaseDefU(6).Direction = -1;

phaseDefW(1).Regions = 5;       phaseDefW(1).Direction = -1;
phaseDefW(2).Regions = 7;       phaseDefW(2).Direction = -1;
phaseDefW(3).Regions = 9;       phaseDefW(3).Direction = -1;
phaseDefW(4).Regions = 10;      phaseDefW(4).Direction = -1;
phaseDefW(5).Regions = 12;      phaseDefW(5).Direction = -1;
phaseDefW(6).Regions = 14;      phaseDefW(6).Direction = -1;

phaseDefV(1).Regions = 11;      phaseDefV(1).Direction = 1;
phaseDefV(2).Regions = 13;      phaseDefV(2).Direction = 1;
phaseDefV(3).Regions = 15;      phaseDefV(3).Direction = 1;
phaseDefV(4).Regions = 16;      phaseDefV(4).Direction = 1;
phaseDefV(5).Regions = 18;      phaseDefV(5).Direction = 1;
phaseDefV(6).Regions = 20;      phaseDefV(6).Direction = 1;

% Stranded Conductor Coupling
nWind = 18;
PhaseU = MNA_StrandedConductor(StatorWindings, phaseDefU, StatorCircuit, [3, 10], "NumberWindings", nWind, "PlotColor", TUDa_getColor("9c"));
PhaseV = MNA_StrandedConductor(StatorWindings, phaseDefV, StatorCircuit, [6, 10], "NumberWindings", nWind, "PlotColor", TUDa_getColor("4c"));
PhaseW = MNA_StrandedConductor(StatorWindings, phaseDefW, StatorCircuit, [9, 10], "NumberWindings", nWind, "PlotColor", TUDa_getColor("1c"));

%% Stator
Stator = EQS_System();
Stator.addElement(StatorField);
Stator.addElement(StatorCircuit);
Stator.addElement(PhaseU);
Stator.addElement(PhaseV);
Stator.addElement(PhaseW);

%% Rotor-Stator Coupling
load = @(t) 0;
inertia = 0.039;

Coupling = ROT_HarmonicMortaring(RotorField, 2, StatorField, 2, "LoadFunction", load, "Inertia", inertia, "FrictionCoefficient", 0);
Coupling.setHarmonics("automatic", "SymmetryType", "antiperiodic");

%% Full Simulation
MotorSim = EQS_System();
MotorSim.addElement(Rotor);
MotorSim.addElement(Stator);
MotorSim.addElement(Coupling);

%%
RotorField.plotGeometry();
StatorField.plotGeometry();
PhaseU.plotWindingCurrent();
PhaseV.plotWindingCurrent();
PhaseW.plotWindingCurrent();
for iBar = 1:7
    Bar(iBar).plotWindingCurrent();
end

%% Transient Simulation of Motor Startup (takes some time)
tSpan = [0, 0.25];
opts.Step = 5e-4;
MotorSim.solveTransient(tSpan, [], @odeIE_sys, opts);

%% Postprocessing
subplot(2,1,1)
grid on
hold on
plot(Coupling.Solution.Time, Coupling.Solution.Torque);
xlabel("Time (s)");
ylabel("Torque (Nm)");

subplot(2,1,2)
grid on
hold on
plot(Coupling.Solution.Time, Coupling.Solution.Omega*30/pi);
xlabel("Time (s)");
ylabel("Speed (rpm)");


%% analytical steinmetz comparison
% J omega_dot = T(omega) 
T = readtable("data/speed_torque_steinmetz.txt");

torques = T.Torque';
omegas = pi*T.Speed'/30;

torquefun = @(t_, y_) interp1(omegas, torques, y_, "linear", "extrap");

opts = odeset("Mass", inertia, "RelTol", 1e-6, "AbsTol", 1e-6);
[time_steinmetz, omega_steinmetz] = ode15s(torquefun, [0, 0.25], 0, opts);

rpm_steinmetz = omega_steinmetz*60/(2*pi);
torque_steinmetz = torquefun(time_steinmetz, omega_steinmetz);

%%
subplot(2,1,1)
plot(time_steinmetz, torque_steinmetz);
legend(["Numerical", "Steinmetz"])

subplot(2,1,2)
plot(time_steinmetz, rpm_steinmetz);
legend(["Numerical", "Steinmetz"])