clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../../"));

%% Rotor Field
[srfRotor, regionsRotor, boundariesRotor, paramsRotor] = GEO_IMrotor_C_1(preview=false);
% Discretization
RotorField = IGA_RegionMagnetic([6,6], [2,2], 0.1, "Symmetry", 4);
RotorField.importSurface(srfRotor, regionsRotor, boundariesRotor);
% Materials
RotorField.resetMaterials();
RotorCore = MAT_Magnetic(RotorField, 1, "FEMMname", "M-27 Steel", "LaminationThickness", 0.5e-3, "FillFactor", 0.95);
RotorCore.setLinear(true);
RotorCore.setRelativePermeability(2000);
MAT_Air(RotorField, 2);
RotorBars = MAT_Aluminum(RotorField, 3:9);
RotorBars.setConductivity(30e6);
% Boundary conditions
RotorField.resetBoundaryConditions()
IGA_BCdirichlet(RotorField, 1);
IGA_BCantiPeriodic(RotorField, 3, 4);

%% Rotor Circuit
Rring = 1.0e-6;
Radd = 3.0e-6;
Lring = 2.2e-8;

RotorCircuit = MNA();
RotorCircuit.addNodes(1:35);
for iBar = 1:6
    RotorCircuit.addElement(MNA_Resistor(Rring), [5*(iBar-1)+1, 5*(iBar-1)+4]);    % Upper ring
    RotorCircuit.addElement(MNA_Inductor(Lring), [5*(iBar-1)+4, 5*(iBar-1)+6]);    % Upper ring
    RotorCircuit.addElement(MNA_Resistor(Rring), [5*(iBar-1)+3, 5*(iBar-1)+5]);    % Lower ring
    RotorCircuit.addElement(MNA_Inductor(Lring), [5*(iBar-1)+5, 5*(iBar-1)+8]);    % Upper ring
    RotorCircuit.addElement(MNA_Resistor(Radd),  [5*(iBar-1)+2, 5*(iBar-1)+3]);    % Additional resistance
end
% close ring
RotorCircuit.addElement(MNA_Resistor(Rring), [31, 34]);
RotorCircuit.addElement(MNA_Inductor(Lring), [34, 3]);
RotorCircuit.addElement(MNA_Resistor(Rring), [33, 35]);
RotorCircuit.addElement(MNA_Inductor(Lring), [35, 1]);
RotorCircuit.addElement(MNA_Resistor(Radd),  [32, 33]);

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
StatorField = IGA_RegionMagnetic([5, 5], [2,2], 0.1, "Symmetry", 4);
StatorField.importSurface(srfStator, regionsStator, boundariesStator);
% Materials
StatorField.resetMaterials();
StatorCore = MAT_Magnetic(StatorField, 1, "FEMMname", "M-27 Steel", "LaminationThickness", 0.5e-3, "FillFactor", 0.95);
StatorCore.setLinear(true);
StatorCore.setRelativePermeability(2000);
MAT_Air(StatorField, 2);
StatorWindings = MAT_Copper(StatorField, 3:20);
StatorWindings.setConductivity(0);
% Boundary Conditions
StatorField.resetBoundaryConditions()
IGA_BCdirichlet(StatorField, 1);
IGA_BCantiPeriodic(StatorField, 3, 4);

%% Stator Circuit
sineWave = @(Vpeak, omega, phi) @(t) Vpeak* sin(omega*t + phi);
Vmax = 320/4;
Rst = 2.329852/4;
Lst = 1e-7;
omega = 2*pi*50;

StatorCircuit = MNA();
StatorCircuit.addNodes(0:10);
threephase = @(Veff, phi) Veff*exp(1i*phi);
VoltageSourceU = MNA_VoltageSource(@(t)threephase(Vmax, 0));
VoltageSourceV = MNA_VoltageSource(@(t)threephase(Vmax, -2/3*pi));
VoltageSourceW = MNA_VoltageSource(@(t)threephase(Vmax, 2/3*pi));

StatorCircuit.addElement(VoltageSourceU, [0, 1]);
StatorCircuit.addElement(VoltageSourceV, [0, 4]);
StatorCircuit.addElement(VoltageSourceW, [0, 7]);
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
Coupling = CPL_HarmonicMortaring(RotorField, 2, StatorField, 2);
Coupling.setHarmonics("automatic", "SymmetryType", "antiperiodic", "DofRatio", 0.4);

%% Full Simulation
MotorSim = EQS_System();
MotorSim.addElement(Rotor)
MotorSim.addElement(Stator)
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

% axis off
% exportgraphics(gcf, "IM.pdf", "ContentType","vector")
% exportgraphics(gcf, "IM.png")

%% Speed-Torque curve
freq = 50;                     % frequency
pp = 2;                        % pole pairs
poles = pp*2;
omega_st = 2*pi*freq;          % stator excitation frequency
omega_syn = omega_st/pp;       % rotor synchronous speed

Stator.setOmega(omega_st);
Coupling.setOmega(omega_st);

Slips = linspace(-1, 1, 100);
Torques = zeros(size(Slips));

progressbar('Slip Sweep: ')
for iSlip = 1:numel(Slips)
    progressbar(iSlip/numel(Slips));
    s = Slips(iSlip);               % slip
    omega_rt = omega_st*s;          % rotor magnet field frequency
    Rotor.setOmega(omega_rt);
    mytimer("Slip", "start");
    MotorSim.solveHarmonic("Verbose", false);
    mytimer("Slip", "stop");
    Torques(iSlip) = mean(Coupling.Solution.Torque);
end
progressbar('done')

%% Comparison to measurement
ref = readtable("SpeedTorque.txt");
rpm = (1-Slips)*omega_syn/(2*pi)*60;
figure("Position",[100,100,1000,500])
hold on
grid on
plot(rpm, Torques, Color='black')
scatter(ref.Speed, ref.Torque)

xlabel("Speed in RPM", "FontSize", 16)
ylabel("Torque in Nm", "FontSize", 16)
legend(["Simulation", "Measurement"])
drawnow();

%% Calculation of locked rotor torques:
% Measured values
load("Locked_rotor_data.mat")

%% Locked Rotor (LR): Voltage/Frequency Sweep
nFreq = 5;                              % fixed by measurements
nVoltages = 20;                         % simulation sweep for voltages
TorquesLR = zeros(nFreq, nVoltages);
VoltagesLR = zeros(nFreq, nVoltages);

progressbar('Locked Rotor: Voltage/Frequency Sweep')
MotorSim.NewtonTolerance = 1e-6;
iSim = 0;
for iFrequency = 1:nFreq
    frequencies = LRs(iFrequency).f;
    f = frequencies(1);
    omega = 2*pi*f;

    % locked rotor: same frequency for all elements
    MotorSim.setOmega(omega);

    vMeasured = LRs(iFrequency).Vs;
    voltages = linspace(min(vMeasured)*0.9, max(vMeasured)*1.1, nVoltages);
    VoltagesLR(iFrequency, :) = voltages;
    
    for iVoltage = 1:numel(voltages)
        Vmax = voltages(iVoltage) *sqrt(2) / poles;
        % update voltage sources
        VoltageSourceU.Voltage = @(t)threephase(Vmax, 0);
        VoltageSourceV.Voltage = @(t)threephase(Vmax, -2/3*pi);
        VoltageSourceW.Voltage = @(t)threephase(Vmax, 2/3*pi);

        mytimer("Voltage", "start");
        MotorSim.solveHarmonic("Verbose", false);
        mytimer("Voltage", "stop");

        TorquesLR(iFrequency, iVoltage) = mean(Coupling.Solution.Torque);

        iSim = iSim + 1;
        progressbar(iSim/numel(TorquesLR));
    end
end
progressbar('done')

%%
figure(23)
% clf
hold on
markers = ["v", "diamond", "square", "^", "hexagram"];
for iFrequency = 1:nFreq
    col = TUDa_getColor(iFrequency);
    vMeasured = LRs(iFrequency).Vs;
    plot(VoltagesLR(iFrequency,:), TorquesLR(iFrequency, :), Color=col);
    scatter(vMeasured, -LRs(iFrequency).Tshaft, MarkerFaceColor=col, MarkerEdgeColor=col, Marker=markers(iFrequency))
end

grid on
xlabel("Voltage RMS (V)");
ylabel("Torque (Nm)")
legend(["Simulation 10 Hz", "Measurement 10 Hz", "Simulation 20 Hz", "Measurement 20 Hz", "Simulation 30 Hz", "Measurement 30 Hz", "Simulation 40 Hz", "Measurement 40 Hz", "Simulation 50 Hz", "Measurement 50 Hz"])
title("Locked rotor test: Voltage vs Frequency ")

%% Automatic testing
for iFrequency = 1:nFreq
    vMeasured = LRs(iFrequency).Vs;
    tMeasured = -LRs(iFrequency).Tshaft;
    vSimulated = VoltagesLR(iFrequency,:);
    tSimulated = TorquesLR(iFrequency, :);
    error = mean(abs(interp1(vSimulated, tSimulated, vMeasured) - tMeasured)./tMeasured);
    assert(error< 0.1);
end