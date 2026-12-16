clear all; clc; close all; 
restoredefaultpath

addpath(genpath("../../../"))

%%
ex_im_CREATOR_01_setup();

LockedRotorMeasurement = load("locked_rotor_measurement.mat").LRs;

%% Locked Rotor (LR): Voltage/Frequency Sweep
nFreq = 5;                              % fixed by measurements
nVoltages = 10;                         % simulation sweep for voltages
TorquesLR = zeros(nFreq, nVoltages);
VoltagesLR = zeros(nFreq, nVoltages);
y0 = [];

progressbar('Locked Rotor: Voltage/Frequency Sweep')

iSim = 0;
for iFrequency = 1:nFreq
    frequencies = LockedRotorMeasurement(iFrequency).f;
    f = frequencies(1);
    omega = 2*pi*f;
    % locked rotor: same frequency for all elements
    MotorSim.setFundamentalFrequency(f);

    vMeasured = LockedRotorMeasurement(iFrequency).Vs;
    voltages = linspace(min(vMeasured)*0.9, max(vMeasured)*1.1, nVoltages);
    VoltagesLR(iFrequency, :) = voltages;
    
    for iVoltage = 1:numel(voltages)
        Vmax = voltages(iVoltage) *sqrt(2) / poles;
        % update voltage sources
        VoltageSourceU.Voltage = sineWave(Vmax, omega, 0);
        VoltageSourceV.Voltage = sineWave(Vmax, omega, -2/3*pi);
        VoltageSourceW.Voltage = sineWave(Vmax, omega, 2/3*pi);

        y0 = MotorSim.solveHarmonic(y0, "Verbose", false);

        TorquesLR(iFrequency, iVoltage) = mean(Coupling.Solution.Torque);

        iSim = iSim + 1;
        progressbar(iSim/numel(TorquesLR));
    end
end
progressbar('done')

%%
figure()
hold on
markers = ["v", "diamond", "square", "^", "hexagram"];
for iFrequency = 1:nFreq
    col = TUDa_getColor(iFrequency);
    vMeasured = LockedRotorMeasurement(iFrequency).Vs;
    plot(VoltagesLR(iFrequency,:), TorquesLR(iFrequency, :), Color=col);
    scatter(vMeasured, -LockedRotorMeasurement(iFrequency).Tshaft, MarkerFaceColor=col, MarkerEdgeColor=col, Marker=markers(iFrequency))
end

grid on
xlabel("Voltage RMS (V)");
ylabel("Torque (Nm)")
legend(["Simulation 10 Hz", "Measurement 10 Hz", "Simulation 20 Hz", "Measurement 20 Hz", "Simulation 30 Hz", "Measurement 30 Hz", "Simulation 40 Hz", "Measurement 40 Hz", "Simulation 50 Hz", "Measurement 50 Hz"])
title("Locked rotor test: Voltage vs Frequency ")

%% automatic testing
for iFrequency = 1:nFreq
    vMeasured = LockedRotorMeasurement(iFrequency).Vs;
    tMeasured = -LockedRotorMeasurement(iFrequency).Tshaft;
    vSimulated = VoltagesLR(iFrequency,:);
    tSimulated = TorquesLR(iFrequency, :);
    assertError(interp1(vSimulated, tSimulated, vMeasured), tMeasured, "ErrRel", 0.05, "ErrAbs", 0.05)
end