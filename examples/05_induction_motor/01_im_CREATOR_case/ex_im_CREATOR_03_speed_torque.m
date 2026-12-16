clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../../"));

%%
ex_im_CREATOR_01_setup();

%% Speed-Torque curve
omega_st = 2*pi*f_stator;          % stator excitation frequency
omega_syn = omega_st/pp;           % rotor synchronous speed

Stator.setFundamentalFrequency(f_stator);
Coupling.setFundamentalFrequency(f_stator);

Slips = linspace(-1, 1, 100);
Torques = zeros(size(Slips));
y0 = [];
progressbar('Slip Sweep: ')
for iSlip = 1:numel(Slips)
    progressbar(iSlip/numel(Slips));
    s = Slips(iSlip);               % slip
    f_rotor = f_stator*s;           % rotor magnetic field frequency
    Rotor.setFundamentalFrequency(f_rotor);
    mytimer("Slip", "start");
    y0 = MotorSim.solveHarmonic(y0, "Verbose", false);
    mytimer("Slip", "stop");
    Torques(iSlip) = mean(Coupling.Solution.Torque);
end
progressbar('done')

%% Comparison to measurement
ref = readtable("data/speed_torque_measurement.txt");
rpm = (1-Slips)*omega_syn/(2*pi)*60;
figure("Position", [100,100,1000,500])
hold on
grid on
plot(rpm, Torques, Color='black')
scatter(ref.Speed, ref.Torque)

xlabel("Speed in RPM", "FontSize", 16)
ylabel("Torque in Nm", "FontSize", 16)
legend(["Simulation", "Measurement"])

writetable(table(rpm', Torques', 'VariableNames', {'Speed', 'Torque'}), "data/speed_torque_numeric.txt");

%% automated testing
relRMSE = sqrt(sum((interp1(rpm, Torques, ref.Speed) - ref.Torque).^2) / sum(ref.Torque.^2));
assert(relRMSE < 0.11);