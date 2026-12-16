clear all; clc; close all; 
restoredefaultpath

addpath(genpath("../../../"))

%% CREATOR CASE: Permanent Magnet Synchronous Machine
% This example analyzes the PMSM published at
% https://repository.tugraz.at/records/sns1d-77m43

%% basic geometry setup
ex_pmsm_CREATOR_01_setup();

%% solve for one position
Coupling.setRotationAngle(0);
y0 = Motor.solveStatic();

%% plot results
Motor.plotMagneticFluxDensity();
Motor.plotMagneticPotentialLines();

%% Cogging torque
I0 = 0;
Iu.Current = @(t) I0 * cos(pp*t + phase0);
Iv.Current = @(t) I0 * cos(pp*t + phase0 - 2/3*pi);
Iw.Current = @(t) I0 * cos(pp*t + phase0 + 2/3*pi);

angles = deg2rad(0:1:60);
CoggingTorque = zeros(size(angles));
progressbar("Cogging torque");
for iAngle = 1:numel(angles)
    angle = angles(iAngle);
    Coupling.setRotationAngle(angle);
    y0 = Motor.solveStatic(angle, y0, "Verbose", false);
    CoggingTorque(iAngle) = Coupling.Solution.Torque;
    progressbar(iAngle/numel(angles));
end
progressbar("finished");

%% Torque ripple
I0 = 0.3;
Iu.Current = @(t) I0 * cos(pp*t + phase0);
Iv.Current = @(t) I0 * cos(pp*t + phase0 - 2/3*pi);
Iw.Current = @(t) I0 * cos(pp*t + phase0 + 2/3*pi);

angles = deg2rad(0:1:60);
TorqueRipple = zeros(size(angles));
progressbar("Torque ripple");
for iAngle = 1:numel(angles)
    angle = angles(iAngle);
    Coupling.setRotationAngle(angle);
    y0 = Motor.solveStatic(angle, y0, "Verbose", false);
    TorqueRipple(iAngle) = Coupling.Solution.Torque;
    progressbar(iAngle/numel(angles));
end
progressbar("finished");

%% Simulation vs Measurement
figure(10)
hold on
grid on
plot(rad2deg(angles), CoggingTorque)
plot(rad2deg(angles), TorqueRipple)
xlabel("Angle (°)");
ylabel("Torque (Nm)");
legend(["Cogging Torque", "Torque ripple"]);
