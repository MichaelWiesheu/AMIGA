clear all; clc; close all; 
restoredefaultpath

addpath(genpath("../../../"))

%% CREATOR CASE: Permanent Magnet Synchronous Machine
% This example analyzes the PMSM published at
% https://repository.tugraz.at/records/sns1d-77m43

%% basic geometry setup
ex_pmsm_CREATOR_01_setup();
load("data/MTPA_curve.mat");
% remove duplicates for interpolation
IdValues([1, end]) = [];
IqValues([1, end]) = [];
TrefValues([1, end]) = [];

y0 = Motor.solveStatic();

%% Efficiency Map, no flux weakening considered
currents = [0, 0.01, 0.025, 0.05:0.05:0.45];

Iref = (IdValues.^2 + IqValues.^2).^0.5 .*sign(TrefValues);
bref = atan2(IqValues, IdValues);
bref(11) = pi/2;        % manual fix for central point
phaseRef = interp1(Iref, bref, currents);

% figure
% plot(cos(phaseRef).*currents, sin(phaseRef).*currents)
% hold on
% scatter(IdValues, IqValues)

%% create efficiency map
% by looping over different currents and calculating average torque and losses for 
% different speeds using the MTPA assumption (no flux weakening)
rpms = linspace(100, 7000, 70);
Torques = zeros(numel(currents), 1);
Pjoule = zeros(numel(currents), numel(rpms));
Peddy = zeros(numel(currents), numel(rpms));
Physt = zeros(numel(currents), numel(rpms));
Pexcess = zeros(numel(currents), numel(rpms));
Pmech = zeros(numel(currents), numel(rpms));


for iCurrent = 1:numel(currents)
    I0 = currents(iCurrent);
    phase0 = phaseRef(iCurrent);
    Iu.Current = @(t) I0 * cos(pp*t + phase0);
    Iv.Current = @(t) I0 * cos(pp*t + phase0 - 2/3*pi);
    Iw.Current = @(t) I0 * cos(pp*t + phase0 + 2/3*pi);

    % Torque sweep
    angles = deg2rad(0:3:87);
    Torque = zeros(size(angles));
    Sol = zeros(Motor.NumberDOF, numel(angles));
    progressbar("Angle sweep");
    for iAngle = 1:numel(angles)
        angle = angles(iAngle);
        Motor.setRotationAngle(angle);
        y0 = Motor.solveStatic(angle, y0, "Verbose", false);
        Torque(iAngle) = Coupling.Solution.Torque;
        Sol(:,iAngle) = Motor.Solution.Values;
        progressbar(iAngle/numel(angles));
    end
    progressbar("done");
    
    % postprocessing
    Motor.postprocess(angles, Sol);
    Rotor.Solution.RotationAngle = angles;
    AzRt = Rotor.Solution.Values;
    AzSt = Stator.Solution.Values;
    
    omegasMech = 2*pi*rpms/60;

    % Torque
    Torques(iCurrent) = mean(Torque);
    
    % Mechanical power
    Pmech(iCurrent,:) = omegasMech*mean(Torque);
    
    % Hysteresis, eddy current, and excess losses
    dTs = sum(gradient(angles))./omegasMech;

    [Phrt, Pert, Pexrt] = int_bertotti(RotorCore.Space, RotorCore.Mesh, dTs, AzRt(RotorCore.Space.gnum, :), "length", Rotor.Length, "keddy", 2e-05, "khyst", 13e-3, "kexcess", 9e-4);
    [Phst, Pest, Pexst] = int_bertotti(StatorCore.Space, StatorCore.Mesh, dTs, AzSt(StatorCore.Space.gnum, :), "length", Stator.Length, "keddy", 2e-05, "khyst", 13e-3, "kexcess", 9e-4);

    Peddy(iCurrent, :) = pp* (Pert + Pest);
    Physt(iCurrent, :) = pp* (Phrt + Phst);
    Pexcess(iCurrent, :) = pp* (Pexrt + Pexst);
    
    % Joule losses
    acFactor = 1.15; % adjusted to match ohmic measurement losses
    Pjoule(iCurrent,:) = -pp*mean(PhaseU.Solution.PowerLoss + PhaseV.Solution.PowerLoss + PhaseW.Solution.PowerLoss) * acFactor;
end

%%
% Friction losses
alpha = 3e-3;
beta = 1e-6;
Pfriction = repmat(omegasMech.*alpha + omegasMech.^2.*beta, [numel(currents), 1]);

% Efficiency
Ptotal = Pmech+Pjoule+Peddy+Physt+Pexcess+Pfriction;
Plosses = Pjoule+Peddy+Physt+Pexcess+Pfriction;
eta = 1 - Plosses ./ Ptotal;

%% Plotting
[RPM, TORQUE] = meshgrid(rpms, Torques);

Pmax = 70;
etaCap = eta;
etaCap(Ptotal > Pmax) = NaN;

figure(21)
subplot(1,2,1);
[C_sim, h] = contourf(RPM, TORQUE, etaCap*100, [0,30,60,70,80,87,90,91,92]);
clabel(C_sim,h); 
xlabel("Speed (rpm)");
ylabel("Torque (Nm)");
title("Efficiency Map Simulated");
set(gca, "FontSize", 14)
cb = colorbar();
title(cb, '$\eta (\%)$', 'Interpreter', 'latex');
colormap('winter');
ylim([0, 0.13])
xlim([500, 7000])

%% compare to measurements
plotMeasurements()

eff_meas = griddata(rpmMeas,TorqueMeas,etaMeas,RPM,TORQUE,'linear');
rel_diff = (eff_meas-etaCap*100)./eff_meas;
rel_diff(eff_meas<70) = NaN; % only compare values >= 70% efficiency
rel_diff = reshape(rel_diff, [], 1);
rel_diff(~isfinite(rel_diff)) = [];
assert(mean(abs(rel_diff)) < 0.01);

%% Analyse theoretical relationship of different losses with speed / torque
figure(22);
subplot(2,2,1)
C1 = contourf(RPM, TORQUE, Peddy);
c = colorbar();
c.Label.String = "Loss (W)";
title("Eddy current losses")
xlabel("Speed (RPM)");
ylabel("Torque (Nm)");
%f
subplot(2,2,2)
C2 = contourf(RPM, TORQUE, Physt);
c = colorbar();
c.Label.String = "Loss (W)";
title("Hysteresis losses")
xlabel("Speed (RPM)");
ylabel("Torque (Nm)");
%
subplot(2,2,3)
C3 = contourf(RPM, TORQUE, Pjoule);
c = colorbar();
c.Label.String = "Loss (W)";
title("Joule losses")
xlabel("Speed (RPM)");
ylabel("Torque (Nm)");
%
subplot(2,2,4)
C4 = contourf(RPM, TORQUE, Pfriction);
c = colorbar();
c.Label.String = "Loss (W)";
title("Friction losses")
xlabel("Speed (RPM)");
ylabel("Torque (Nm)");