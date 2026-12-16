clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../../"));

%% TEAM PROBLEM 30
% https://www.compumag.org/wp/team/
% single phase induction motor
%% Geometry Definition rotor
[srfRotor, regionsRotor, boundariesRotor, paramsRotor] = GEO_TEAM30_rotor();
% Discretization
Rotor = IGA_RegionMagnetic([5, 5], [3, 3], 1, "PlotResolution", [20, 20]);
Rotor.importSurface(srfRotor, regionsRotor, boundariesRotor);
% Materials
Rotor.resetMaterials();
RotorSteel = MAT_Magnetic(Rotor, 1, "Conductivity", 1.6e6, "RelativePermeability", 30, "PlotColor", [0.6,0.6,0.6]);
RotorAluminum = MAT_Magnetic(Rotor, 2, "Conductivity", 3.72e7, "RelativePermeability", 1, "PlotColor", [0.8,0.8,0.8]);
RotorAir = MAT_Air(Rotor, 3);
% Boundary conditions
Rotor.resetBoundaryConditions()
IGA_BCdirichlet(Rotor, 1);

%% Geometry Definition Stator
[srfStator, regionsStator, boundariesStator] = GEO_TEAM30_stator();
% Discretization
Stator = IGA_RegionMagnetic([5, 5], [3, 3], 1, "PlotResolution", [20, 20]);
Stator.importSurface(srfStator, regionsStator, boundariesStator);
% Materialss
Stator.resetMaterials();
StatorSteel = MAT_Magnetic(Stator, 1, "Conductivity", 0, "RelativePermeability", 30, "PlotColor", [0.6,0.6,0.6]);
StatorAir = MAT_Air(Stator, 2);
StatorWindings = MAT_Copper(Stator, 3:8);
StatorWindings.setConductivity(0);

% Boundary conditions
Stator.resetBoundaryConditions()
IGA_BCdirichlet(Stator, 1);

%%
phaseDefA(1).Regions = 3;        phaseDefA(1).Direction = 1;
phaseDefA(2).Regions = 4;        phaseDefA(2).Direction = -1;

I0 = 2045.175 * sqrt(2);
f = 60;
omega = 2*pi*f;

%%
Circuit = MNA();
Circuit.addNodes(0:1);
SourceA = MNA_CurrentSource(@(t) I0*cos(omega*t));
Circuit.addElement(SourceA, [1, 0]);

PhaseA = MNA_StrandedConductor(StatorWindings, phaseDefA, Circuit, [0, 1]);

%%
Coupling = CPL_HarmonicMortaring(Rotor, 2, Stator, 2);
Coupling.setHarmonics("automatic");

%%
Motor = PMSM_MotorClass(Rotor, Stator, Coupling);
Motor.addElement(Circuit);
Motor.addElement(PhaseA);

%% locked rotor 
Motor.setFundamentalFrequency(f);
Motor.solveHarmonic();

Motor.plotMagneticPotentialLines("nLevels", 20)
xlim([-0.1, 0.1])
ylim([-0.1, 0.1])

%% slip sweep 
% solve the exact problem (including rotation) harmonically with
% all frequencies that occur in the rotor and stator 
rotorRPMs = 0:120:3600;
rotorSpeeds = rotorRPMs/60*2*pi;

torques = zeros(size(rotorRPMs));
rotorLoss = zeros(size(rotorRPMs));
steelLoss = zeros(size(rotorRPMs));
voltageRMS = zeros(size(rotorRPMs));

progressbar('Sweeping rotor speeds');
for iRPM = 1:numel(rotorRPMs)
    fmech = rotorRPMs(iRPM)/60;
    omega_rt = fmech*2*pi;
    Coupling.RotationFunction = @(t) omega_rt*t;

    % rotor basic frequency, set to the whole motor
    f0 = gcd(3600, round(fmech*60))/60;
    Motor.setFundamentalFrequency(f0);

    % stator frequency
    harm_st = f / f0;
    % rotor frequencies - odd harmonics are excited in both directions
    n = -5:2:5;
    harm_rt = abs((f - n*fmech)/f0);
    harmonics = union(harm_rt, harm_st);

    % pick enouth sample points such that the higher harmonics are correctly identified
    nSamples = max(100, max(harmonics)*2);
    Motor.solveHarmonic("Verbose", false, "HarmonicsCos", harmonics, "HarmonicsSin", harmonics, "NumberSamples", nSamples);

    torques(iRPM) = mean(Coupling.Solution.Torque);
    rotorLoss(iRPM) = mean(-RotorAluminum.Solution.PowerLoss) + mean(-RotorSteel.Solution.PowerLoss);
    steelLoss(iRPM) = mean(-RotorSteel.Solution.PowerLoss);

    fftU = fourierForward(PhaseA.Solution.Voltage, 2);
    voltageRMS(iRPM) = abs(fftU(harm_st+1)) /sqrt(2);

    progressbar(iRPM/numel(rotorRPMs));
end
progressbar('finished');

%%
T = readtable("data/TEAM30_1ph.txt");

figure(2)
% speed - torque
subplot(2,2,1);
hold on
grid on
plot(rotorSpeeds, torques);
scatter(T.speed, T.torque);
xlim([0, 400])
xlabel("Speed (rad/s)")
ylabel("Torque (Nm)")
title("Torque")
legend(["Numerical", "Analytical"], "Location", "best")

% speed - voltage
subplot(2,2,2);
hold on
grid on
plot(rotorSpeeds, voltageRMS);
scatter(T.speed, T.voltage);
xlim([0, 400])
xlabel("Speed (rad/s)")
ylabel("RMS Voltage (V)")
title("Voltage phase A")

% speed - total loss
subplot(2,2,3);
hold on
grid on
plot(rotorSpeeds, rotorLoss);
scatter(T.speed, T.rotorLoss);
xlim([0, 400])
xlabel("Speed (rad/s)")
ylabel("Power loss (W)")
title("Rotor losses")

% speed - steel loss
subplot(2,2,4);
hold on
grid on
plot(rotorSpeeds, steelLoss);
scatter(T.speed, T.steelLoss);
xlim([0, 400])
xlabel("Speed (rad/s)")
ylabel("Power loss (W)")
title("Steel losses")

%% automatic testing
assertError(interp1(rotorSpeeds, torques, T.speed), T.torque);
assertError(interp1(rotorSpeeds, voltageRMS, T.speed), T.voltage);
assertError(interp1(rotorSpeeds, rotorLoss, T.speed), T.rotorLoss);
assertError(interp1(rotorSpeeds, steelLoss, T.speed), T.steelLoss);