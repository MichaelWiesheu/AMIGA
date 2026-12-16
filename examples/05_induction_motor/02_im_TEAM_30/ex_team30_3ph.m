clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../../"));

%% TEAM PROBLEM 30
% https://www.compumag.org/wp/team/
% three-phase induction motor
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
phaseDefB(1).Regions = 5;        phaseDefB(1).Direction = 1;
phaseDefB(2).Regions = 6;        phaseDefB(2).Direction = -1;
phaseDefC(1).Regions = 7;        phaseDefC(1).Direction = 1;
phaseDefC(2).Regions = 8;        phaseDefC(2).Direction = -1;

I0 = 2045.175 * sqrt(2);
f = 60;
omega = 2*pi*f;

%%
Circuit = MNA();
Circuit.addNodes(0:3);
SourceA = MNA_CurrentSource(@(t) I0*cos(omega*t));
SourceB = MNA_CurrentSource(@(t) I0*cos(omega*t - 2*pi/3));
SourceC = MNA_CurrentSource(@(t) I0*cos(omega*t - 4*pi/3));
Circuit.addElement(SourceA, [1, 0]);
Circuit.addElement(SourceB, [2, 0]);
Circuit.addElement(SourceC, [3, 0]);

PhaseA = MNA_StrandedConductor(StatorWindings, phaseDefA, Circuit, [0, 1]);
PhaseB = MNA_StrandedConductor(StatorWindings, phaseDefB, Circuit, [0, 2]);
PhaseC = MNA_StrandedConductor(StatorWindings, phaseDefC, Circuit, [0, 3]);

%%
Coupling = CPL_HarmonicMortaring(Rotor, 2, Stator, 2);
Coupling.setHarmonics("automatic");

%%
Motor = PMSM_MotorClass(Rotor, Stator, Coupling);
Motor.addElement(Circuit);
Motor.addElement(PhaseA);
Motor.addElement(PhaseB);
Motor.addElement(PhaseC);

%% locked rotor 
Motor.setFundamentalFrequency(f);
Motor.solveHarmonic();

Motor.plotMagneticPotentialLines("nLevels", 20)
xlim([-0.1, 0.1])
ylim([-0.1, 0.1])

%% slip sweep 
% set the fundamental for rotor and stator individually
% do not actually prescribe the physical rotation
rotorSpeeds = 0:10:1200;
torques = zeros(size(rotorSpeeds));
rotorLoss = zeros(size(rotorSpeeds));
steelLoss = zeros(size(rotorSpeeds));
voltageRMS = zeros(size(rotorSpeeds));

progressbar('Sweeping rotor speeds');
for iSpeed = 1:numel(rotorSpeeds)
    omega_rt = rotorSpeeds(iSpeed);
    slip = (omega - omega_rt)/omega;
    f_rt = f*slip;
    Rotor.setFundamentalFrequency(f_rt);
    Motor.solveHarmonic("Verbose", false);

    torques(iSpeed) = mean(Coupling.Solution.Torque);
    rotorLoss(iSpeed) = mean(-RotorAluminum.Solution.PowerLoss) + mean(-RotorSteel.Solution.PowerLoss);
    steelLoss(iSpeed) = mean(-RotorSteel.Solution.PowerLoss);

    fftU = fourierForward(PhaseA.Solution.Voltage, 2);
    voltageRMS(iSpeed) = abs(fftU(2)) /sqrt(2);

    progressbar(iSpeed/numel(rotorSpeeds));
end
progressbar('finished');

%%
T = readtable("data/TEAM30_3ph.txt");

figure(2)
% speed - torque
subplot(2,2,1);
hold on
grid on
plot(rotorSpeeds, torques);
scatter(T.speed, -T.torque);
xlim([0, 1200])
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
xlim([0, 1200])
xlabel("Speed (rad/s)")
ylabel("RMS Voltage (V)")
title("Voltage phase A")

% speed - total loss
subplot(2,2,3);
hold on
grid on
plot(rotorSpeeds, rotorLoss);
scatter(T.speed, T.rotorLoss);
xlim([0, 1200])
xlabel("Speed (rad/s)")
ylabel("Power loss (W)")
title("Rotor losses")

% speed - steel loss
subplot(2,2,4);
hold on
grid on
plot(rotorSpeeds, steelLoss);
scatter(T.speed, T.steelLoss);
xlim([0, 1200])
xlabel("Speed (rad/s)")
ylabel("Power loss (W)")
title("Steel losses")

%% automatic testing
assertError(interp1(rotorSpeeds, torques, T.speed), -T.torque, "ErrRel", 0.06);
assertError(interp1(rotorSpeeds, voltageRMS, T.speed), T.voltage);
assertError(interp1(rotorSpeeds, rotorLoss, T.speed), T.rotorLoss, "ErrRel", 0.05, "ErrAbs", 50);
assertError(interp1(rotorSpeeds, steelLoss, T.speed), T.steelLoss, "ErrRel", 0.02);