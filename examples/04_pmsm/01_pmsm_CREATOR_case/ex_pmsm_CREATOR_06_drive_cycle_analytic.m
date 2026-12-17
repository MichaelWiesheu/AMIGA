clear all; clc; close all; 
restoredefaultpath

addpath(genpath("../../../"))

%% Transient solution of the analytic PMSM model including controller
%% Controller System
SpeedData = readtable("data/drive_cycle_data.txt");
omega_ref_fun = @(t) interp1(SpeedData.time, SpeedData.omega, t, 'linear');

SpeedController = FOC_SpeedControl(omega_ref_fun, "Ki_omega", 0.008, "Kp_omega", 0.015);

load("data/MTPA_curve.mat")
Torque2CurrentRef = FOC_MTPA_Table(SpeedController, TrefValues, IdValues, IqValues);

CurrentController = FOC_CurrentControl(Torque2CurrentRef, "Ki_d", 6200, "Ki_q", 6200, "Kp_d", 200, "Kp_q", 200);

MotorAnalytic = FOC_PMSManalytical(CurrentController, "FirctionCoefficient", 0, ...
    "FluxPM", 0.1144, "Inertia", 0.00011348, "Ld", 0.2051, "Lq", 0.3366, "PolePairs", 2, "Rs", 8.95/2);

CurrentSet = FOC_CurrentSet_DQ(MotorAnalytic, CurrentController);
SpeedSet = FOC_SpeedSet(SpeedController, MotorAnalytic);

%% coupled equation system
MotorSim = EQS_System();
MotorSim.addElement(SpeedController);
MotorSim.addElement(Torque2CurrentRef);
MotorSim.addElement(CurrentController);
MotorSim.addElement(MotorAnalytic);
MotorSim.addElement(CurrentSet);
MotorSim.addElement(SpeedSet);

%% transient solution 
opts.Step = 1e-4;
opts.FunctionTolerance = 1e-10;
opts.MaxNewton = 30;
MotorSim.solveTransient([0, 1], [], @odeIE_sys, opts);

%% postprocessing
SpeedController.plotSolution();
CurrentController.plotSolution();
