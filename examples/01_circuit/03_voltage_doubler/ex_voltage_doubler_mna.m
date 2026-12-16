clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../../"))

%% Simulation of a rectifier / voltage increase
CircuitSim = MNA();

R1 = MNA_Resistor(10);
R2 = MNA_Resistor(10e6);
C1 = MNA_Capacitor(480e-6);
C2 = MNA_Capacitor(480e-6);
D1 = MNA_Diode();
D2 = MNA_Diode();
CircuitSim.addElement(R1, [1,2]);
CircuitSim.addElement(R2, [4,5]); 
CircuitSim.addElement(C1, [2,3]);
CircuitSim.addElement(C2, [4,5]); 
CircuitSim.addElement(D1, [5,3]); 
CircuitSim.addElement(D2, [3,4]); 

sinwave = @(t, V, f, phi) V* sin(2*pi*f*t + phi);
Vs = MNA_VoltageSource(@(t)sinwave(t, 12, 50, 0));
CircuitSim.addElement(Vs, [1,5]);
CircuitSim.Elements(1).Element.setZeroPotentialNode(5);

%% Transient Solve
tSpan = [0, 8e-1];
opts.Step = 1e-4;
CircuitSim.solveTransient(tSpan, [], @odeIE_sys, opts)

%% Postprocessing
Vs.plotSolution()
R2.plotSolution()