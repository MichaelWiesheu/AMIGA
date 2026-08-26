clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../"))

%% Simulation of a rectifier
CircuitSim = MNA();
CircuitSim.addNodes(1:5);

R = MNA_Resistor(1000);
C1 = MNA_Capacitor(50e-6);
C2 = MNA_Capacitor(50e-6);
D1 = MNA_Diode();
D2 = MNA_Diode();
D3 = MNA_Diode();
D4 = MNA_Diode();
L = MNA_Inductor(1e-3);

CircuitSim.addElement(R, [3,4]);
CircuitSim.addElement(C1, [2,4]);
CircuitSim.addElement(C2, [3,4]);
CircuitSim.addElement(L, [2,3]); 
CircuitSim.addElement(D1, [1,2]); 
CircuitSim.addElement(D2, [5,2]); 
CircuitSim.addElement(D3, [4,1]); 
CircuitSim.addElement(D4, [4,5]); 

sinwave = @(t, V, f, phi) V* sin(2*pi*f*t + phi);
f0 = 50;
V0 = 12;
Vs = MNA_VoltageSource(@(t)sinwave(t, V0, f0, 0));

CircuitSim.addElement(Vs, [1,5]);
CircuitSim.Elements(1).Element.setZeroPotentialNode(5);

%% Transient Solve
tSpan = [0, 0.1];
opts.Step = 1e-4;
CircuitSim.solveTransient(tSpan, [], @odeIE_sys, opts)

%% Postprocessing
t1 = R.Solution.Time;
u1 = R.Solution.Voltage;
figure
hold on
grid on
plot(t1, u1);
xlabel("Time (s)");
ylabel("Load Voltage (V)");

%% Harmonic Solve
CircuitSim.setFundamentalFrequency(f0);
CircuitSim.solveHarmonic("HarmonicsCos", 0:10, "HarmonicsSin", 1:10, "NumberPostprocessPeriods", 5, "NumberSamples", 50);

%% Postprocessing
t2 = R.Solution.Time;
u2 = R.Solution.Voltage;

plot(t2, u2);
legend(["Transient", "Harmonic"]);