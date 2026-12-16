clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../../"))

%% Circuit Elements
I1 = MNA_CurrentSource(1);
R1 = MNA_Resistor(4);
R2 = MNA_Resistor(2);
C1 = MNA_Capacitor(100e-6);

%% Circuit Connection
Circuit = MNA();
Circuit.addNodes(1:3);

Circuit.addElement(I1, [1,3]);
Circuit.addElement(R1, [3,2]);
Circuit.addElement(R2, [2,1]);
Circuit.addElement(C1, [2,1]);

%% Static Case
Circuit.solveStatic();

fprintf("Voltage Drop at Current Source: %0.2f Volt \n", I1.Solution.Voltage);
fprintf("Voltage Drop at Resistance 1: %0.2f Volt \n", R1.Solution.Voltage);
fprintf("Voltage Drop at Resistance 2: %0.2f Volt \n", R2.Solution.Voltage);

assert(abs(I1.Solution.Voltage + 6) < 1e-12)
assert(abs(R1.Solution.Voltage - 4) < 1e-12)
assert(abs(R2.Solution.Voltage - 2) < 1e-12)

%% Transient Case
y0 = zeros(Circuit.NumberDOF, 1);
tSpan = [0, 0.01];
Circuit.solveTransient(tSpan, y0)

I1.plotSolution()
R2.plotSolution()

%% automatic testing
assert(abs(I1.Solution.Voltage(end) + 6) < 1e-6)
assert(abs(R1.Solution.Voltage(end) - 4) < 1e-6)
assert(abs(R2.Solution.Voltage(end) - 2) < 1e-6)
assert(abs(C1.Solution.Voltage(end) - 2) < 1e-6)