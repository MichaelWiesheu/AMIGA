clear all; close all; clc
restoredefaultpath

addpath(genpath("../../"));

%%
I1 = MLA_CurrentSource(1);
R1 = MLA_Resistor(4);
R2 = MLA_Resistor(2);
C1 = MLA_Capacitor(100e-6);

%% Circuit Connection
Circuit = MLA();

Circuit.addElement(I1, [1,3]);
Circuit.addElement(R1, [3,2]);
Circuit.addElement(R2, [2,1]);
Circuit.addElement(C1, [2,1]);

%% Static Case
Circuit.solveStatic();

assert(abs(I1.Solution.Voltage+6) < 1e-12)
assert(abs(R1.Solution.Voltage-4) < 1e-12)
assert(abs(R2.Solution.Voltage-2) < 1e-12)

%% Transient Case
y0 = zeros(Circuit.NumberDOF, 1);
tSpan = [0, 1];
Circuit.solveTransient(tSpan, y0);

assert(abs(I1.Solution.Voltage(end)+6) < 1e-12)
assert(abs(R1.Solution.Voltage(end)-4) < 1e-12)
assert(abs(R2.Solution.Voltage(end)-2) < 1e-12)
assert(abs(C1.Solution.Voltage(end)-2) < 1e-12)