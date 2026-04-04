clear all; close all; clc
restoredefaultpath

addpath(genpath("../../"));

%% Circuit Elements
f = 50;
% V1 = MONA_VoltageSource(@(t) sin(2*pi*f*t));
V1 = MONA_VoltageSource(50);
R1 = MONA_Resistor(4);
R2 = MONA_Resistor(2);
L1 = MONA_Inductor(10e-3);

%% Circuit Connection
Circuit = MONA();
Circuit.addNodes(1:3);
Circuit.addElement(V1, [3,1]);
Circuit.addElement(R1, [3,2]);
Circuit.addElement(R2, [2,1]);
Circuit.addElement(L1, [2,1]);

%% Static Case
% Circuit.solveStatic();
% 
% assert(abs(V1.Solution.Current+12.5) < 1e-12)
% assert(abs(R1.Solution.Voltage-50) < 1e-12)
% assert(abs(R2.Solution.Voltage) < 1e-12)
% assert(abs(L1.Solution.Current-12.5) < 1e-12)

%% Transient Case
y0 = zeros(Circuit.NumberDOF, 1);
T = 1/f;
tSpan = [0, T*40];
opts.Step = 1e-3;
Circuit.solveTransient(tSpan, y0, @odeIE_sys, opts)
L_transient_time = L1.Solution.Time;
L_transient_current = L1.Solution.Current;

%%
assert(abs(V1.Solution.Current(end)+12.5) < 1e-6)
assert(abs(R1.Solution.Voltage(end)-50) < 1e-6)
assert(abs(R2.Solution.Voltage(end)) < 1e-6)
assert(abs(L1.Solution.Current(end)-12.5) < 1e-6)