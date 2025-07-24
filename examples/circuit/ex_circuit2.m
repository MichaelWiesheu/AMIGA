clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../"))

%% Circuit Elements
f = 50;
V1 = MNA_VoltageSource(@(t) sin(2*pi*f*t));
R1 = MNA_Resistor(2);
R2 = MNA_Resistor(40);
L1 = MNA_Inductor(100e-3);

%% Circuit Connection
Circuit = MNA();
Circuit.addNodes(1:3);
Circuit.addElement(V1, [1,3]);
Circuit.addElement(R1, [3,2]);
Circuit.addElement(R2, [2,1]);
Circuit.addElement(L1, [2,1]);

%% Transient Case
y0 = zeros(Circuit.NumberDOF, 1);
T = 1/f;
tSpan = [0, T*4];
Circuit.solveTransient(tSpan, y0)
L_transient_time = L1.Solution.Time;
L_transient_current = L1.Solution.Current;

%% Harmonic Case
V1.Voltage = @(t) -1i;
Circuit.setOmega(2*pi*f);
Circuit.solveHarmonic();
L_harmonic_time = L1.Solution.Time;
L_harmonic_current = L1.Solution.Current;

figure
hold on
grid on
plot(L_transient_time, L_transient_current);
plot(L_harmonic_time, L_harmonic_current);
xlabel("Time");
ylabel("L1 Current");
legend(["Transient solution", "Harmonic solution"]);
