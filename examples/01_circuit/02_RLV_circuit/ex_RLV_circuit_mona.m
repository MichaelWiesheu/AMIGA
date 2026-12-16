clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../../"))

%% Circuit Elements
f = 50;
V1 = MONA_VoltageSource(@(t) 50*sin(2*pi*f*t));
R1 = MONA_Resistor(4);
R2 = MONA_Resistor(2);
L1 = MONA_Inductor(10e-3);

%% Circuit Connection
Circuit = MONA();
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
Circuit.setFundamentalFrequency(f);
Circuit.solveHarmonic("HarmonicsCos", 1, "HarmonicsSin", 1, "NumberPostprocessPeriods", 4);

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

%% automatic testing
Z = R1.Resistance + 1/(1/R2.Resistance + 1/(1i*L1.Inductance*2*pi*f));
I_ana = 50*1i / Z;
I_ = fourierForward(V1.Solution.Current, 2);
I_num = I_(5);
assert(abs(I_ana - I_num) < 1e-12);
