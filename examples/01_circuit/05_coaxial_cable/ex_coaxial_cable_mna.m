clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../../"))

%% Simulation of a coaxial cable
nSegments = 10;
R1 = 0.001;
L1 = 0.00025;
C1 = 0.0000001;
R2 = 1500;
Rf = 1500;

%% Circuit Definition
CircuitSim = MNA();
CircuitSim.addNodes(0:2*nSegments+1);

v = @(t) 12;
CircuitSim.addElement(MNA_VoltageSource(v), [1,0]);
for iSeg = 1:nSegments
    CircuitSim.addElement(MNA_Resistor(R1/nSegments), [iSeg*2-1, iSeg*2]);
    CircuitSim.addElement(MNA_Inductor(L1/nSegments), [iSeg*2, iSeg*2+1]);
    CircuitSim.addElement(MNA_Resistor(R2*nSegments), [iSeg*2+1, 0]);
    CircuitSim.addElement(MNA_Capacitor(C1/nSegments), [iSeg*2+1, 0]);
end
Rlast = MNA_Resistor(Rf);
CircuitSim.addElement(Rlast, [2*nSegments+1,0]);

%% Transient Solve
tSpan = [0, 1e-3];
opts.Step = 1e-8;

y0 = zeros(CircuitSim.NumberDOF, 1);
y0(1:2) = 12;
CircuitSim.solveTransient(tSpan, y0, @ode15s, opts)
% CircuitSim.solveTransient(tSpan, y0, @odeIE_sys, opts)

%% Postprocessing
figure(4)
hold on
grid on
plot(Rlast.Solution.Time , Rlast.Solution.Voltage)
xlabel("Time (s)");
ylabel("Voltage (V)");
legend("Voltage Rf")