clear all; close all; clc
restoredefaultpath

addpath(genpath("../../"));

%% Simulation of a coaxial cable
nSegments = 10;
R1 = 0.001;
L1 = 0.00025;
C1 = 0.0000001;
R2 = 1500;
Rf = 1500;

%% Circuit Definition
MNASim = MNA();
MNASim.addNodes(0:2*nSegments+1);

v = @(t) 12;
MNASim.addElement(MNA_VoltageSource(v), [1,0]);
for iSeg = 1:nSegments
    MNASim.addElement(MNA_Resistor(R1/nSegments), [iSeg*2-1, iSeg*2]);
    MNASim.addElement(MNA_Inductor(L1/nSegments), [iSeg*2, iSeg*2+1]);
    MNASim.addElement(MNA_Resistor(R2*nSegments), [iSeg*2+1, 0]);
    MNASim.addElement(MNA_Capacitor(C1/nSegments), [iSeg*2+1, 0]);
end
RfMNA = MNA_Resistor(Rf);
MNASim.addElement(RfMNA, [2*nSegments+1,0]);

%% Transient Solve
tSpan = [0, 0.3e-3];

y0 = zeros(MNASim.NumberDOF, 1);
MNASim.solveTransient(tSpan, y0, @ode15s)

%% Postprocessing
figure(4)
hold on
grid on
plot(RfMNA.Solution.Time , RfMNA.Solution.Voltage)
xlabel("Time (s)");
ylabel("Voltage (V)");
legend("Voltage Rf")

%%
MLASim = MLA();

v = @(t) 12;
MLASim.addElement(MLA_VoltageSource(v), [1,0]);
for iSeg = 1:nSegments
    MLASim.addElement(MLA_Resistor(R1/nSegments), [iSeg*2-1, iSeg*2], false);
    MLASim.addElement(MLA_Inductor(L1/nSegments), [iSeg*2, iSeg*2+1], false);
    MLASim.addElement(MLA_Resistor(R2*nSegments), [iSeg*2+1, 0], false);
    MLASim.addElement(MLA_Capacitor(C1/nSegments), [iSeg*2+1, 0], false);
end
RfMLA = MLA_Resistor(Rf);
MLASim.addElement(RfMLA, [2*nSegments+1,0]);

%% Transient Solve
tSpan = [0, 0.3e-3];

y0 = zeros(MLASim.NumberDOF, 1);
MLASim.solveTransient(tSpan, y0, @ode15s)

%% Postprocessing
figure(4)
hold on
grid on
plot(RfMLA.Solution.Time , RfMLA.Solution.Voltage)
xlabel("Time (s)");
ylabel("Voltage (V)");
legend(["Voltage Rf MNA", "Voltage Rf MLA"])

%%
MLAvoltage = interp1(RfMLA.Solution.Time, RfMLA.Solution.Voltage, RfMNA.Solution.Time);

intError = sum(abs(MLAvoltage - RfMNA.Solution.Voltage).*gradient(RfMNA.Solution.Time));
assert(intError<1e-4)