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
opts.InitialStep = 1e-8;
opts.RelTol = 1e-10;
opts.AbsTol = 1e-10;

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
MONASim = MONA();

v = @(t) 12;
MONASim.addElement(MONA_VoltageSource(v), [1,0]);
for iSeg = 1:nSegments
    MONASim.addElement(MONA_Resistor(R1/nSegments), [iSeg*2-1, iSeg*2]);
    MONASim.addElement(MONA_Inductor(L1/nSegments), [iSeg*2, iSeg*2+1]);
    MONASim.addElement(MONA_Resistor(R2*nSegments), [iSeg*2+1, 0]);
    MONASim.addElement(MONA_Capacitor(C1/nSegments), [iSeg*2+1, 0]);
end
RfMONA = MONA_Resistor(Rf);
MONASim.addElement(RfMONA, [2*nSegments+1,0]);

%% Transient Solve
tSpan = [0, 0.3e-3];
y0 = zeros(MONASim.NumberDOF, 1);
opts.InitialStep = 1e-8;
opts.RelTol = 1e-10;
opts.AbsTol = 1e-10;

MONASim.solveTransient(tSpan, y0, @ode15s, opts)

%% Postprocessing
figure(4)
hold on
grid on
plot(RfMONA.Solution.Time , RfMONA.Solution.Voltage)
xlabel("Time (s)");
ylabel("Voltage (V)");
legend(["Voltage Rf MNA", "Voltage Rf MONA"])

%%
MONAvoltage = interp1(RfMONA.Solution.Time, RfMONA.Solution.Voltage, RfMNA.Solution.Time);

intError = sum(abs(MONAvoltage - RfMNA.Solution.Voltage).*gradient(RfMNA.Solution.Time));
assert(intError<1e-4)