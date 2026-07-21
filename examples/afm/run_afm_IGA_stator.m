clear all; close all; clc;
restoredefaultpath;

addpath(genpath("../../"))
% addpath(genpath("C:\Users\pagnozzi\Documents\matlab_AMIGA"));

%% Stator
[srfStator, regionsStator, boundariesStator, paramsStator] = GEO_AFMstator("preview", false);

Stator= IGA_RegionMagnetic([5, 5], [3,3], 51e-3);
Stator.importSurface(srfStator, regionsStator, boundariesStator);
% Stator.plotGeometry();
% Stator.plotPatchNumbers("Color", "green");
% Stator.plotPatchBoundaryNumbers("Color","red");

%% Materials
Stator.resetMaterials();
StatorAir = MAT_Air(Stator, 1);
StatorCore = MAT_M27(Stator, 2, "LaminationThickness", 0.5e-3);
StatorWindings = MAT_Copper(Stator, 3:38);
StatorWindings.setConductivity(0);

%% Boundary Conditions
Stator.resetBoundaryConditions()
IGA_BCdirichlet(Stator, 1);
IGA_BCperiodic(Stator, 3, 4);
%% %% Excitation
phaseDefU(1).Regions = 4;       phaseDefU(1).Direction = 1;
phaseDefU(2).Regions = 5;       phaseDefU(2).Direction = -1;
phaseDefU(3).Regions = 8;       phaseDefU(3).Direction = -1;
phaseDefU(4).Regions = 9;       phaseDefU(4).Direction = 1;
phaseDefU(5).Regions = 12;      phaseDefU(5).Direction = 1;
phaseDefU(6).Regions = 13;      phaseDefU(6).Direction = -1;
phaseDefU(7).Regions = 22;      phaseDefU(7).Direction = -1;
phaseDefU(8).Regions = 23;      phaseDefU(8).Direction = 1;
phaseDefU(9).Regions = 26;      phaseDefU(9).Direction = 1;
phaseDefU(10).Regions = 27;     phaseDefU(10).Direction = -1;
phaseDefU(11).Regions = 30;     phaseDefU(11).Direction = -1;
phaseDefU(12).Regions = 31;     phaseDefU(12).Direction = 1;

phaseDefV(1).Regions = 10;      phaseDefV(1).Direction = -1;
phaseDefV(2).Regions = 11;      phaseDefV(2).Direction = 1;
phaseDefV(3).Regions = 14;      phaseDefV(3).Direction = 1;
phaseDefV(4).Regions = 15;      phaseDefV(4).Direction = -1;
phaseDefV(5).Regions = 18;      phaseDefV(5).Direction = -1;
phaseDefV(6).Regions = 19;      phaseDefV(6).Direction = 1;
phaseDefV(7).Regions = 28;      phaseDefV(7).Direction = 1;
phaseDefV(8).Regions = 29;      phaseDefV(8).Direction = -1;
phaseDefV(9).Regions = 32;      phaseDefV(9).Direction = -1;
phaseDefV(10).Regions = 33;     phaseDefV(10).Direction = 1;
phaseDefV(11).Regions = 36;     phaseDefV(11).Direction = 1;
phaseDefV(12).Regions = 37;     phaseDefV(12).Direction = -1;

phaseDefW(1).Regions = 3;       phaseDefW(1).Direction = -1;
phaseDefW(2).Regions = 6;       phaseDefW(2).Direction = -1;
phaseDefW(3).Regions = 7;       phaseDefW(3).Direction = 1;
phaseDefW(4).Regions = 16;      phaseDefW(4).Direction = 1;
phaseDefW(5).Regions = 17;      phaseDefW(5).Direction = -1;
phaseDefW(6).Regions = 20;      phaseDefW(6).Direction = -1;
phaseDefW(7).Regions = 21;      phaseDefW(7).Direction = 1;
phaseDefW(8).Regions = 24;      phaseDefW(8).Direction = 1;
phaseDefW(9).Regions = 25;      phaseDefW(9).Direction = -1;
phaseDefW(10).Regions = 34;     phaseDefW(10).Direction = -1;
phaseDefW(11).Regions = 35;     phaseDefW(11).Direction = 1;
phaseDefW(12).Regions = 38;     phaseDefW(12).Direction = 1;

NumberWindings = 38;
phase0 = 0;
I0 = 20;
f = 50;
omega = 2*pi*f;

% StatorWindings.resetExcitations();
% PhaseU = EXC_CurrentSine(StatorWindings, phaseDefU, I0, omega, 0, phase0, "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("9c"));
% PhaseV = EXC_CurrentSine(StatorWindings, phaseDefV, I0, omega,-2/3*pi, phase0, "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("4d"));
% PhaseW = EXC_CurrentSine(StatorWindings, phaseDefW, I0, omega, 2/3*pi, phase0, "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("1c"));

%% Circuit
StatorCircuit = MNA();
StatorCircuit.addNodes(0:3);

% id = 10;
% iq = 5;
% I = sqrt(id^2+ iq^2);
% phase = atan2(iq, id);
% iu = I*cos(phase);
% iv = I*cos(phase);
% iw = I*cos(phase);

I = 10;
f = 50;
iu = @(t) I*cos(2*pi*f*t);
iv = @(t) I*cos(2*pi*f*t - 2/3*pi);
iw = @(t) I*cos(2*pi*f*t - 4/3*pi);

Iu = MNA_CurrentSource(iu);
Iv = MNA_CurrentSource(iv);
Iw = MNA_CurrentSource(iw);

StatorCircuit.addElement(Iu, [0,1]);
StatorCircuit.addElement(Iv, [0,2]);
StatorCircuit.addElement(Iw, [0,3]);

%% Field-Circuit connection
PhaseU = MNA_StrandedConductor(StatorWindings, phaseDefU, StatorCircuit, [1,0], "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("9c"));
PhaseV = MNA_StrandedConductor(StatorWindings, phaseDefV, StatorCircuit, [2,0], "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("4d"));
PhaseW = MNA_StrandedConductor(StatorWindings, phaseDefW, StatorCircuit, [3,0], "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("1c"));

%%
Stator.plotGeometry();
PhaseU.plotWindingCurrent("RadialPlot", false)
PhaseV.plotWindingCurrent("RadialPlot", false)
PhaseW.plotWindingCurrent("RadialPlot", false)

%% 
Motor = EQS_System();
Motor.addElement(Stator);
Motor.addElement(StatorCircuit);
Motor.addElement(PhaseU);
Motor.addElement(PhaseV);
Motor.addElement(PhaseW);

%%
y0 = Motor.solveStatic(0);
T = 0.02;
options.Step = T/20;
Motor.solveTransient([0,T], y0, @odeIE_sys, options);

%%
figure(4);
hold on
plot(PhaseU.Solution.Time, PhaseU.Solution.FluxLinkage);
plot(PhaseV.Solution.Time, PhaseV.Solution.FluxLinkage);
plot(PhaseW.Solution.Time, PhaseW.Solution.FluxLinkage);

% Stator.plotMagneticPotentialLines();