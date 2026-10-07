clear all; close all; clc;
restoredefaultpath;

addpath(genpath("../../"))

%% Rotor
wm = 40.2965e-03;
pw = wm + 4e-3;
[srfRotor, regionsRotor, boundariesRotor, paramsRotor] = GEO_LINrotor_1("preview", false, "POLES", 10, "Symmetry", 2, ...
    "PW", pw, "MW", wm);
Rotor = IGA_RegionMagnetic([4, 4], [2,2], 51e-3, "Symmetry", 2);
Rotor.importSurface(srfRotor, regionsRotor, boundariesRotor);
% Materials
Rotor.resetMaterials();
RotorAir = MAT_Air(Rotor, 1);
RotorCore = MAT_M27(Rotor, 2, "LaminationThickness", 0.5e-3);
RotorCore.setLinear(true);
RotorCore.setConductivity(0);
MagnetUp = MAT_Magnetic(Rotor, 3:2:7, "MagnetizationDirection", pi/2, "Remanence", 1.27, "RelativePermeability", 1.05, "PlotColor", TUDa_getColor("3d"));
MagnetDown = MAT_Magnetic(Rotor, 4:2:7, "MagnetizationDirection", -pi/2, "Remanence", 1.27, "RelativePermeability", 1.05, "PlotColor", TUDa_getColor("3d"));
% Boundary Conditions
Rotor.resetBoundaryConditions()
IGA_BCdirichlet(Rotor, 1);
IGA_BCantiPeriodic(Rotor, 3, 4);

%% Stator
ls = paramsRotor.PW * paramsRotor.POLES / 18; % width of one slot part
wt = 0.012609142453120; % tooth width
hso = 9.312450013926443e-04; % height slot opening 
so = 0.001398922974465; % slot offset
hst = 0.0495;

[srfStator, regionsStator, boundariesStator, paramsStator] = GEO_LINstator_1("preview", false, "SLOTS", 18, "Symmetry", 2, ...
    "LS", ls, "WT", wt, "HSO", hso, "SO", so, "HST", hst);
Stator= IGA_RegionMagnetic([4, 4], [2,2], 51e-3, "Symmetry", 2);
Stator.importSurface(srfStator, regionsStator, boundariesStator);
% Materials
Stator.resetMaterials();
StatorAir = MAT_Air(Stator, 1);
StatorCore = MAT_M27(Stator, 2, "LaminationThickness", 0.5e-3);
StatorCore.setLinear(true);
StatorCore.setConductivity(0);
StatorWindings = MAT_Copper(Stator, 3:20);
StatorWindings.setConductivity(0);
% Boundary Conditions
Stator.resetBoundaryConditions()
IGA_BCdirichlet(Stator, 1);
IGA_BCantiPeriodic(Stator, 3, 4);
% Excitation
phaseDefU(1).Regions = 4;       phaseDefU(1).Direction = 1;
phaseDefU(2).Regions = 5;       phaseDefU(2).Direction = -1;
phaseDefU(3).Regions = 8;       phaseDefU(3).Direction = -1;
phaseDefU(4).Regions = 9;       phaseDefU(4).Direction = 1;
phaseDefU(5).Regions = 12;      phaseDefU(5).Direction = 1;
phaseDefU(6).Regions = 13;      phaseDefU(6).Direction = -1;

phaseDefV(1).Regions = 10;      phaseDefV(1).Direction = -1;
phaseDefV(2).Regions = 11;      phaseDefV(2).Direction = 1;
phaseDefV(3).Regions = 14;      phaseDefV(3).Direction = 1;
phaseDefV(4).Regions = 15;      phaseDefV(4).Direction = -1;
phaseDefV(5).Regions = 18;      phaseDefV(5).Direction = -1;
phaseDefV(6).Regions = 19;      phaseDefV(6).Direction = 1;

phaseDefW(1).Regions = 3;       phaseDefW(1).Direction = -1;
phaseDefW(2).Regions = 6;       phaseDefW(2).Direction = -1;
phaseDefW(3).Regions = 7;       phaseDefW(3).Direction = 1;
phaseDefW(4).Regions = 16;      phaseDefW(4).Direction = 1;
phaseDefW(5).Regions = 17;      phaseDefW(5).Direction = -1;
phaseDefW(6).Regions = 20;      phaseDefW(6).Direction = -1;

NumberWindings = 38;
phase0 = 0;
I0 = 20;
f = 50;
omega = 2*pi*f;
alpha0 = deg2rad(28.7);

StatorWindings.resetExcitations();
PhaseU = EXC_Current(StatorWindings, phaseDefU, @(t) I0*cos(omega*t + alpha0) , "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("9c"));
PhaseV = EXC_Current(StatorWindings, phaseDefV, @(t) I0*cos(omega*t - 2/3*pi + alpha0), "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("4d"));
PhaseW = EXC_Current(StatorWindings, phaseDefW, @(t) I0*cos(omega*t + 2/3*pi + alpha0), "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("1c"));

%% Coupling
Coupling = CPL_HarmonicMortaring_LIN(Rotor, 2, Stator, 2);
Coupling.setHarmonics("automatic", "SymmetryType", "antiperiodic");

%%
Motor = PMSM_MotorClass(Rotor, Stator, Coupling);
Motor.NewtonTolerance = 1e-16;

%%
Coupling.setTranslation(2e-3);
y0 = Motor.solveStatic();

%%
Motor.plotMagneticPotentialLines();

%%
L = Coupling.CouplingInterface1.InterfaceLength;
T = 1/f;
pp = 5;
times = linspace(0, T, 18*3);
F1 = zeros(size(times));
F2 = zeros(size(times));
F3 = zeros(size(times));

for ti = 1:numel(times)
    t = times(ti);
    theta = omega*t/pp;
    disp_x = theta/(2*pi)* L;
    Coupling.setTranslation(disp_x);
    y0 = Motor.solveStatic(t, y0);
    F1(ti) = Coupling.Solution.Force;
    F2(ti) = Coupling.CouplingInterface1.calcForceMaxwellStress();
    F3(ti) = Coupling.CouplingInterface2.calcForceMaxwellStress();
end
%%
figure
hold on
plot(times, F1)
plot(times, F2)
plot(times, F3)

%%
Coupling.TranlationFunction = @(t) omega*t/pp/(2*pi)* L;
y0 = Motor.solveStatic(0, y0);
opts.Step = T/20;
opts.Step = times(2)-times(1);
Motor.solveTransient([0,T], y0, @odeIE_sys, opts);

plot(Coupling.Solution.Time, Coupling.Solution.Force);

legend(["Static HM", "Maxwell Rt", "Maxwell St", "Transient HM"]);
