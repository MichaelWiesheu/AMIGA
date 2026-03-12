clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../../"));

%% Rotor
% Parameters
paramsRotor.preview = false;
paramsRotor.MA = 110;
paramsRotor.RAG = 80.5e-3;
paramsRotor.RRO = 80e-3;
paramsRotor.RRI = 40e-3;
paramsRotor.RF = 3e-4;
paramsRotor.DMAG = 58e-3;
paramsRotor.POLES = 8;
paramsRotor.Symmetry = 8;
tempParams = namedargs2cell(paramsRotor);
% Geometry
[srfRotor, regionsRotor, boundariesRotor, paramsRotor, magRotor] = GEO_IPMrotor_V_1(tempParams{:});
% Discretization
Rotor = IGA_RegionMagnetic([5, 5], [2,2], 0.12);
Rotor.importSurface(srfRotor, regionsRotor, boundariesRotor);
% Materials
Rotor.resetMaterials();
RotorCore = MAT_Magnetic(Rotor, 1, "FEMMname", "M-27 Steel");
RotorCore.setConductivity(0);
RotroAir = MAT_Air(Rotor, 2);
RotorMagnet1 = MAT_Magnetic(Rotor, 3, "MagnetizationDirection", magRotor(1), "Remanence", 1.4, "RelativePermeability", 1.045);
RotorMagnet2 = MAT_Magnetic(Rotor, 4, "MagnetizationDirection", magRotor(2), "Remanence", 1.4, "RelativePermeability", 1.045);
% Boundary Conditions
Rotor.resetBoundaryConditions()
IGA_BCdirichlet(Rotor, 1);
IGA_BCantiPeriodic(Rotor, 3, 4);

%% Stator
% Geometry call
% HPNstator();
Stator_2026();
% Discretization
Stator = FEM_RegionMagnetic(0.12);
Stator.importGMSH_m(msh, 1e-3);  
% Materials
Stator.resetMaterials();
StatorCore = MAT_Magnetic(Stator, 1, "FEMMname", "M-27 Steel");
StatorCore.setConductivity(0);
StatorAir = MAT_Air(Stator, 2);
StatorWindings = MAT_Copper(Stator, 3:50);
% Boundary Conditions
Stator.resetBoundaryConditions()
FEM_BCdirichlet(Stator, 1);
FEM_BCantiPeriodic(Stator, 3, 4);

%% PHASES
for iPin = 1:16
    phaseDefU(iPin).Regions = iPin+2;          phaseDefU(iPin).Direction = 1;
    phaseDefW(iPin).Regions = iPin+18;         phaseDefW(iPin).Direction = -1;
    phaseDefV(iPin).Regions = iPin+34;         phaseDefV(iPin).Direction = 1;
end

%%
NumberWindings = 1;
phase0 = 0;
I0 = 75;
pp = 4;

% StatorWindings.resetExcitations();
% PhaseU = EXC_CurrentSine(StatorWindings, phaseDefU, I0, pp,  0, phase0, "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("9c"));
% PhaseV = EXC_CurrentSine(StatorWindings, phaseDefV, I0, pp, -2/3*pi, phase0, "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("4d"));
% PhaseW = EXC_CurrentSine(StatorWindings, phaseDefW, I0, pp,  2/3*pi, phase0, "NumberWindings", NumberWindings, "PlotColor", TUDa_getColor("1c"));

CircuitSt = MNA();
CircuitSt.addNodes(0:3);
Iu = MNA_CurrentSource(@(t) I0 * sin(pp*t + phase0));
Iv = MNA_CurrentSource(@(t) I0 * sin(pp*t + phase0 - 2/3*pi));
Iw = MNA_CurrentSource(@(t) I0 * sin(pp*t + phase0 + 2/3*pi));
CircuitSt.addElement(Iu, [0,1]);
CircuitSt.addElement(Iv, [0,2]);
CircuitSt.addElement(Iw, [0,3]);

PhaseU = MNA_StrandedConductor(StatorWindings, phaseDefU, CircuitSt, [1,0], "NumberWindings", NumberWindings, "Resistance", 0, "PlotColor", TUDa_getColor("9c"), "Conductivity", 5.9e7);
PhaseV = MNA_StrandedConductor(StatorWindings, phaseDefV, CircuitSt, [2,0], "NumberWindings", NumberWindings, "Resistance", 0, "PlotColor", TUDa_getColor("4c"));
PhaseW = MNA_StrandedConductor(StatorWindings, phaseDefW, CircuitSt, [3,0], "NumberWindings", NumberWindings, "Resistance", 0, "PlotColor", TUDa_getColor("1c"));

%% Coupling
Coupling = CPL_HarmonicMortaring(Rotor, 2, Stator, 2);
Coupling.setHarmonics("automatic", "SymmetryType","antiperiodic", "DofRatio", 0.7);
Coupling.RotationFunction = @(angle_) angle_;

%% Motor
Motor = PMSM_MotorClass(Rotor, Stator, Coupling);
Motor.addElement(CircuitSt);
Motor.addElement(PhaseU);
Motor.addElement(PhaseV);
Motor.addElement(PhaseW);

y0 = Motor.solveStatic();
Motor.plotMagneticFluxDensity();

%%
angles = deg2rad(0:1:44);
sol = zeros(Motor.NumberDOF, numel(angles));
for iAngle = 1:numel(angles)
    angle = angles(iAngle);
    y0 = Motor.solveStatic(angle, y0);
    sol(:, iAngle) = y0;
end
Rotor.Solution.RotationAngle = angles;
%%
Motor.postprocess(angles, sol);
%%
figure
plot(Coupling.Solution.Time, Coupling.Solution.Torque)
%%
Motor.plotMagneticFluxDensity(deg2rad(44));

%%
t = deg2rad(20);
Rotor.plotScalar("MagneticVectorPotential", t)
Stator.plotScalar("MagneticVectorPotential", t)

%%
PhaseU.plotSolution()
PhaseV.plotSolution()
PhaseW.plotSolution()

%% Core losses (not including magnet)
AzRt = Rotor.Solution.Values;
AzSt = Stator.Solution.Values;

rpms = linspace(0, 10000, 100);
omegasMech = 2*pi*rpms/60;

% time in which the solution of the system is obtained
dTs = sum(gradient(angles))./omegasMech; 
[Pcrt, Phrt] = int_steinmetz(RotorCore.Space, RotorCore.Mesh, dTs, AzRt(RotorCore.Space.gnum, :), "length", Rotor.Length, "ke", 7.4e-5, "kh", 0.02, "alpha", 1.26, "beta", 1.78);
[Pcst, Phst] = int_steinmetz(StatorCore.Space, StatorCore.Mesh, dTs, AzSt(StatorCore.Space.gnum, :), "length", Stator.Length, "ke", 7.4e-5, "kh", 0.02, "alpha", 1.26, "beta", 1.78);

%%
figure
hold on
grid on
plot(rpms, Pcrt);
plot(rpms, Phrt);
plot(rpms, Pcst);
plot(rpms, Phst);
legend(["Rotor classical losses", "Rotor hysteresis losses", "Stator classical losses", "Stator hysteresis losses"]);
xlabel("RPM")
ylabel("loss (W)")

%%
% Motor.solveHarmonicBalance(pi/2, [], [0,1,2], [1,2], 50);
% 
% %%
% PhaseU.plotSolution();
% PhaseV.plotSolution();
% PhaseW.plotSolution();
% 
% %%
% Motor.plotMagneticFluxDensity(0.1)


% Rotor.plotScalar("MagneticFluxDensity")
% Stator.plotScalar("MagneticFluxDensity")
% 
% Rotor.plotScalar("MagneticVectorPotential")
% Stator.plotScalar("MagneticVectorPotential")
% 
% Rotor.plotScalar("MagneticFieldStrength")
% Stator.plotScalar("MagneticFieldStrength")
% Rotor.plotScalar("Remanence")
% Stator.plotScalar("Remanence")
% 
% Rotor.plotScalar("Permeability")
% Stator.plotScalar("Permeability")
% 
% Rotor.plotScalar("Reluctivity")
% Stator.plotScalar("Reluctivity")
% Rotor.plotScalar("EnergyDensity")
% Stator.plotScalar("EnergyDensity")
% 
% Rotor.plotScalar("LossDensity")
% Stator.plotScalar("LossDensity")
% 
% Rotor.plotScalar("CurrentDensity")
% Stator.plotScalar("CurrentDensity")
% 
% Rotor.plotScalar("Demagnetization")
% Stator.plotScalar("Demagnetization")
% 
% %%
% Rotor.plotContour("MagneticFluxDensity")
% Stator.plotContour("MagneticFluxDensity")
% 
% Rotor.plotContour("MagneticVectorPotential")
% Stator.plotContour("MagneticVectorPotential")
% 
% Rotor.plotContour("MagneticFieldStrength")
% Stator.plotContour("MagneticFieldStrength")
% Rotor.plotContour("Remanence")
% Stator.plotContour("Remanence")
% 
% Rotor.plotContour("Permeability")
% Stator.plotContour("Permeability")
% 
% Rotor.plotContour("Reluctivity")
% Stator.plotContour("Reluctivity")
% Rotor.plotContour("EnergyDensity")
% Stator.plotContour("EnergyDensity")
% 
% Rotor.plotContour("LossDensity")
% Stator.plotContour("LossDensity")
% 
% Rotor.plotContour("CurrentDensity")
% Stator.plotContour("CurrentDensity")
% 
% Rotor.plotContour("Demagnetization")
% Stator.plotContour("Demagnetization")
% 
% %%
% Rotor.plotVector("MagneticFluxDensity")
% Stator.plotVector("MagneticFluxDensity")
% Rotor.plotVector("MagneticFieldStrength")
% Stator.plotVector("MagneticFieldStrength")
% Rotor.plotVector("Remanence")
% Stator.plotVector("Remanence")