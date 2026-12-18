clear all; close all; clc
restoredefaultpath

addpath(genpath("../../"));

%%
% Rotor Field
[srfRotor, regionsRotor, boundariesRotor, paramsRotor] = GEO_IMrotor_C_1(preview=false);
% Discretization
RotorField = IGA_RegionMagnetic([3,3], [2,2], 0.1, "Symmetry", 4);
RotorField.importSurface(srfRotor, regionsRotor, boundariesRotor);
% Materials
RotorField.resetMaterials();
RotorCore = MAT_Isovac_800_50A(RotorField, 1);
RotorCore.setLinear(true);
RotorAir = MAT_Air(RotorField, 2);
RotorBars = MAT_Aluminum(RotorField, 3:9);
RotorBars.setConductivity(30e6);
% Boundary conditions
RotorField.resetBoundaryConditions()
IGA_BCdirichlet(RotorField, 1);
IGA_BCantiPeriodic(RotorField, 3, 4);

%% Rotor Circuit
% estimated end ring values
Rring = 0.6e-6;
Rbar = 4e-6;
Lring = 2.5e-8;

RotorCircuit = MLA();
for iBar = 1:6
    RotorCircuit.addElement(MLA_Resistor(Rring), [5*(iBar-1)+1, 5*(iBar-1)+4]);    % Upper ring
    RotorCircuit.addElement(MLA_Inductor(Lring), [5*(iBar-1)+4, 5*(iBar-1)+6]);    % Upper ring
    RotorCircuit.addElement(MLA_Resistor(Rring), [5*(iBar-1)+3, 5*(iBar-1)+5]);    % Lower ring
    RotorCircuit.addElement(MLA_Inductor(Lring), [5*(iBar-1)+5, 5*(iBar-1)+8]);    % Upper ring
    RotorCircuit.addElement(MLA_Resistor(Rbar),  [5*(iBar-1)+2, 5*(iBar-1)+3]);    % Additional resistance
end
% close ring
RotorCircuit.addElement(MLA_Resistor(Rring), [31, 34]);
RotorCircuit.addElement(MLA_Inductor(Lring), [34, 3]);
RotorCircuit.addElement(MLA_Resistor(Rring), [33, 35]);
RotorCircuit.addElement(MLA_Inductor(Lring), [35, 1]);
RotorCircuit.addElement(MLA_Resistor(Rbar),  [32, 33]);

for iBar = 1:7
    voltageProxyRotor(iBar) = MLA_VoltageSource(0);
    RotorCircuit.addElement(voltageProxyRotor(iBar), [5*(iBar-1)+1, 5*(iBar-1)+2], false)
end
RotorCircuit.updateLoops();

for iBar = 1:7
    phases.Regions = iBar+2;
    phases.Direction = 1;
    Bar(iBar) = MLA_SolidConductor(RotorBars, phases, RotorCircuit, voltageProxyRotor(iBar));
end

% Rotor System
Rotor = EQS_System();
Rotor.addElement(RotorField);
Rotor.addElement(RotorCircuit);
for iBar = 1:7
Rotor.addElement(Bar(iBar));
end 

% Stator Field
% Discretization
StatorField = FEM_RegionMagnetic(0.1, "Symmetry", 4);
StatorField.importSurface("StatorDIS_1.msh", "Scaling", 1e-3);
% Materials
StatorField.resetMaterials(); 
StatorCore = MAT_Isovac_800_50A(StatorField, 1);
StatorCore.setLinear(true);
StatorAir = MAT_Air(StatorField, 2);
StatorWindings = MAT_Copper(StatorField, 3:20);
StatorWindings.setConductivity(0);
% Boundary Conditions
StatorField.resetBoundaryConditions()
FEM_BCdirichlet(StatorField, 1);
FEM_BCantiPeriodic(StatorField, 3, 4);

%% Stator Circuit
f_stator = 50;                     % frequency
pp = 2;                            % pole pairs
poles = pp*2;
sineWave = @(Vpeak, omega, phi) @(t) Vpeak* sin(omega*t + phi);

Vmax = 325/poles;     % fundamental is 325 V, adjusted for quarter model
Rst = 2.329852/poles;
Lst = 0.1e-3;
omega = 2*pi*f_stator;

StatorCircuit = MLA();

VoltageSourceU = MLA_VoltageSource(sineWave(Vmax, omega, 0));
VoltageSourceV = MLA_VoltageSource(sineWave(Vmax, omega, -2/3*pi));
VoltageSourceW = MLA_VoltageSource(sineWave(Vmax, omega, 2/3*pi));

StatorCircuit.addElement(VoltageSourceU, [0, 1]);
StatorCircuit.addElement(VoltageSourceV, [0, 4]);
StatorCircuit.addElement(VoltageSourceW, [0, 7]);
StatorCircuit.addElement(MLA_Resistor(Rst), [1, 2]);
StatorCircuit.addElement(MLA_Resistor(Rst), [4, 5]);
StatorCircuit.addElement(MLA_Resistor(Rst), [7, 8]);
StatorCircuit.addElement(MLA_Inductor(Lst), [2, 3]);
StatorCircuit.addElement(MLA_Inductor(Lst), [5, 6]);
StatorCircuit.addElement(MLA_Inductor(Lst), [8, 9]);

VPs1 = MLA_VoltageSource(0);
StatorCircuit.addElement(VPs1, [3,10]);
VPs2 = MLA_VoltageSource(0);
StatorCircuit.addElement(VPs2, [6,10]);
VPs3 = MLA_VoltageSource(0);
StatorCircuit.addElement(VPs3, [9,10]);

% Phase Definitions
phaseDefU(1).Regions = 3;       phaseDefU(1).Direction = 1;
phaseDefU(2).Regions = 4;       phaseDefU(2).Direction = 1;
phaseDefU(3).Regions = 6;       phaseDefU(3).Direction = 1;
phaseDefU(4).Regions = 8;       phaseDefU(4).Direction = 1;
phaseDefU(5).Regions = 17;      phaseDefU(5).Direction = -1;
phaseDefU(6).Regions = 19;      phaseDefU(6).Direction = -1;

phaseDefW(1).Regions = 5;       phaseDefW(1).Direction = -1;
phaseDefW(2).Regions = 7;       phaseDefW(2).Direction = -1;
phaseDefW(3).Regions = 9;       phaseDefW(3).Direction = -1;
phaseDefW(4).Regions = 10;      phaseDefW(4).Direction = -1;
phaseDefW(5).Regions = 12;      phaseDefW(5).Direction = -1;
phaseDefW(6).Regions = 14;      phaseDefW(6).Direction = -1;

phaseDefV(1).Regions = 11;      phaseDefV(1).Direction = 1;
phaseDefV(2).Regions = 13;      phaseDefV(2).Direction = 1;
phaseDefV(3).Regions = 15;      phaseDefV(3).Direction = 1;
phaseDefV(4).Regions = 16;      phaseDefV(4).Direction = 1;
phaseDefV(5).Regions = 18;      phaseDefV(5).Direction = 1;
phaseDefV(6).Regions = 20;      phaseDefV(6).Direction = 1;

% Stranded Conductor Coupling
nWind = 18;
PhaseU = MLA_StrandedConductor(StatorWindings, phaseDefU, StatorCircuit, VPs1, "NumberWindings", nWind, "PlotColor", TUDa_getColor("9c"));
PhaseV = MLA_StrandedConductor(StatorWindings, phaseDefV, StatorCircuit, VPs2, "NumberWindings", nWind, "PlotColor", TUDa_getColor("4c"));
PhaseW = MLA_StrandedConductor(StatorWindings, phaseDefW, StatorCircuit, VPs3, "NumberWindings", nWind, "PlotColor", TUDa_getColor("1c"));

% Stator
Stator = EQS_System();
Stator.addElement(StatorField);
Stator.addElement(StatorCircuit);
Stator.addElement(PhaseU);
Stator.addElement(PhaseV);
Stator.addElement(PhaseW);

Coupling = CPL_HarmonicMortaring(RotorField, 2, StatorField, 2);
Coupling.setHarmonics("automatic", "SymmetryType", "antiperiodic");

% Full Simulation
MotorSim = EQS_System();
MotorSim.addElement(Rotor);
MotorSim.addElement(Stator);
MotorSim.addElement(Coupling);

%% No-Load test
Stator.setFundamentalFrequency(f_stator);
Coupling.setFundamentalFrequency(f_stator);
Rotor.setFundamentalFrequency(1e-10);
MotorSim.solveHarmonic("Verbose", true);

%% automatic testing: energy sanity check
Pcu = StatorCircuit.Elements(5).Element.Solution.PowerLoss + StatorCircuit.Elements(6).Element.Solution.PowerLoss + StatorCircuit.Elements(7).Element.Solution.PowerLoss;
Pfe = StatorCore.Solution.PowerLoss;
Pin = VoltageSourceU.Solution.Power + VoltageSourceV.Solution.Power + VoltageSourceW.Solution.Power;
Perror = mean(Pin+Pcu+Pfe);
assert(Perror < 1e-7)

%% Locked rotor test
MotorSim.setFundamentalFrequency(f_stator);
MotorSim.solveHarmonic("Verbose", true);

%% automatic testing: energy sanity check
Pcu = StatorCircuit.Elements(5).Element.Solution.PowerLoss + StatorCircuit.Elements(6).Element.Solution.PowerLoss + StatorCircuit.Elements(7).Element.Solution.PowerLoss;
for iResistor = 1:numel(RotorCircuit.Elements)
    if isa(RotorCircuit.Elements(iResistor).Element, "MLA_Resistor")
        Pcu = Pcu + RotorCircuit.Elements(iResistor).Element.Solution.PowerLoss;
    end
end
for iBar = 1:numel(Bar)
    Pcu = Pcu + Bar(iBar).Solution.PowerLoss;
end

Pfe = StatorCore.Solution.PowerLoss + RotorCore.Solution.PowerLoss;
Pin = VoltageSourceU.Solution.Power + VoltageSourceV.Solution.Power + VoltageSourceW.Solution.Power;
Perror = mean(Pin+Pcu+Pfe);
assert(Perror < 1e-7)