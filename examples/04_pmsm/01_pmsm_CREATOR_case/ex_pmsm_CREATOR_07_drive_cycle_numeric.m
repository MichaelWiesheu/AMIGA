clear all; close all; clc;
restoredefaultpath;

addpath(genpath("../../../"));

%% drive cycle analysis for the PMSM CREATOR motor
% the fully coupled model is simulated with 
% - rotor field
% - stator field
% - coupling + rotational motion
% - stator circuit
% - control
% 
% some simplifications are made for faster simulations:
% - the basic setup is repeated with a coarser grid 
% - materials are set to linear

%% Rotor
% Geometry
[srfRotor, regionsRotor, boundariesRotor, paramsRotor] = GEO_SPMrotor_1(preview=false);
% Discretization
Rotor = IGA_RegionMagnetic([4, 4], [2, 2], 30.1e-3);
Rotor.importSurface(srfRotor, regionsRotor, boundariesRotor);
% Materials
Rotor.resetMaterials();
RotorCore = MAT_Isovac_250_35A(Rotor, 1);
RotorCore.setLinear(true);
MAT_Air(Rotor, 2);
Magnet1 = MAT_Magnetic(Rotor, 3, "MagnetizationDirection", @(x,y) atan2(y,x), "Remanence", 0.41, "RelativePermeability", 1.1, "Conductivity", 0, "PlotColor", TUDa_getColor("3d"));
Magnet2 = MAT_Magnetic(Rotor, 4, "MagnetizationDirection", @(x,y) atan2(y,x)+pi, "Remanence", 0.41, "RelativePermeability", 1.1, "Conductivity", 0, "PlotColor", TUDa_getColor("3d"));
% Boundary Conditions
Rotor.resetBoundaryConditions()
IGA_BCdirichlet(Rotor, 1);
IGA_BCperiodic(Rotor, 3, 4);

%% Stator
[srfStator, regionsStator, boundariesStator, paramsStator] = GEO_CONstator_1(preview=false, LumpWindings=false);
% Discretization
Stator = IGA_RegionMagnetic([2, 2], [2, 2], 30.1e-3);
Stator.importSurface(srfStator, regionsStator, boundariesStator);
% Materials
Stator.resetMaterials();
StatorCore = MAT_Isovac_250_35A(Stator, 1);
StatorCore.setLinear(true);
MAT_Air(Stator, 2);
StatorWindings = MAT_Copper(Stator, 3:8);
StatorWindings.setConductivity(0);
% Boundary Conditions
Stator.resetBoundaryConditions()
IGA_BCdirichlet(Stator, 1);
IGA_BCperiodic(Stator, 3, 4);

%% Rotation
loadTorque = @(t) zeros(size(t));
Coupling = ROT_HarmonicMortaring(Rotor, 2, Stator, 2, "LoadFunction", loadTorque, ...
    "FrictionCoefficient", 0.0068e-3, "Inertia", 0.00011348, "Symmetry", 2);
Coupling.setHarmonics("automatic", "SymmetryType", "periodic", "IncludeOffset", true);

% coupling without rotation for calculating initial conditions
CouplingStatic = CPL_HarmonicMortaring(Rotor, 2, Stator, 2);
CouplingStatic.setHarmonics("automatic", "SymmetryType", "periodic", "IncludeOffset", true);

%% Circuit
StatorCircuit = MNA();
StatorCircuit.addNodes(0:7);

VoltageU = MNA_VoltageSource(0);
VoltageV = MNA_VoltageSource(0);
VoltageW = MNA_VoltageSource(0);
Rst = 8.95/2;

StatorCircuit.addElement(VoltageU, [1, 0]);
StatorCircuit.addElement(VoltageV, [2, 0]);
StatorCircuit.addElement(VoltageW, [3, 0]);

StatorCircuit.addElement(MNA_Resistor(Rst), [1, 4]);
StatorCircuit.addElement(MNA_Resistor(Rst), [2, 5]);
StatorCircuit.addElement(MNA_Resistor(Rst), [3, 6]);

%% Stranded Conductor Coupling
NumberWindings = 328;

phaseDefU(1).Regions = 3;        phaseDefU(1).Direction = -1;
phaseDefU(2).Regions = 6;        phaseDefU(2).Direction = 1;
phaseDefV(1).Regions = 5;        phaseDefV(1).Direction = -1;
phaseDefV(2).Regions = 8;        phaseDefV(2).Direction = 1;
phaseDefW(1).Regions = 7;        phaseDefW(1).Direction = -1;
phaseDefW(2).Regions = 4;        phaseDefW(2).Direction = 1;

PhaseU = MNA_StrandedConductor(StatorWindings, phaseDefU, StatorCircuit, [4,7], "NumberWindings", NumberWindings, "Resistance", 0, "PlotColor", TUDa_getColor("9c"));
PhaseV = MNA_StrandedConductor(StatorWindings, phaseDefV, StatorCircuit, [5,7], "NumberWindings", NumberWindings, "Resistance", 0, "PlotColor", TUDa_getColor("4c"));
PhaseW = MNA_StrandedConductor(StatorWindings, phaseDefW, StatorCircuit, [6,7], "NumberWindings", NumberWindings, "Resistance", 0, "PlotColor", TUDa_getColor("1c"));

%% Controller System
SpeedData = readtable("data/drive_cycle_data.txt");

omega_ref_fun = @(t) interp1(SpeedData.time, SpeedData.omega, t, 'linear');
SpeedController = FOC_SpeedControl(omega_ref_fun, "Ki_omega", 0.008, "Kp_omega", 0.015);

load("data/MTPA_curve.mat")
TorqueController = FOC_MTPA_Table(SpeedController, TrefValues, IdValues, IqValues);

CurrentController = FOC_CurrentControl(TorqueController, "Ki_d", 6200, "Ki_q", 6200, "Kp_d", 200, "Kp_q", 200);
DQ_UVW = FOC_DQ_UVW(CurrentController, Coupling, "PP", 2, "ZeroPhase", deg2rad(15));
UVW_Voltage = FOC_VoltageSet(DQ_UVW, VoltageU, VoltageV, VoltageW);

CurrentExtract = FOC_CurrentExtract(PhaseU, PhaseV, PhaseW);
UVW_DQ = FOC_UVW_DQ(CurrentExtract, Coupling, "PP", 2, "ZeroPhase", deg2rad(15));
FeedForward = FOC_FeedForward(CurrentController, Coupling, UVW_DQ, "Ld", 0.2051, "Lq", 0.3366, "PsiPM", 0.1144, "PP", 2);
CurrentSet = FOC_CurrentSet(UVW_DQ, CurrentController);
SpeedSet = FOC_SpeedSet(SpeedController, Coupling);

%% Fully coupled system
Solver = EQS_System();
Solver.addElement(Rotor);
Solver.addElement(Stator);
Solver.addElement(Coupling);
Solver.addElement(StatorCircuit);
Solver.addElement(PhaseU);
Solver.addElement(PhaseV);
Solver.addElement(PhaseW);

Solver.addElement(SpeedController);
Solver.addElement(TorqueController);
Solver.addElement(CurrentController);
Solver.addElement(DQ_UVW);
Solver.addElement(UVW_Voltage);

Solver.addElement(CurrentExtract);
Solver.addElement(UVW_DQ);
Solver.addElement(FeedForward);
Solver.addElement(CurrentSet);
Solver.addElement(SpeedSet);

%% settings and static initial conditions
StaticSolver = PMSM_MotorClass(Rotor, Stator, CouplingStatic);
StaticSolver.solveStatic();

opts.Step = 1e-4;
opts.FunctionTolerance = 1e-10;
opts.MaxNewton = 30;
y0 = zeros(Solver.NumberDOF, 1);
y0(1:StaticSolver.NumberDOF) = StaticSolver.Solution.Values;

%% transient solve (takes some minutes)
Solver.solveTransient([0, 1], y0, @odeIE_sys, opts);

%% postprocessing
CurrentController.plotSolution();
Coupling.plotSolution();
SpeedController.plotSolution();
TorqueController.plotSolution();

%% write to gif
% Rotor.plotScalar("MagneticFluxDensity", 0, "FlattenPlot",true);
% Stator.plotScalar("MagneticFluxDensity", 0, "FlattenPlot",true);
% Rotor.plotBoundary(0, "FigureName", "MagneticFluxDensity")
% Stator.plotBoundary(0,"FigureName", "MagneticFluxDensity")
% Rotor.plotVector("MagneticFluxDensity", 0);
% Stator.plotVector("MagneticFluxDensity", 0);
% 
% axis equal
% xlim([-0.058, 0.058])
% ylim([-0.058, 0.058])
% 
% % axis off
% set(gca,'xtick',[])
% set(gca,'ytick',[])
% 
% ts = linspace(Rotor.Solution.Time(1), Rotor.Solution.Time(end), 100);
% progressbar("writing gif")
% for ti = 1:numel(ts)
%     t = ts(ti);
%     Rotor.plotScalar("MagneticFluxDensity", t, "FlattenPlot",true, "FocusFigure", false);
%     Stator.plotScalar("MagneticFluxDensity", t, "FlattenPlot",true, "FocusFigure", false);
%     Rotor.plotVector("MagneticFluxDensity", t, "FocusFigure", false);
%     Stator.plotVector("MagneticFluxDensity", t, "FocusFigure", false);
%     Rotor.plotBoundary(t, "FigureName", "MagneticFluxDensity", "FocusFigure", false)
%     Stator.plotBoundary(t, "FigureName", "MagneticFluxDensity", "FocusFigure", false)
%     drawnow();
%     write2gif(gca, ti, "FileName", "MFD.gif")
%     % exportgraphics(gcf, sprintf( 'pmsm_control%04d.png', ti))
%     progressbar(ti/numel(ts))
% end
% progressbar("done")
