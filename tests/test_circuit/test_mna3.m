clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../"));

%% Finite Element Field
TrafoField = FEM_RegionMagnetic(1.625*0.0254); % 1.625 inch depth * inch scaling
TrafoField.importFEMM_ans('mytransformer.ans', 'Scaling', 0.0254); % inch scaling
% Materials
TrafoField.resetMaterials()
Iron = MAT_Magnetic(TrafoField, [5,10], "Conductivity", 1e5, "RelativePermeability", 4000, "IsLinear", true, "PlotColor", [0.7,0.7,0.7]);
Air = MAT_Air(TrafoField, 6:9);
Copper = MAT_Copper(TrafoField, 1:4);
Copper.setConductivity(0);

% Boundary Conditions
TrafoField.resetBoundaryConditions()
FEM_BCdirichlet(TrafoField, [1,2,13,18,19,22]);

%% Source Circuit
f = 50;
V = 60;
VoltageFun = @(t) V*sin(2*pi*f*t);
VoltageSource = MNA_VoltageSource(@(t) VoltageFun(t));

Source = MNA();
Source.addNodes(0:1);
Source.addElement(VoltageSource, [1,0])

%% Load Circuit
RLoad = MNA_Resistor(100);
RLoad.Name = "Load";

Load = MNA();
Load.addNodes(0:1);
Load.addElement(RLoad, [1,0])

%% Field-Circuit Coupling: Stranded Conductors
phasesL(1).Regions = 3; phasesL(1).Direction = 1;
phasesL(2).Regions = 4; phasesL(2).Direction = -1;
CoilLeft = MNA_StrandedConductor(Copper, phasesL, Source, [1,0], "NumberWindings", 260, "PlotColor", TUDa_getColor("5a"));
CoilLeft.Name = "Left Coil";

phasesR(1).Regions = 2; phasesR(1).Direction = 1;
phasesR(2).Regions = 1; phasesR(2).Direction = -1;
CoilRight = MNA_StrandedConductor(Copper, phasesR, Load, [1,0], "NumberWindings", 90, "PlotColor", TUDa_getColor("2a"));
CoilRight.Name = "Right Coil";

%% Coupled System
CoupledSim = EQS_System();
CoupledSim.addElement(TrafoField);
CoupledSim.addElement(Load);
CoupledSim.addElement(Source);
CoupledSim.addElement(CoilRight);
CoupledSim.addElement(CoilLeft);

%% Transient Simulation
nFreq = 3;
tSpan = [0, 1/f*nFreq];
y0 = zeros(CoupledSim.NumberDOF, 1);
options.Step = 1e-3;

CoupledSim.solveTransient(tSpan, y0, @odeIE_sys, options)

%% Postprocessing
RLoad.plotSolution();
VoltageSource.plotSolution();
CoilRight.plotSolution();
CoilLeft.plotSolution();
