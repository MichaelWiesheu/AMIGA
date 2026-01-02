clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../../"));

%%
% Benchmark for inductance calculation for a nonlinear transformer from
% "Inductance computation by incremental finite element analysis" 
% https://ieeexplore.ieee.org/document/767144
% also used in a this publication here:
% "Computation of Differential Inductance and Flux Linkage Positional Derivative by a Sensitivity Approach"
% https://ieeexplore.ieee.org/document/5350685

%% Geometry Definition
[srf, regions, boundaries] = GEO_Transformer1(preview=false);

%% Numerical Discretization
TrafoSim = IGA_RegionMagnetic([3, 3], [2, 2], 0.1);
TrafoSim.importSurface(srf, regions, boundaries);
% Materials
TrafoSim.resetMaterials()
IronInf = MAT_Magnetic(TrafoSim, 1);
IronInf.setLinear(true);
IronInf.setRelativePermeability(10^9)
IronInf.setConductivity(0);
% Create Material with Quadratic relationship
Iron = MAT_Magnetic(TrafoSim, 2, "PlotColor", [0.4,0.4,0.4]);
Iron.Bvalues = linspace(0,10,1000);
Iron.Hvalues = 100*(Iron.Bvalues/2).^2;
Iron.fitHBspline()
Iron.setLinear(false);
Iron.setConductivity(0);

Copper = MAT_Copper(TrafoSim, 3:6);
Copper.setConductivity(0);

% Boundary Conditions
TrafoSim.resetBoundaryConditions()
IGA_BCdirichlet(TrafoSim, 1);
TrafoSim.plotGeometry()

%% Circuit
Source = MNA();
SourceCurrent = MNA_CurrentSource(200e-3);
Source.addElement(SourceCurrent, [1,2])

Load = MNA();
LoadCurrent = MNA_CurrentSource(25e-3);
Load.addElement(LoadCurrent, [1,2])

%% Stranded Conductor Coupling
phasesL(1).Regions = 3;  phasesL(1).Direction = -1;
phasesL(2).Regions = 4; phasesL(2).Direction = 1;
CoilOuter = MNA_StrandedConductor(Copper, phasesL, Source, [1, 2], "NumberWindings", 10);
CoilOuter.Name = "Outer Coil";

phasesR(1).Regions = 5; phasesR(1).Direction = -1;
phasesR(2).Regions = 6; phasesR(2).Direction = 1;
CoilInner = MNA_StrandedConductor(Copper, phasesR, Load, [1, 2], "NumberWindings", 20);
CoilInner.Name = "Inner Coil";

%% Field Circuit Coupled System
SimFull = EQS_System();
SimFull.addElement(TrafoSim);
SimFull.addElement(Load);
SimFull.addElement(Source);
SimFull.addElement(CoilOuter);
SimFull.addElement(CoilInner);

%% Solving
aField = SimFull.solveStatic();

%% Postprocessing
TrafoSim.plotMagneticFluxDensity();
TrafoSim.plotMagneticPotentialLines();

%% Indices
aInd = SimFull.getIndicesReduced(TrafoSim);
phiInd1 = SimFull.getIndicesReduced(Load);
phiInd2 = SimFull.getIndicesReduced(Source);
iInd1 = SimFull.getIndicesReduced(CoilOuter);
iInd2 = SimFull.getIndicesReduced(CoilInner);

%% Calculation of Inductance
K = SimFull.StiffnessMatrixReduced(0, aField(SimFull.K));
J = SimFull.JacobianMatrixReduced(0, aField(SimFull.K));
Kv = -J(aInd, aInd);
X = -K(aInd, [iInd1, iInd2]);

L = full(X'*(Kv\X))

%% Automated Testing
assert(norm(L- [0.4, 0.8; 0.8, 1.6], "fro") < 1e-4);