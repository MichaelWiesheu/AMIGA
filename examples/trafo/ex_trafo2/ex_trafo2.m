clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../../"));

%%
% Simulation of benchmark transformer from FEMM, see
% https://www.femm.info/wiki/MyTransformer
% coupled to an electric network with rectifier

%% Numerical Discretization
TrafoField = FEM_RegionMagnetic(1.625*0.0254); % 1.625 inch depth
TrafoField.importFEMM_ans('mytransformer.ans', 0.0254);
% Materials
TrafoField.resetMaterials()

AirPockets = MAT_Air(TrafoField, 6:9);
IronCore = MAT_Magnetic(TrafoField, [5,10], "FEMMname", "M-45 Steel", "LaminationThickness", 0.635e-3, "FillFactor", 0.9);

Windings = MAT_Copper(TrafoField, 1:4);
Windings.setConductivity(0);

% Boundary Conditions
TrafoField.resetBoundaryConditions()
FEM_BCdirichlet(TrafoField, [1,2,13,18,19,22]);

%% Circuit
Source = MNA();
Source.addNodes(0:1);
f = 60;
V = 120*sqrt(2);
VoltageFun = @(t) V*cos(2*pi*f*t);
VoltageSource = MNA_VoltageSource(VoltageFun);
Source.addElement(VoltageSource, [1,0]);

Rectifier = MNA();
Rectifier.addNodes(0:1);
RLoad = MNA_Resistor(10);
RLoad.Name = "Load";

Rectifier.addElement(RLoad, [1,0])

%% Stranded Conductors
N1 = 260;
N2 = 90;
Area = Windings.getArea()/2;
sigma = 59600000;
Rcoil1 = N1/sigma/Area;
Rcoil2 = N2/sigma/Area;

phasesL(1).Regions = 2; phasesL(1).Direction = 1;
phasesL(2).Regions = 1; phasesL(2).Direction = -1;
CoilPrimary = MNA_StrandedConductor(Windings, phasesL, Source, [1, 0], "NumberWindings", N1, "PlotColor", TUDa_getColor("2a"), "Resistance", Rcoil1);
CoilPrimary.Name = "Primary Coil";

phasesR(1).Regions = 3; phasesR(1).Direction = 1;
phasesR(2).Regions = 4; phasesR(2).Direction = -1;
CoilSecondary = MNA_StrandedConductor(Windings, phasesR, Rectifier, [1, 0], "NumberWindings", N2, "PlotColor", TUDa_getColor("5a"), "Resistance", Rcoil2);
CoilSecondary.Name = "Secondary Coil";

%% Field Circuit Coupling
CoupledSim = EQS_System();
CoupledSim.addElement(TrafoField);
CoupledSim.addElement(Rectifier);
CoupledSim.addElement(Source);
CoupledSim.addElement(CoilSecondary);
CoupledSim.addElement(CoilPrimary);

%%
TrafoField.plotGeometry("EdgeColor", [0.3,0.3,0.3]);
CoilPrimary.plotWindingCurrent("RadialPlot", false);
CoilSecondary.plotWindingCurrent("RadialPlot", false);

%% Transient Simulation
rng(42);
y0 = rand(CoupledSim.NumberDOF, 6);
CoupledSim.getBCmatrices();
y0red = y0(CoupledSim.K, :);

CoupledSim.solveHarmonicBalance(1/f, y0red, [1:3], [1:3], 20);

%%
CoupledSim.setOmega(2*pi*f);
CoupledSim.solveHarmonicBalance1(y0, "HarmonicsCos", 1:3, "HarmonicsSin", 1:3, "NumberSamples", 20);

%%
PrimaryFFT = fourierForward(CoilPrimary.Solution.Current, 2);
PrimaryFundamental = PrimaryFFT(2)
CoilPrimary.plotSolution();

SecundaryFFT = fourierForward(CoilSecondary.Solution.Current, 2);
SecundaryFundamental = SecundaryFFT(2)
CoilSecondary.plotSolution();

%% Automatic testing with FEMM values
relErrPrimary = (PrimaryFundamental-(2.0446 - 0.1424*1i))/PrimaryFundamental;
relErrSecondary = (SecundaryFundamental-(-5.8061 + 0.0173i))/SecundaryFundamental;
assert(norm(relErrPrimary, "fro") < 2e-2)
assert(norm(relErrSecondary, "fro") < 2e-2)

%%
CoupledSim.setOmega(2*pi*f);

%%

mytimer("reset")
tic
F = CoupledSim.getHarmonicBalanceFunction([], "HarmonicsCos", 0:10, "HarmonicsSin", 1:10, "NumberSamples", 20);
toc

%%
y = rand(IronCore.Space.ndof, 11);

IronCore.getHarmonicBalanceFunction(y, "HarmonicsCos", 0:5, "HarmonicsSin", 1:5, "NumberSamples", 20);

%%
tic
J = IronCore.getHarmonicBalanceJacobian(y, "HarmonicsCos", 0:5, "HarmonicsSin", 1:5, "NumberSamples", 20);
toc

%%
rng(42);
y0 = rand(CoupledSim.NumberDOF, 11);

F0 = CoupledSim.getHarmonicBalanceFunction(y0, "HarmonicsCos", 0:5, "HarmonicsSin", 1:5, "NumberSamples", 20);

tic
J = CoupledSim.getHarmonicBalanceJacobian(y0, "HarmonicsCos", 0:5, "HarmonicsSin", 1:5, "NumberSamples", 20);
toc
%%
ind = 20;
y1 = y0;
Step = 1e-10;
y1(ind) = y1(ind) + Step;

F1 = CoupledSim.getHarmonicBalanceFunction(y1, "HarmonicsCos", 0:5, "HarmonicsSin", 1:5, "NumberSamples", 20);

%%
dFnum = (F1-F0)/Step;
dFana = full(J(:, ind));

dFnum = dFnum(dFnum~=0);
dFana = dFana(dFana~=0);

%%
