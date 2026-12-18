clear all; close all; clc
restoredefaultpath

addpath(genpath("../../"));

%%
% Simulation of benchmark transformer from FEMM, see
% https://www.femm.info/wiki/MyTransformer
% coupled to an electric network with load

%% Numerical Discretization
TrafoField = FEM_RegionMagnetic(1.625*0.0254); % 1.625 inch depth
TrafoField.importSurface("my_transformer.ans", "Scaling", 0.0254);
% Materials
TrafoField.resetMaterials()

Air = MAT_Air(TrafoField, 6:9);
Iron = MAT_Magnetic(TrafoField, [5,10], "FEMMname", "M-45 Steel");

Copper = MAT_Copper(TrafoField, 1:4);
Copper.setConductivity(0);

% Boundary Conditions
TrafoField.resetBoundaryConditions()
FEM_BCdirichlet(TrafoField, [1,2,13,18,19,22]);

%% Circuit
Source = MLA();
f = 60;
V = 120*sqrt(2);
VoltageFun = @(t) V*cos(2*pi*f*t);
Vsource = MLA_VoltageSource(VoltageFun);
Source.addElement(Vsource, [1,0]);

strandedProxySource = MLA_VoltageSource(0);
Source.addElement(strandedProxySource, [1,0]);

Load = MLA();
RLoad = MLA_Resistor(10);
RLoad.Name = "Load";

Load.addElement(RLoad, [1,0])

strandedProxyLoad = MLA_VoltageSource(0);
Load.addElement(strandedProxyLoad, [1,0]);

%% Stranded Conductors
N1 = 260;
N2 = 90;
Area = Copper.getArea()/2;
sigma = 59600000;
Rcoil1 = N1/sigma/Area;
Rcoil2 = N2/sigma/Area;

phasesL(1).Regions = 3; phasesL(1).Direction = 1;
phasesL(2).Regions = 4; phasesL(2).Direction = -1;
CoilPrimary = MLA_StrandedConductor(Copper, phasesL, Source, strandedProxySource, "NumberWindings", N1, "PlotColor", TUDa_getColor("1c"), "Resistance", Rcoil1);
CoilPrimary.Name = "Primary Coil";

phasesR(1).Regions = 2; phasesR(1).Direction = 1;
phasesR(2).Regions = 1; phasesR(2).Direction = -1;
CoilSecondary = MLA_StrandedConductor(Copper, phasesR, Load, strandedProxyLoad, "NumberWindings", N2, "PlotColor", TUDa_getColor("4c"), "Resistance", Rcoil2);
CoilSecondary.Name = "Secondary Coil";

%% Field Circuit Coupling
Trafo = EQS_System();
Trafo.addElement(TrafoField);
Trafo.addElement(Load);
Trafo.addElement(Source);
Trafo.addElement(CoilSecondary);
Trafo.addElement(CoilPrimary);

%%
TrafoField.plotGeometry("EdgeColor", [0.3,0.3,0.3]);
CoilPrimary.plotWindingCurrent("RadialPlot", false, "LineWidth", 5);
CoilSecondary.plotWindingCurrent("RadialPlot", false, "LineWidth", 5);

%% Harmonic solution
Trafo.setFundamentalFrequency(f);
Trafo.solveHarmonic("HarmonicsCos", 1:3, "HarmonicsSin", 1:3);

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
