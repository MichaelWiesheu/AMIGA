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
f = 50;
V = 30;
VoltageFun = @(t) V*sin(2*pi*f*t);
VoltageSource = MNA_VoltageSource(VoltageFun);
Source.addElement(VoltageSource, [1,0]);

Rectifier = MNA();
Rectifier.addNodes(0:3);
D1 = MNA_Diode();
D2 = MNA_Diode();
D3 = MNA_Diode();
D4 = MNA_Diode();
RLoad = MNA_Resistor(100);
RLoad.Name = "Load";

Rectifier.addElement(D1, [1,2])
Rectifier.addElement(D2, [0,2])
Rectifier.addElement(D3, [3,1])
Rectifier.addElement(D4, [3,0])
Rectifier.addElement(RLoad, [2,3])

%% Stranded Conductors
N1 = 90;
N2 = 260;
Area = Windings.getArea()/2;
sigma = 59600000;
Rcoil1 = N1/sigma/Area;
Rcoil2 = N2/sigma/Area;

phasesL(1).Regions = 2; phasesL(1).Direction = 1;
phasesL(2).Regions = 1; phasesL(2).Direction = -1;
CoilLeft = MNA_StrandedConductor(Windings, phasesL, Source, [1, 0], "NumberWindings", N1, "PlotColor", TUDa_getColor("2a"), "Resistance", Rcoil1);
CoilLeft.Name = "Left Coil";

phasesR(1).Regions = 3; phasesR(1).Direction = 1;
phasesR(2).Regions = 4; phasesR(2).Direction = -1;
CoilRight = MNA_StrandedConductor(Windings, phasesR, Rectifier, [1, 0], "NumberWindings", N2, "PlotColor", TUDa_getColor("5a"), "Resistance", Rcoil2);
CoilRight.Name = "Right Coil";

%% Field Circuit Coupling
CoupledSim = EQS_System();
CoupledSim.addElement(TrafoField);
CoupledSim.addElement(Rectifier);
CoupledSim.addElement(Source);
CoupledSim.addElement(CoilRight);
CoupledSim.addElement(CoilLeft);

%%
TrafoField.plotGeometry("EdgeColor", [0.3,0.3,0.3]);
CoilLeft.plotWindingCurrent("RadialPlot", false);
CoilRight.plotWindingCurrent("RadialPlot", false);

%% Transient Simulation
nFreq = 2;
tSpan = [0, 1/f*nFreq];
options.Step = 5e-4;
CoupledSim.solveTransient(tSpan, [], @odeIE_sys, options)

%% Postprocessing
for t = TrafoField.Solution.Time
    TrafoField.plotMagneticFluxDensity(t);
    title(sprintf("Magnetif Flux Density at t = %.1f ms", t*1000));
end
%%
TrafoField.plotScalar("LossDensity", 0, "FlattenPlot", true);
TrafoField.plotBoundary(0, "FigureName", "LossDensity");
axis equal
axis tight
colorbar
clim([-1,1]*1e4)
for t = TrafoField.Solution.Time
    TrafoField.plotScalar("LossDensity", t, "FlattenPlot", true, "FocusFigure", false);
    drawnow();
    pause(0.05)
    title(sprintf("Loss Density at t = %.1f ms", t*1000));
end
%%
RLoad.plotSolution();
