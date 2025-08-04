clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../../"));

%%
% Simulation of benchmark transformer from FEMM, see
% https://www.femm.info/wiki/MyTransformer
% coupled to an electric network with rectifier

%% Numerical Discretization
TrafoSim = FEM_RegionMagnetic(1.625*0.0254); % 1.625 inch depth
TrafoSim.importFEMM_ans('mytransformer.ans', 0.0254);
% Materials
TrafoSim.resetMaterials()
Air = MAT_Air(TrafoSim, 6:9);
Iron = MAT_M27(TrafoSim, [5,10]);
Iron.setConductivity(0);
% Iron.setLinear(true);
Copper = MAT_Copper(TrafoSim, 1:4);
Copper.setConductivity(0);

% Boundary Conditions
TrafoSim.resetBoundaryConditions()
FEM_BCdirichlet(TrafoSim, [1,2,13,18,19,22]);

%% Circuit
Source = MNA();
f = 50;
R1 = 90/59600000/7.2e-5;
R2 = 260/59600000/7.2e-5;
V = 30;
VoltageFun = @(t) V*sin(2*pi*f*t);

D1 = MNA_Diode();
D2 = MNA_Diode();
D3 = MNA_Diode();
D4 = MNA_Diode();
RIn1 = MNA_Resistor(R1);    % TBD put this in MNA_StrandedConductor
RIn2 = MNA_Resistor(R2);
RLoad = MNA_Resistor(100);
RLoad.Name = "Load";
VoltageSource = MNA_VoltageSource(@(t)VoltageFun(t));

Source.addElement(RIn1, [3,4])
Source.addElement(VoltageSource, [3,6])
Source.Elements(1).Element.setZeroPotentialNode(6);

Rectifier = MNA();
Rectifier.addElement(D1, [1,2])
Rectifier.addElement(D2, [3,2])
Rectifier.addElement(D3, [4,1])
Rectifier.addElement(D4, [4,3])
Rectifier.addElement(RIn2, [1,5])
Rectifier.addElement(RLoad, [2,4])
Rectifier.Elements(1).Element.setZeroPotentialNode(3);

%% Stranded Conductors
phasesL(1).Regions = 2; phasesL(1).Direction = 1;
phasesL(2).Regions = 1; phasesL(2).Direction = -1;
CoilLeft = MNA_StrandedConductor(Copper, phasesL, Source, [4, 6], "NumberWindings", 90, "PlotColor", TUDa_getColor("2a"));
CoilLeft.Name = "Left Coil";

phasesR(1).Regions = 3; phasesR(1).Direction = 1;
phasesR(2).Regions = 4; phasesR(2).Direction = -1;
CoilRight = MNA_StrandedConductor(Copper, phasesR, Rectifier, [5, 3], "NumberWindings", 260, "PlotColor", TUDa_getColor("5a"));
CoilRight.Name = "Right Coil";

%% Field Circuit Coupling
CoupledSim = EQS_System();
CoupledSim.addElement(TrafoSim);
CoupledSim.addElement(Rectifier);
CoupledSim.addElement(Source);
CoupledSim.addElement(CoilRight);
CoupledSim.addElement(CoilLeft);

%%
TrafoSim.plotGeometry("EdgeColor", [0.3,0.3,0.3]);
CoilLeft.plotWindingCurrent("RadialPlot", false);
CoilRight.plotWindingCurrent("RadialPlot", false);

%% Transient Simulation
nFreq = 2;
tSpan = [0, 1/f*nFreq];
options.Step = 5e-4;
tic
CoupledSim.solveTransient(tSpan, [], @odeIE_sys, options)
toc
%% Postprocessing
step = 1;
for t = TrafoSim.Solution.Time
    TrafoSim.plotMagneticFluxDensity(t)
    axis padded
    title("Time: " +t + " s")
    drawnow()
    write2gif(gca, step, "FileName", "asdf.gif")
    step = step+1;
end
Rectifier.Elements(end).Element.plotSolution();