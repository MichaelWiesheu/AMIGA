clear all; close all; clc

restoredefaultpath
addpath(genpath("../../"));

%%
srf(1) = nrbsquare([0,0], 1, 1);
srf(2) = nrbsquare([0,1], 1, 1);
srf(3) = nrbsquare([0,2], 1, 1);

%%
magSim = IGA_RegionMagnetic([3,3], [2,2], 1);
magSim.importSurface(srf);

%% Materials
magSim.resetMaterials()
Iron1 = MAT_Magnetic(magSim, 1, "RelativePermeability", 4000);
Iron2 = MAT_Magnetic(magSim, 3, "RelativePermeability", 4000);
Magnet1 = MAT_Magnetic(magSim, 2, "MagnetizationDirection", pi/2, "Remanence", 1.4, "PlotColor", TUDa_getColor("3d"));
magSim.setEvaluationPoints([0.5; 1.5])

%%
magSim.plotGeometry()
magSim.plotBoundaryNumbers()

%%
magSim.resetBoundaryConditions()
bc1 = IGA_BCfloating(magSim, [1,4,6]);
bc2 = IGA_BCdirichlet(magSim, [2,5,7], "value", 10);

%%
solver = EQS_System();
solver.addElement(magSim);
solver.solveStatic();
%%
magSim.plotMagneticFluxDensity(0);
%%
magSim.plotMagneticPotentialLines(40)

assert(abs(magSim.Solution.EvaluationBmag - 1.3993) < 1e-4)