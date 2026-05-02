clear all; close all; clc
restoredefaultpath

addpath(genpath("../../"));

%%
srf(1) = nrb4surf([0,0], [1,0], [0,1], [1,1]);
srf(2) = nrb4surf([1,0], [2,0], [1,1], [2,1]);

%%
Region = IGA_RegionMagnetic([20,20], [5,5], 1);
Region.importSurface(srf);

Iron = MAT_Magnetic(Region, 1, "RelativePermeability", 10);
Magnet = MAT_Magnetic(Region, 2, "MagnetizationDirection", 0, "FEMMname", "Cast Alnico 5 (LNG37)", "PlotColor", TUDa_getColor("3d"));
Iron.setConductivity(0);
Magnet.setConductivity(0);

IGA_BCdirichlet(Region, [2,5]);
IGA_BCfloating(Region, [3,6]);

%%
Region.plotGeometry();
Region.setEvaluationPoints([0.5; 0.5]);
Region.plotEvaluationPoints("Color", "red");

%%
Region.solveStatic();
B_FEM = Region.Solution.EvaluationBmag;

%%
Region.plotMagneticFluxDensity();

%%
nu = Iron.getReluctivity;
func = @(B) ppval(Magnet.HofBspline, B) + nu*B - Magnet.Coercivity;

B_ana = fsolve(func, 0);

assert(abs(B_ana-B_FEM) < 1e-12);