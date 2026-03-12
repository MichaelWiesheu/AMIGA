clear all; close all; clc
restoredefaultpath

addpath(genpath("../../"));

%%
srf(1) = nrb4surf([0,0], [3,0], [1,1], [2,1]);
srf(2) = nrbtform(srf(1), vectrans([1.5,1.5,0])*vecrotz(pi/2)*vectrans([-1.5,-1.5,0]));
srf(3) = nrbtform(srf(2), vectrans([1.5,1.5,0])*vecrotz(pi/2)*vectrans([-1.5,-1.5,0]));
srf(4) = nrbtform(srf(3), vectrans([1.5,1.5,0])*vecrotz(pi/2)*vectrans([-1.5,-1.5,0]));
srf(5) = nrb4surf([1,1], [2,1], [1,2], [2,2]);

for iSrf = 1:numel(srf)
    % srf(iSrf) = nrbtform(srf(iSrf), vectrans([-1.5,-1.25,0]));
end
%%

Region = IGA_RegionMagnetic([30,30], [4,4], 1);
Region.importSurface(srf);
Region.calculatePlotPoints([20,20]);

Iron = MAT_Magnetic(Region, 1:4, "RelativePermeability", 10);
Magnet = MAT_Magnetic(Region, 5, "MagnetizationDirection", 0, "FEMMname", "Cast Alnico 5 (LNG37)", "PlotColor", TUDa_getColor("3d"));

IGA_BCdirichlet(Region, 1:4);
%%
Region.plotGeometry();
Region.setEvaluationPointsParam([0.5, 0, 1; 0.5, 0.5, 1], [5, 5, 5]);
Region.plotEvaluationPoints("PlotNumbers", true);

%%
Region.NewtonTolerance = 1e-8;
Region.solveStatic();

B_IGA = Region.Solution.EvaluationBmag';
B_FEMM = [0.519564, 0.178879, 1.297];

assert(all(abs(Beval - B_FEMM) < 0.03));

%%
Region.plotMagneticFluxDensity();

%%
Region.plotScalar("Demagnetization", "FlattenPlot", true);
colorbar();
clim([0,1]);
