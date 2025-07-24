% clear all; close all; clc
% 
% restoredefaultpath
% addpath(genpath("../../"));
% 
% %% Analytic Function:
% 
% r1 = 1;
% r2 = 2;
% srf1(1) = nrbruled(nrbcirc(r1, [0,0], 0, pi), nrbcirc(r2, [0,0], 0, pi));
% srf1(2) = nrbruled(nrbcirc(r1, [0,0], pi, 2*pi), nrbcirc(r2, [0,0], pi, 2*pi));
% 
% %%
% Region1 = IGA_RegionThermal();
% Region1.importSurface(srf1);
% Region1.setProperties([3, 3], [2,2], 1);
% Region1.calculatePlotPoints([15, 15]);
% 
% %%
% Air = MAT_Air();
% % Air.Mu0 = 1;
% % Air.setKappa(1);
% Region1.setMaterial(Air, [1,2]);
% 
% %% BC
% Region1.resetBoundaryConditions()
% % Region1.addBoundaryCondition(IGA_BCdirichlet(Region1, [1,3], 270));
% % Region1.addBoundaryCondition(IGA_BCdirichlet(Region1, [2,4], 273.15));
% 
% Rob = IGA_Robin(Region1, [1,3], 263.15, 0, 0.1);
% Rob2 = IGA_Robin(Region1, [2,4], 0, 15, 0);
% 
% %%
% Sim = DAE_System();
% Sim.addElement(Region1);
% Sim.addElement(Rob);
% Sim.addElement(Rob2);
% 
% Sim.solveStatic(0, rand(Sim.NumberDOF, 1));
% 
% %%
% Region1.plotTemperature();
% 
% 
