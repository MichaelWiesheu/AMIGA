clear all; close all; clc

restoredefaultpath
addpath(genpath("../../"));

%% Analytic Function:
% u_analytic = @(x, y) (-x-y).*(x-y);
% rhs = @(x,y) -ones(size(x)) * 0;
u_analytic = @(x, y) x.^3 + y.^3;
rhs = @(x,y) -6*x- 6*y;

%%
r1 = 1;
r2 = 2;
srf1(1) = nrbruled(nrbcirc(r1, [0,0], 0, pi), nrbcirc(r2, [0,0], 0, pi));
srf1(2) = nrbruled(nrbcirc(r1, [0,0], pi, 2*pi), nrbcirc(r2, [0,0], pi, 2*pi));

%%
l = 0.5;
Region1 = IGA_RegionMagnetic([25, 25], [7, 7], l);
Region1.importSurface(srf1);
Region1.calculatePlotPoints([15, 15]);

%%
Air = MAT_Air(Region1, [1,2]);
Air.Mu0 = 1;

%% BC
Region1.resetBoundaryConditions()
IGA_BCdirichlet(Region1, [1,3], Value=u_analytic);
IGA_BCdirichlet(Region1, [2,4], Value=u_analytic);

%%
Exc = EXC(Air, [1,2]);
Exc.setValue(rhs);

%%
Sim = EQS_System();
Sim.addElement(Region1);

Sim.solveStatic();

%%
Region1.plotScalar("MagneticVectorPotential")
hold on

[X,Y] = meshgrid(linspace(r1,r2,100), deg2rad(linspace(0,90*2,100)));
[Y,X] = pol2cart(Y,X);
hold on
Z = u_analytic(X, Y);
surf(X, Y, Z, "EdgeColor", "red")
% shading interp
title("Analytic vs numerical solution")
legend(["Numerical", "Analytical"]);

%%
L2Err = sp_l2_error(Region1.Spaces, Region1.Meshes, ...
    Region1.Solution.Values, u_analytic);

disp(['L2Error: ' num2str(L2Err)])

assert(L2Err<1e-3,'L2Error in region one must not exceed 0.001')

