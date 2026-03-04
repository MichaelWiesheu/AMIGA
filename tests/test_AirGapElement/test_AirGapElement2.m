clear all; close all; clc

restoredefaultpath
addpath(genpath("../../"));

%% Analytic Function:
u_analytic = @(x, y) (-2*x-y).*(x-2*y) + 3*x + 7*y +3;
% u_analytic = @(x, y) (-x-y).*(x-y);
rhs = @(x,y) ones(size(x)) * 0;

%%
r1 = 1;
r21 = 2;
srf1(1) = nrbruled(nrbcirc(r1, [0,0], 0, pi), nrbcirc(r21, [0,0], 0, pi));
srf1(2) = nrbruled(nrbcirc(r1, [0,0], pi, 2*pi), nrbcirc(r21, [0,0], pi, 2*pi));

r22 = 2.1;
r3 = 3;
srf2(1) = nrbruled(nrbcirc(r22, [0,0], 0, pi), nrbcirc(r3, [0,0], 0, pi));
srf2(2) = nrbruled(nrbcirc(r22, [0,0], pi, 2*pi), nrbcirc(r3, [0,0], pi, 2*pi));
nu = 200;
%%
Region1 = IGA_RegionMagnetic([25, 25], [2,2], 1);
Region1.importSurface(srf1);
Region1.calculatePlotPoints([15, 15]);
Air1 = MAT_Air(Region1, [1,2]);
Air1.Mu0 = nu^-1;

Region1.resetBoundaryConditions()
IGA_BCdirichlet(Region1, [1,3], value=u_analytic);

%%
Region2 = IGA_RegionMagnetic([25, 25], [2,2], 1);
Region2.importSurface(srf2);
Region2.calculatePlotPoints([15, 15]);

Air2 = MAT_Air(Region2, [1,2]);
Air2.Mu0 = nu^-1;

Region2.resetBoundaryConditions()
IGA_BCdirichlet(Region2, [2,4], value=u_analytic);

%%
Region1.plotGeometry();
Region2.plotGeometry();

%%
% Coupling = CPL_AirGapElement(Region1, [2,4], Region2, [1,3], "MaterialParameter", nu);
Coupling = CPL_AirGapElementRed(Region1, [2,4], Region2, [1,3], "MaterialParameter", nu);
Coupling.setHarmonics("manual", "SinValues", [1,2,3,5,6,7,13], "CosValues", 0:40);
% Coupling.setHarmonics("manual", "SinValues", 1:40, "CosValues", 0:40);

%%

Sim = EQS_System();
Sim.addElement(Region1);
Sim.addElement(Region2);
Sim.addElement(Coupling);

Sim.solveStatic();

%%
Region1.plotScalar("MagneticVectorPotential")
Region2.plotScalar("MagneticVectorPotential")
Coupling.plotSolution();
hold on

[X,Y] = meshgrid(linspace(r1,r3,100), deg2rad(linspace(0,90*2,100)));
[Y,X] = pol2cart(Y,X);
hold on
Z = u_analytic(X, Y);
surf(X, Y, Z, "FaceColor", "red")
% shading interp
title("Analytic vs numerical solution")
legend(["Numeric 1", "Numeric 2", "Air Gap Element", "Analytical"]);

%%
L2Err1 = int_L2(Air1.Space, Air1.Mesh, Air1.Solution.Values, u_analytic);
L2Err2 = int_L2(Air2.Space, Air2.Mesh, Air2.Solution.Values, u_analytic);

disp(['L2Error1: ', num2str(L2Err1)])

disp(['L2Error2: ', num2str(L2Err2)])

assert(L2Err1<1e-3, 'Region 1 must not exceed the limit of 0.001')
assert(L2Err2<1e-3, 'Region 2 must not exceed the limit of 0.001')
