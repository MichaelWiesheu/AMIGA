clear all; close all; clc

restoredefaultpath
addpath(genpath("../../"));

%%
r1 = 1;
r2 = 1.9;
r3 = 2.1;
r4 = 3;
srf1(1) = nrbruled(nrbcirc(r1, [0,0], 0, pi), nrbcirc(r2, [0,0], 0, pi));
srf1(2) = nrbruled(nrbcirc(r1, [0,0], pi, 2*pi), nrbcirc(r2, [0,0], pi, 2*pi));

srf2(1) = nrbruled(nrbcirc(r3, [0,0], 0, pi), nrbcirc(r4, [0,0], 0, pi));
srf2(2) = nrbruled(nrbcirc(r3, [0,0], pi, 2*pi), nrbcirc(r4, [0,0], pi, 2*pi));

%% 
% Analytic function
% u = A1 + A2 ln(r)
% with u(r1) = W1  and u(r4) = W4
% AG coupling at r2 and r3
W1 = 1; W2 = -2;
A2 = (W1 - W2)/(log(r1) - log(r4));
A1 = W1 - A2*log(r1);
u_analytic = @(x,y) A1 + A2*log(sqrt(x.^2 + y.^2));

%%
Region1 = IGA_RegionMagnetic([8, 8], [2,2], 1);
Region1.importSurface(srf1);
Region1.calculatePlotPoints([15, 15]);
%
AirR1 = MAT_Air(Region1, [1,2]);
%
Region1.resetBoundaryConditions()
IGA_BCdirichlet(Region1, [1,3], value=u_analytic);

%%
Region2 = IGA_RegionMagnetic([10, 10], [3,3], 1);
Region2.importSurface(srf2);
Region2.calculatePlotPoints([15, 15]);
%
AirR2 = MAT_Air(Region2, [1,2]);
%
Region2.resetBoundaryConditions()
IGA_BCdirichlet(Region2, [2,4], value=u_analytic);

%%
nu = 1/(4*pi*1e-7);
% AirR1.Mu0 = 1;
% AirR2.Mu0 = 1;
% nu = 1;
Coupling = CPL_AirGapElement(Region1, [2,4], Region2, [1,3], "MaterialParameter", nu);
% Coupling = CPL_AirGapElementRed(Region1, [2,4], Region2, [1,3], "MaterialParameter", nu);

Coupling.setHarmonics("manual", "SinValues", [5], "CosValues", [0,4,6,100]);
% Coupling.setHarmonics("manual", "SinValues", [1], "CosValues", [0,1]);


Sim = EQS_System();
Sim.addElement(Region1);
Sim.addElement(Region2);
Sim.addElement(Coupling);
%%
Sim.NewtonMaxIter = 1;
Sim.solveStatic();

%%
Region1.plotScalar("MagneticVectorPotential")
Region2.plotScalar("MagneticVectorPotential")

Coupling.plotSolution();

[X,Y] = meshgrid(linspace(r1,r4,100), deg2rad(linspace(0,90*2,100)));
[Y,X] = pol2cart(Y,X);
hold on
Z = u_analytic(X, Y);
surf(X, Y, Z, "EdgeColor", "green")
% shading interp
title("Analytic vs numerical solution")
legend(["Numeric 1", "Numeric 2", "Air Gap Element", "Analytical"]);

%%
L2Err1 = sp_l2_error(Region1.Spaces, Region1.Meshes, ...
    Region1.Solution.Values, u_analytic);

L2Err2 = sp_l2_error(Region2.Spaces, Region2.Meshes, ...
    Region2.Solution.Values, u_analytic);

disp(['L2Error1: ', num2str(L2Err1)])

disp(['L2Error2: ', num2str(L2Err2)])

assert(L2Err1<1e-4, 'Region 1 must not exceed the limit of 0.0001')
assert(L2Err2<1e-4, 'Region 2 must not exceed the limit of 0.0001')