clear all; close all; clc

restoredefaultpath
addpath(genpath("../../"));

%% Analytic Function:
u_analytic = @(x, y) (-x-y).*(x-y);
rhs = @(x,y) ones(size(x)) * 0;

%%
r1 = 1;
r21 = 2;
srf1(1) = nrbruled(nrbcirc(r1, [0,0], 0, pi/2), nrbcirc(r21, [0,0], 0, pi/2));

r22 = 2.1;
r3 = 3;
srf2(1) = nrbruled(nrbcirc(r22, [0,0], 0, pi/2), nrbcirc(r3, [0,0], 0, pi/2));
nu = 1e4;

%%
Region1 = IGA_RegionMagnetic([10, 10], [2,2], 0.5);
Region1.importSurface(srf1);
Region1.calculatePlotPoints([15, 15]);
%
Air1 = MAT_Air(Region1, 1);
Air1.Mu0 = nu^-1;
%
Region1.resetBoundaryConditions()
IGA_BCdirichlet(Region1, [3], value=u_analytic);
IGA_BCantiPeriodic(Region1, [2], [1]);

%%
Region2 = IGA_RegionMagnetic([10, 10], [2,2], 0.5);
Region2.importSurface(srf2);
Region2.calculatePlotPoints([15, 15]);
%
Air2 = MAT_Air(Region2, 1);
Air2.Mu0 = nu^-1;
%
Region2.resetBoundaryConditions()
IGA_BCdirichlet(Region2, [4], value=u_analytic);
IGA_BCantiPeriodic(Region2, [2], [1]);

%%
Region1.plotGeometry();
Region2.plotGeometry();

%%
Coupling = CPL_AirGapElement(Region1, [4], Region2, [3], "MaterialParameter", nu);
% Coupling = CPL_AirGapElementRed(Region1, [4], Region2, [3], "MaterialParameter", nu);
Coupling.setHarmonics("automatic", "SymmetryType", "antiperiodic");
%%

Sim = EQS_System();
Sim.addElement(Region1);
Sim.addElement(Region2);
Sim.addElement(Coupling);

Sim.solveStatic();

%%
Region1.plotScalar("MagneticVectorPotential")
Region2.plotScalar("MagneticVectorPotential")
Coupling.plotSolution([0, pi/2]);
hold on

[X,Y] = meshgrid(linspace(r1,r3,100), deg2rad(linspace(0,45,100)));
[Y,X] = pol2cart(Y,X);
hold on
Z = u_analytic(X, Y);
surf(X, Y, Z, "FaceColor", "red")
% shading interp
title("Analytic vs numerical solution")
legend(["Numeric 1", "Numeric 2", "Air Gap Element", "Analytical"]);

%%
L2Err1 = sp_l2_error(Region1.Spaces, Region1.Meshes, ...
    Region1.Solution.Values, u_analytic);

L2Err2 = sp_l2_error(Region2.Spaces, Region2.Meshes, ...
    Region2.Solution.Values, u_analytic);

fprintf('L2Error1: %f \n', L2Err1)
fprintf('L2Error2: %f \n', L2Err2)

assert(L2Err1<1e-2, 'Region 1 must not exceed the limit of 0.01')
assert(L2Err2<1e-2, 'Region 2 must not exceed the limit of 0.01')

%%
K = Sim.StiffnessMatrixReduced();
c = cond(full(K));
assert(c < 1e3, 'Condition number %g not smaller %g!', c, 1e3);

maxErr = full(max(K-K', [], "all"));
tol = 1e-10;
assert(maxErr < tol, 'Max error %g for symmetry not below tolerance %g!', maxErr, tol);