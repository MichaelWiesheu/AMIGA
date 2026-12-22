clear all; close all; clc

restoredefaultpath
addpath(genpath("../../"));

%% Analytic Function:
% u_analytic = @(x, y) (-x-y).*(x-y);
% rhs = @(x,y) -ones(size(x)) * 0;
u_analytic = @(x, y) x.^3 + y.^3;
rhs = @(x,y) -6*x- 6*y;

%% 
Region1 = FEM_RegionMagnetic(0.5, "Symmetry", 0.5);
Region1.importSurface("meshesFEM/disc1_05.msh");

%%

Air = MAT_Air(Region1, 1);
Air.Mu0 = 1;

Region1.resetBoundaryConditions()
BCin = FEM_BCdirichlet(Region1, 1, Value=u_analytic);
BCout = FEM_BCdirichlet(Region1, 2, Value=u_analytic);

Exc = EXC(Air, 1);
Exc.setValue(rhs);

Region1.solveStatic();

L2Err = int_L2(Air.Space, Air.Mesh, Region1.Solution.Values, u_analytic);

Region1.plotScalar("MagneticVectorPotential", "EdgeColor", "black")
hold on
r1 = 0.5;
r2 = 1;
[X,Y] = meshgrid(linspace(r1,r2,100), deg2rad(linspace(0,90*2,100)));
[Y,X] = pol2cart(Y,X);
hold on
Z = u_analytic(X, Y);
surf(X, Y, Z, "EdgeColor", "red")
% shading interp
title("Analytic vs numerical solution")
legend(["Numerical", "Analytical"]);


assert(L2Err < 1e-2, 'Assure that L2 error is small');
