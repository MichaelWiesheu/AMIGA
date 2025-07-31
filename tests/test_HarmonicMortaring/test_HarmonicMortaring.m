clear all; close all; clc

restoredefaultpath
addpath(genpath("../../"));

%%
r1 = 0.5;
r2 = 1;
r3 = 1.5;
srf1 = nrbruled(nrbcirc(r1, [0,0], 0, pi/2), nrbcirc(r2, [0,0], 0, pi/2));
srf2 = nrbruled(nrbcirc(r2, [0,0], 0, pi/2), nrbcirc(r3, [0,0], 0, pi/2));

%%
l = 2;
Region1 = IGA_RegionMagnetic([10, 10], [3,3], l);
Region1.importSurface(srf1);
Region1.calculatePlotPoints([15, 15]);

%%
Region2 = IGA_RegionMagnetic([10, 10], [3,3], l);
Region2.importSurface(srf2);
Region2.calculatePlotPoints([15, 15]);

%%
Air1 = MAT_Air(Region1, 1);
Air2 = MAT_Air(Region2, 1);
matParam = 1;
Air1.Mu0 = matParam;
Air2.Mu0 = matParam;

%%
Region1.resetBoundaryConditions()
IGA_BCdirichlet(Region1, 3);
IGA_BCantiPeriodic(Region1, 1, 2);

Region2.resetBoundaryConditions()
IGA_BCdirichlet(Region2, 4);
IGA_BCantiPeriodic(Region2, 1, 2);

%%
Coupling = CPL_HarmonicMortaring(Region1, 4, Region2, 3, "MaterialParameter", matParam);
nharm = 6;
poles = 4;
SinValues = 2:poles:nharm*poles;
CosValues = [2:poles:nharm*poles];
Coupling.setHarmonics("manual", "SinValues", SinValues,"CosValues", CosValues);

%%
Sim = EQS_System();
Sim.addElement(Region1);
Sim.addElement(Region2);
Sim.addElement(Coupling);

%%
u_analytic = @(x, y) (x.^2 + y.^2 - r1^2).*(x.^2 + y.^2 - r3^2).*(-x-y).*(x-y);
rhs = @(x,y) -(12*r1^2*x.^2 - 12*r1^2.*y.^2 + 12*r3^2.*x.^2 - 12*r3^2.*y.^2 - 32*x.^4 + 32*y.^4);

Exc1 = EXC(Air1, 1);
Exc1.setValue(rhs);

Exc2 = EXC(Air2, 1);
Exc2.setValue(rhs);

%%
Sim.solveStatic();

%%
figure(19)
[X,Y] = meshgrid(linspace(r1,r3,100), deg2rad(linspace(0,90,100)));
[Y,X] = pol2cart(Y,X);
hold on
Z = u_analytic(X, Y);
surf(X, Y, Z)
shading interp
axis equal
title("Analytic solution")

%%
figure(20);
samp = {linspace(0, 1, 20), linspace(0, 1, 20)};

y = Region1.Solution.Values;
space = Region1.Spaces.sp_patch{1};
geometry = Region1.Geometry(1);
[u_eval, F_geo] = sp_eval (y, space, geometry, samp);
[X, Y] = deal (squeeze(F_geo(1,:,:)), squeeze(F_geo(2,:,:)));
hold on
Z = u_analytic(X, Y);
surf(X, Y, Z, 'FaceColor','green')  
surf (X, Y, u_eval, 'FaceColor','red');

y = Region2.Solution.Values;
space = Region2.Spaces.sp_patch{1};
geometry = Region2.Geometry(1);
[u_eval, F_geo] = sp_eval (y, space, geometry, samp);
[X, Y] = deal (squeeze(F_geo(1,:,:)), squeeze(F_geo(2,:,:)));
hold on
Z = u_analytic(X, Y);
surf(X, Y, Z, 'FaceColor','green')
surf (X, Y, u_eval, 'FaceColor','red');
legend(["Analytical Region1", "Numerical Region1", "Analytical Region2", "Numerical Region2"])

%%
L2Err1 = sp_l2_error(Region1.Spaces.sp_patch{1}, Region1.Meshes.msh_patch{1}, ...
    Region1.Solution.Values, u_analytic);

L2Err2 = sp_l2_error(Region2.Spaces.sp_patch{1}, Region2.Meshes.msh_patch{1}, ...
    Region2.Solution.Values, u_analytic)

disp(['L2Error1: ' num2str(L2Err1)])

disp(['L2Error2: ' num2str(L2Err2)])

assert(L2Err1<1e-4, 'L2Error of Region1 must not exceed 0.001')
assert(L2Err2<1e-4, 'L2Error of Region2 must not exceed 0.001')