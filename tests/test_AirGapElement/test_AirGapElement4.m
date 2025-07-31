clear all; close all; clc

restoredefaultpath
addpath(genpath("../../"));

%% Test example with Analytic Function that has excitation on only some areas:
a = 0;
b = 3;
c = -1/4;
d = 2;
e = -35/16;
f = -151/64;
g = 93/16;

r = @(x,y) (x.^2 + y.^2).^0.5;
phi = @(x,y) atan2(y,x);
u_anaR = @(x,y) (e*r(x,y) + f./r(x,y) + g).* sin(phi(x,y));
u_anaA = @(x,y) (c*r(x,y) + d./r(x,y)).* sin(phi(x,y));
u_anaS = @(x,y) (a*r(x,y) + b./r(x,y) - 1).* sin(phi(x,y));

f_R = @(x,y) g./(r(x,y).^2).*sin(phi(x,y));
f_S = @(x,y) -1./(r(x,y).^2).*sin(phi(x,y));

gradf_Rr = @(x,y) (e - f./(r(x,y).^2)).*sin(phi(x,y));
gradf_Rphi = @(x,y) (e + f./r(x,y).^2 + g./r(x,y)).* cos(phi(x,y));

gradf_Sr = @(x,y) (a - b./(r(x,y).^2)).*sin(phi(x,y));
gradf_Sphi = @(x,y) (a + b./r(x,y).^2 - 1./r(x,y)).* cos(phi(x,y));

gradf_R = @(x,y) cat(1, reshape(cos(phi(x,y)).*gradf_Rr(x,y) - sin(phi(x,y)).*gradf_Rphi(x,y), [1, size(x)]), ...
    reshape(sin(phi(x,y)).*gradf_Rr(x,y) + cos(phi(x,y)).*gradf_Rphi(x,y), [1, size(x)]));

gradf_S = @(x,y) cat(1, reshape(cos(phi(x,y)).*gradf_Sr(x,y) - sin(phi(x,y)).*gradf_Sphi(x,y), [1, size(x)]), ...
    reshape(sin(phi(x,y)).*gradf_Sr(x,y) + cos(phi(x,y)).*gradf_Sphi(x,y), [1, size(x)]));

%% evaluation steps
epsilon = 1e-1;
Ncouple = 200;

rR = 1/2;
RR = 1.5;
rA = RR + epsilon;
rS = 2;
RS = 3;

srfR(1) = nrbruled(nrbcirc(rR, [0,0], 0, pi), nrbcirc(RR, [0,0], 0, pi));
srfR(2) = nrbruled(nrbcirc(rR, [0,0], pi, 2*pi), nrbcirc(RR, [0,0], pi, 2*pi));

srfS(1) = nrbruled(nrbcirc(rA, [0,0], 0, pi), nrbcirc(rS, [0,0], 0, pi));
srfS(2) = nrbruled(nrbcirc(rA, [0,0], pi, 2*pi), nrbcirc(rS, [0,0], pi, 2*pi));
srfS(3) = nrbruled(nrbcirc(rS, [0,0], 0, pi), nrbcirc(RS, [0,0], 0, pi));
srfS(4) = nrbruled(nrbcirc(rS, [0,0], pi, 2*pi), nrbcirc(RS, [0,0], pi, 2*pi));

%% Region1
nu = 1;
% Discretization
Region1 = IGA_RegionMagnetic([20, 20], [2, 2], 1);
Region1.importSurface(srfR);
Region1.calculatePlotPoints([10, 10]);

Air1 = MAT_Air(Region1, [1,2]);
Air1.Mu0 = nu^-1;

Exc1 = EXC(Air1, [1,2]);
Exc1.setValue(f_R);

Region1.resetBoundaryConditions()
IGA_BCdirichlet(Region1, [1,3], value=u_anaR);

%%
Region2 = IGA_RegionMagnetic([20, 20], [2, 2], 1);
Region2.importSurface(srfS);
Region2.calculatePlotPoints([10, 10]);

Air2 = MAT_Air(Region2, [1,2,3,4]);
Air2.Mu0 = nu^-1;

Exc2 = EXC(Air2, [3,4]);
Exc2.setValue(f_S);

% Boundary Conditions
Region2.resetBoundaryConditions()
IGA_BCdirichlet(Region2, [3, 4], value=u_anaS);

%%
Coupling = CPL_AirGapElement(Region1, [2,4], Region2, [1,2], "MaterialParameter", nu, "nGaussPoints", [50,50]);
% Coupling = IGA_AirGapElementRed(Region1, [2,4], Region2, [1,2], "MaterialParameter", nu, "nGaussPoints", [50,50]);

Coupling.setHarmonics("manual", "SinValues", 1:Ncouple, "CosValues", 0:Ncouple);

NcoupleDofs = Coupling.NumberDOF;
% System solver
Sim = EQS_System();
Sim.NewtonMaxIter = 1;
Sim.addElement(Region1);
Sim.addElement(Region2);
Sim.addElement(Coupling);
Sim.solveStatic([], [], false);

% Error postprocessing
[errh1_R, errl2_R, errh1s_R] = sp_h1_error(Region1.Spaces, Region1.Meshes, Region1.Solution.Values, u_anaR, gradf_R);
% only patches 3 and 4 for outer region
[errh1_S_p3, errl2_S_p3, errh1s_S_p3] = sp_h1_error(Region2.Spaces.sp_patch{3}, Region2.Meshes.msh_patch{3}, Region2.Solution.Values(Region2.Spaces.gnum{3}), u_anaS, gradf_S);
[errh1_S_p4, errl2_S_p4, errh1s_S_p4] = sp_h1_error(Region2.Spaces.sp_patch{4}, Region2.Meshes.msh_patch{4}, Region2.Solution.Values(Region2.Spaces.gnum{4}), u_anaS, gradf_S);

h1_R = errh1s_R;
h1_S = errh1s_S_p3 + errh1s_S_p4;

%%
Region1.plotScalar("MagneticVectorPotential");
Region2.plotScalar("MagneticVectorPotential");
Coupling.plotSolution();

hold on
[X,Y] = meshgrid(linspace(rR, RR, 50), deg2rad(linspace(0,180,100)));
[Y,X] = pol2cart(Y,X);
hold on
Z = u_anaR(X, Y);
surf(X, Y, Z, "FaceColor", "red")

hold on
[X,Y] = meshgrid(linspace(RR, rS, 50), deg2rad(linspace(0,180,100)));
[Y,X] = pol2cart(Y,X);
hold on
Z = u_anaA(X, Y);
surf(X, Y, Z, "FaceColor", "red")

hold on
[X,Y] = meshgrid(linspace(rS, RS, 50), deg2rad(linspace(0,180,100)));
[Y,X] = pol2cart(Y,X);
hold on
Z = u_anaS(X, Y);
surf(X, Y, Z, "FaceColor", "red")

legend(["Region1 numeric", "Region2 numeric", "AGE", "Region1 analytic", "AGE analytic", "Region2 analytic"])

%%
fprintf('Rotor error H1: %f Stator error H1: %f \n', h1_R, h1_S);
assert(h1_R<1e-2, 'Region 1 must not exceed the limit of 0.01')
assert(h1_S<1e-2, 'Region 2 must not exceed the limit of 0.01')

