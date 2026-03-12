clear all; close all; clc

restoredefaultpath
addpath(genpath("../../"));

%%
r1 = 0.5;
r2 = 1;
srf = nrbruled(nrbcirc(r1, [0,0], 0, pi/2), nrbcirc(r2, [0,0], 0, pi/2));

%%
l = 0.9;
Region = IGA_RegionMagnetic([25, 25], [5, 5], l);
Region.importSurface(srf);
Region.calculatePlotPoints([15, 15]);

%%
Air = MAT_Air(Region, 1);
matParam = 1;
Air.Mu0 = matParam;
M = 1e5;
Air.setConductivity(M);

%%
omega = 1e-5;
T = 2*pi/omega;
u_analytic = @(t) @(x, y) sin(x.^2 + y.^2).*cos(x.^2 + y.^2) + cos(x.^2 - y.^2).*sin(omega*t);
rhs = @(t) @(x,y) -4*(cos(x.^2+y.^2).^2 - (x.^2 + y.^2).*cos(x.^2 - y.^2).*sin(omega*t) ...
                 - sin(x.^2+y.^2).^2 - 2*(x.^2+y.^2).*sin(2*x.^2 + 2*y.^2)) ...
                 + M*(cos(x.^2-y.^2).*cos(omega*t)*omega);

Air.resetExcitations();
Exc1 = EXC(Air, 1);
Exc1.setValue(rhs);

%%
du_dt = @(t) @(x,y) cos(x.^2-y.^2)*cos(omega*t)*omega;
Region.resetBoundaryConditions()
Dirichlet = IGA_BCdirichlet(Region, [3,4], "Value", u_analytic, "DerValue", du_dt);
Periodic = IGA_BCperiodic(Region, 1, 2);

%%
Region.setFundamentalFrequency(1/T);
Region.solveHarmonic("HarmonicsCos", 0:5, "HarmonicsSin", 1:5);
%%
ind = 8;
t = Region.Solution.Time(ind);
Region.plotScalar("MagneticVectorPotential", t);

%%
L2 = int_L2(Air.Space, Air.Mesh, Air.Solution.Values(:, ind), u_analytic(t))

[X,Y] = meshgrid(linspace(r1,r2,50), deg2rad(linspace(0,360,100)));
[Y,X] = pol2cart(Y,X);
hold on
ut = u_analytic(t);
Z = ut(X, Y);
surf(X, Y, Z, "EdgeColor", "green", "FaceColor", "none")
legend(["Numeric", "Analytic"]);

assert(L2 < 1e-8)


