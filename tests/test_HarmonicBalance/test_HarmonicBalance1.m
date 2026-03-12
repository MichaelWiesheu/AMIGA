clear all; close all; clc

restoredefaultpath
addpath(genpath("../../"));

%%
r1 = 0.5;
r2 = 1;
srf(1) = nrbruled(nrbcirc(r1, [0,0], 0, pi), nrbcirc(r2, [0,0], 0, pi));
srf(2) = nrbruled(nrbcirc(r1, [0,0], pi, 2*pi), nrbcirc(r2, [0,0], pi, 2*pi));

%%
l = 1;
Region = IGA_RegionMagnetic([15, 15], [2,2], l);
Region.importSurface(srf);
Region.calculatePlotPoints([15, 15]);

%%
Air = MAT_Air(Region, [1,2]);
matParam = 1;
Air.Mu0 = matParam;
M = 10;
Air.setConductivity(M);

%%
f = 2;
u_analytic = @(t) @(x, y) sin(x.^2 + y.^2).*cos(x.^2 + y.^2) + cos(x.^2 - y.^2).*sin(f*t);
rhs = @(t) @(x,y) -4*(cos(x.^2+y.^2).^2 - (x.^2 + y.^2).*cos(x.^2 - y.^2).*sin(f*t) ...
                 - sin(x.^2+y.^2).^2 - 2*(x.^2+y.^2).*sin(2*x.^2 + 2*y.^2)) ...
                 + M*(cos(x.^2-y.^2).*cos(f*t)*f);

Air.resetExcitations();
Exc1 = EXC(Air, [1,2]);
Exc1.setValue(rhs);

%%
du_dt = @(t) @(x,y) cos(x.^2-y.^2)*cos(f*t)*f;
Region.resetBoundaryConditions()
Dirichlet = IGA_BCdirichlet(Region, [1,2,3,4], "Value", u_analytic, "DerValue", du_dt);


%%
opts.Step = 1e-1;
Region.solveTransient([0, 10], [], @odeIE_sys, opts);
%%
ind = numel(Region.Solution.Time);
t = Region.Solution.Time(ind);
Region.plotScalar("MagneticVectorPotential", t, "FigureName", "Transient");

%%
L2 = int_L2(Air.Space, Air.Mesh, Air.Solution.Values(:, ind), u_analytic(t))

[X,Y] = meshgrid(linspace(r1,r2,50), deg2rad(linspace(0,360,100)));
[Y,X] = pol2cart(Y,X);
hold on
ut = u_analytic(t);
Z = ut(X, Y);
surf(X, Y, Z, "EdgeColor", "green", "FaceColor", "none")
legend(["Numeric", "Analytic"]);

%%
Region.setFundamentalFrequency(1/(2*pi));
Region.solveHarmonic("HarmonicsCos", 0:5, "HarmonicsSin", 1:5);
%%
ind = 7;
t = Region.Solution.Time(ind);
Region.plotScalar("MagneticVectorPotential", t, "FigureName", "Harmonic");

%
L2 = int_L2(Air.Space, Air.Mesh, Air.Solution.Values(:, ind), u_analytic(t))

[X,Y] = meshgrid(linspace(r1,r2,50), deg2rad(linspace(0,360,100)));
[Y,X] = pol2cart(Y,X);
hold on
ut = u_analytic(t);
Z = ut(X, Y);
surf(X, Y, Z, "EdgeColor", "green", "FaceColor", "none")
legend(["Numeric", "Analytic"]);

assert(L2 < 1e-4)


