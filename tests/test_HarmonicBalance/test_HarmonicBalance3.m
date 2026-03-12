clear all; close all; clc

restoredefaultpath
addpath(genpath("../../"));

%%
r1 = 0.5;
r2 = 1;
srf = nrbruled(nrbcirc(r1, [0,0], 0, pi/2), nrbcirc(r2, [0,0], 0, pi/2));

%%
l = 1;
Region = IGA_RegionMagnetic([10, 10], [2,2], l);
Region.importSurface(srf);
Region.calculatePlotPoints([15, 15]);

%%
Iron = MAT_Magnetic(Region, 1, "FEMMname", "M-27 Steel");
Iron.setConductivity(5e7);
Iron.setLaminationThickness(0);

%%
omega = 2;
T = 2*pi/omega;
M = 1;
u_analytic = @(t) @(x, y) sin(x.^2 + y.^2).*cos(x.^2 + y.^2) + cos(x.^2 - y.^2).*sin(omega*t);
rhs = @(t) @(x,y) -1e4*(cos(x.^2+y.^2).^2 - (x.^2 + y.^2).*cos(x.^2 - y.^2).*sin(omega*t) ...
                 - sin(x.^2+y.^2).^2 - 2*(x.^2+y.^2).*sin(2*x.^2 + 2*y.^2)) ...
                 + M*(cos(x.^2-y.^2).*cos(omega*t)*omega);

Iron.resetExcitations();
Exc1 = EXC(Iron, 1);
Exc1.setValue(rhs);

%%
du_dt = @(t) @(x,y) cos(x.^2-y.^2)*cos(omega*t)*omega;
Region.resetBoundaryConditions()
% Dirichlet = IGA_BCdirichlet(Region, [1,2,3,4], "Value", u_analytic, "DerValue", du_dt);
Dirichlet = IGA_BCdirichlet(Region, [3,4], "Value", u_analytic, "DerValue", du_dt);
Periodic = IGA_BCperiodic(Region, 1, 2);

%%
opts.Step = 1e-1;
opts.FunctionTolerance = 1e-12;
Region.solveTransient([0, 5*T], [], @odeTRA_sys, opts);

ValsTransient = Region.Solution.Values(:, end);

figure(1);
plot(Region.Solution.Time, Region.Solution.Values(30,:))
%%
t = Region.Solution.Time(end);
Region.plotScalar("MagneticVectorPotential", t, "ValueName", "Transient", "EdgeColor", "red", "FaceAlpha", 1);

%%
Region.setFundamentalFrequency(1/T);
Region.solveHarmonic("HarmonicsCos", 0:10, "HarmonicsSin", 1:10, "NumberSamples", 50, "NumberPostprocessPeriods", 5);

%%
ValsHarmonic = Region.Solution.Values(:, 1);
t = Region.Solution.Time(1);
Region.plotScalar("MagneticVectorPotential", t, "ValueName", "Harmonic", "EdgeColor", "green", "FaceAlpha", 1);
legend(["Transient", "Harmonic"])

figure(1);
hold on
plot(Region.Solution.Time, Region.Solution.Values(30,:))
grid on
legend(["Transient", "Harmonic"])

%%
K = int_u_v(Iron.Space, Iron.Space, Iron.Mesh);
deltau = (ValsHarmonic-ValsTransient);
L2 = deltau'*K*deltau

assert(L2<1e-4);