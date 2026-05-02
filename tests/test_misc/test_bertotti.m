clear all; close all; clc
restoredefaultpath

addpath(genpath("../../"));

%%
srf = nrb4surf([-pi/2,-pi/2], [pi/2,-pi/2], [-pi/2,pi/2], [pi/2,pi/2]);

%%
Region = IGA_RegionMagnetic([20,20], [3,3], 1);
Region.importSurface(srf);
Region.calculatePlotPoints([20,20]);

Iron = MAT_Magnetic(Region, 1, "RelativePermeability", 1000);
Iron.setConductivity(0);

Region.setEvaluationPoints([0;0]);

%%
% Region.plotGeometry();

%% Analytic function for Az
phi = 0.123;
f = 2.5;
omega = 2*pi*f;

% Az = @(t) @(x,y) sin(x+y)*sin(omega*t + phi) % --> pi^2
% B = sqrt(2)*cos(x+y) * sin(omega*t+phi)
% int_{-pi/2}^{pi/2} 2*cos(x+y)^2 dx dy = pi^2

Az = @(t) @(x,y) 2*sin(x-y)*sin(3*omega*t + phi); %--> 4*9*pi^2

T = 1/f;

ts = linspace(0, T, 500);
ts(end) = [];
M = int_u_v(Iron.Space, Iron.Space, Iron.Mesh);
as = zeros(Region.NumberDOF, numel(ts));

for ti = 1:numel(ts)
    t = ts(ti);
    rhs = int_f_v(Iron.Space, Iron.Mesh, Az(t));
    as(:, ti) = M\rhs;
end

%%
Region.postprocess(ts, as, zeros(size(as)));

%%
% for ti = 1:numel(ts)
%     Region.plotScalar("MagneticVectorPotential", ts(ti))
%     zlim([-2,2]);
%     clim([-2,2]);
% end
%%
ke = 1.23;
p_eddy = int_bertotti(Iron.Space, Iron.Mesh, T, as, "kexcess", 0, "khyst", 0, "density", 1, "keddy", ke, "length", 1);
p_eddy_ana = f^2 * ke * 36 * pi^2;

fprintf('Analytic loss integration: %0.4f \n', p_eddy_ana);
fprintf('Numeric loss integration: %0.4f \n', p_eddy);

assert((p_eddy_ana-p_eddy)/p_eddy_ana < 0.01);