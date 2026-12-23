clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../"))

%%
l = 1;
h = 0.1;
srf = nrb4surf([0,0], [l,0], [0,h], [l,h]);

%%
Block = IGA_RegionMechanical([7,7], [2,2], 1);
Block.importSurface(srf);
Block.calculatePlotPoints([25,25]);

%%
Block.resetMaterials();
nu = 0.3;
E = 1e8;
rho = 8.44e3;
IronCore = MAT_Mechanical_OPT(Block, 1, "PlotColor", [0.7,0.7,0.7], "ElasticityModulus", E, "PoissonRatio", nu);
IronCore.setDensity(rho);

%%
IronCore.resetExcitations();
Load = EXC(IronCore, 1);
f  = @(x, y) cat(1, ...
                   reshape (zeros(size(x)), [1, size(x)]), ...
                   reshape (-1e4*zeros(size(x)), [1, size(x)]));
Load.setValue(f);

%%
Block.resetBoundaryConditions();

rightSide = @(x, y) cat(1, ...
           reshape (0.1*ones(size(x)), [1, size(x)]), ...
           reshape (zeros(size(x)), [1, size(x)]));

leftSide = @(x, y) cat(1, ...
           reshape (zeros(size(x)), [1, size(x)]), ...
           reshape (zeros(size(x)), [1, size(x)]));

BCleft = IGA_BCdirichlet(Block, 1, "Value", leftSide);
BCright = IGA_BCdirichlet(Block, 2, "Value", rightSide);

%%
Block.solveStatic("NewtonTolerance", 1e-6);

%%
Block.plotScalar("Displacement", "DisplacementScaling", 1)
Block.plotScalar("StressVonMises", "DisplacementScaling", 1, "FlattenPlot", true)

%%

sigma_max = 10e6;
p = 100;
y = Block.Solution.Displacement;

relStress = IronCore.getStressPenalized(y, sigma_max, p)^(1/p);

assert(abs(relStress - 0.9891) < 1e-4, "Relative stress must be close to 1.")

%%
int = int_stress_p(IronCore.Space, IronCore.Mesh, IronCore.getC(), y, sigma_max, p);

int_ana = int_d_du_stress_p(IronCore.Space, IronCore.Mesh, IronCore.getC(), y, sigma_max, p);
int_num = zeros(size(int_ana));

%% next: derivatives

for yind = 1:numel(y)
    y1 = y;
    Step = 1e-10;
    y1(yind) = y1(yind)+ Step;
    int1 = int_stress_p(IronCore.Space, IronCore.Mesh, IronCore.getC(), y1, sigma_max, p);
    int_num(yind) = (int1-int)/Step;
end

%% automatic testing

e_rel = 1e-3;
e_abs = 1e-2;

err = abs(int_num-int_ana)./(max(abs(int_ana*e_rel), e_abs*ones(size(int_ana))));

indices = find(err>1);
if numel(indices) > 0
    errValsAna = int_ana(indices);
    errValsNum = int_num(indices);
end

maxErrf = max(err, [], 'all')

assert(maxErrf<1, "Error norm must be smaller than one")